// GPU search path: one CUDA thread per s, sieve over n in 64-wide blocks,
// deterministic Miller-Rabin (same tiers as the CPU path) with Montgomery
// reduction.  No __int128 anywhere: 64x64->128 products are built from
// 32-bit limbs, which is what the GPU integer pipes actually execute.
//
// The fast tile kernel (first_prime_tile_kernel) handles TILE
// consecutive s per thread: s % q residues are computed once per tile
// and advanced incrementally, sieve classes live in register arrays,
// and mont_context builds r2 = 2^128 mod p by 128 cheap doublings.
// The generic first_prime_kernel (fallback for uncommon sieve sizes)
// still computes s % q per prime per thread.  mont_mul itself is
// division-free and matches the CPU version exactly.

#include "gpu_search.h"

#include <cuda_runtime.h>

#include <cstdint>
#include <type_traits>
#include <vector>

namespace {

using u32 = std::uint32_t;
using u64 = std::uint64_t;

// 2*x mod p, overflow-safe for p close to 2^64.  x < p, so 2x < 2p and
// one conditional subtraction suffices; no multiplication is needed.
__device__ __forceinline__ u64 double_mod(u64 x, u64 p) {
    const u64 lo = x << 1;
    if (x >> 63) return lo - p;  // 2x = 2^64 + lo, wraps to 2x - p
    return lo >= p ? lo - p : lo;
}

struct GpuMontgomery {
    u64 p;
    u32 p_lo;
    u32 p_hi;
    u32 nprime32;  // -p^{-1} mod 2^32
    u64 r2;        // R^2 mod p, R = 2^64
    u64 mont_one;  // R mod p (value after 64 doublings)
};

__device__ GpuMontgomery gpu_mont_context(u64 p) {
    GpuMontgomery ctx;
    ctx.p = p;
    ctx.p_lo = (u32)p;
    ctx.p_hi = (u32)(p >> 32);
    u32 inv = 1;  // Newton iteration mod 2^32
    #pragma unroll
    for (int i = 0; i < 5; ++i) inv *= (2u - ctx.p_lo * inv);
    ctx.nprime32 = -inv;
    u64 x = 1;
    #pragma unroll
    for (int i = 0; i < 64; ++i) x = double_mod(x, p);  // R mod p
    ctx.mont_one = x;
    #pragma unroll
    for (int i = 0; i < 64; ++i) x = double_mod(x, p);  // 2^128 mod p
    ctx.r2 = x;
    return ctx;
}

// PTX carry-chain muladd: acc_new = a*b + acc + carry_in (mod 2^32),
// returns the high word.  Each addc consumes the carry set by the
// preceding add.cc, so no 64-bit widening is needed.
__device__ __forceinline__ u32 muladd_ptx(u32 a, u32 b, u32 &acc, u32 carry_in) {
    u32 lo, hi, t;
    asm volatile("mad.lo.u32 %0, %1, %2, %3;" : "=r"(lo) : "r"(a), "r"(b), "r"(0));
    asm volatile("mad.hi.u32 %0, %1, %2, %3;" : "=r"(hi) : "r"(a), "r"(b), "r"(0));
    asm volatile("add.cc.u32 %0, %1, %2;" : "=r"(t) : "r"(lo), "r"(acc));
    asm volatile("addc.u32 %0, %1, %2;" : "=r"(hi) : "r"(hi), "r"(0));
    asm volatile("add.cc.u32 %0, %1, %2;" : "=r"(t) : "r"(t), "r"(carry_in));
    asm volatile("addc.u32 %0, %1, %2;" : "=r"(hi) : "r"(hi), "r"(0));
    acc = t;
    return hi;
}

// a*b*R^{-1} mod p via CIOS (HAC 14.42) on 32-bit limbs, R = 2^64.
// The accumulator needs a 4th limb: the carry out of the T[2]
// accumulation must not be dropped (it is the 2^64 high bit when p is
// near 2^64).  The final quotient V = r + T[2]*2^64 < 2p, so when
// T[2] is set, r - p (wrapping) recovers V - p, with one more
// conditional subtract for the V >= 2p corner.
__device__ __forceinline__ u64 gpu_mont_mul(u64 a, u64 b,
                                            const GpuMontgomery &ctx) {
    u32 a_l[2] = { (u32)a, (u32)(a >> 32) };
    u32 b_l[2] = { (u32)b, (u32)(b >> 32) };
    u32 p_l[2] = { ctx.p_lo, ctx.p_hi };
    u32 T[4] = { 0, 0, 0, 0 };
    #pragma unroll
    for (int i = 0; i < 2; ++i) {
        u32 carry = muladd_ptx(a_l[i], b_l[0], T[0], 0);
        carry = muladd_ptx(a_l[i], b_l[1], T[1], carry);
        {
            u64 s = (u64)T[2] + (u64)carry;
            T[2] = (u32)s; carry = (u32)(s >> 32);
        }
        {
            u64 s = (u64)T[3] + (u64)carry;
            T[3] = (u32)s; carry = (u32)(s >> 32);
        }
        u32 m = T[0] * ctx.nprime32;
        carry = muladd_ptx(m, p_l[0], T[0], 0);
        carry = muladd_ptx(m, p_l[1], T[1], carry);
        {
            u64 s = (u64)T[2] + (u64)carry;
            T[2] = (u32)s; carry = (u32)(s >> 32);
        }
        {
            u64 s = (u64)T[3] + (u64)carry;
            T[3] = (u32)s; carry = (u32)(s >> 32);
        }
        T[0] = T[1]; T[1] = T[2]; T[2] = T[3]; T[3] = carry;
    }
    u64 r = (u64)T[0] | ((u64)T[1] << 32);
    if (T[2]) { r -= ctx.p; if (r >= ctx.p) r -= ctx.p; }
    else if (r >= ctx.p) r -= ctx.p;
    return r;
}

__device__ u64 gpu_mont_expmod(u64 a, u64 exp, const GpuMontgomery &ctx) {
    u64 result = ctx.mont_one;  // R mod p
    u64 factor = gpu_mont_mul(a, ctx.r2, ctx);  // a*R mod p
    while (exp > 0) {
        if (exp & 1) result = gpu_mont_mul(result, factor, ctx);
        exp >>= 1;
        if (exp) factor = gpu_mont_mul(factor, factor, ctx);
    }
    return result;
}

// Deterministic Miller-Rabin for 64-bit p; tiers identical to the CPU
// is_prime() in DirichletProgression.cpp.
__device__ bool gpu_is_prime(u64 p, bool covers_37) {
    if (p < 2) return false;
    static const u64 kSmall[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (p < 1000 || !covers_37) {
        for (u64 q : kSmall) {
            if (p % q == 0) return p == q;
        }
    }
    if ((p & 1) == 0) return p == 2;
    unsigned r = 0;
    while (((p - 1) >> r & 1) == 0) ++r;
    const u64 d = (p - 1) >> r;

    static const u64 kNonPrime[] = {2, 13, 23, 1662803};
    const u64 *bases = kSmall;
    std::size_t num_bases;
    if (p < 1122004669633ULL) {
        bases = kNonPrime;
        num_bases = 4;
    } else if (p < 2152302898747ULL) num_bases = 5;
    else if (p < 3474749660383ULL) num_bases = 6;
    else if (p < 341550071728321ULL) num_bases = 7;
    else if (p < 3825123056546413051ULL) num_bases = 9;
    else num_bases = 12;

    const GpuMontgomery ctx = gpu_mont_context(p);
    const u64 mont_one = ctx.mont_one;
    const u64 mont_pminus1 = p - ctx.mont_one;  // (p-1)*R = -R mod p
    for (std::size_t i = 0; i < num_bases; ++i) {
        // Every base is <= 1662803, so for larger p the reduction is a
        // no-op and the runtime division can be skipped entirely.
        u64 a = (p > 1662803ULL) ? bases[i] : bases[i] % p;
        if (a == 0) continue;  // p divides the base: no information
        u64 x = gpu_mont_expmod(a, d, ctx);
        if (x == mont_one || x == mont_pminus1) continue;
        bool passes = false;
        for (unsigned j = 1; j < r; ++j) {
            x = gpu_mont_mul(x, x, ctx);
            if (x == mont_pminus1) { passes = true; break; }
        }
        if (!passes) return false;
    }
    return true;
}

// Smallest prime of the form s*n + 1, or 0 on u64 overflow.
// Mirrors smallest_prime_for_s() in DirichletProgression.cpp.
__device__ u64 first_prime_for_s(u64 s, const u64 *primes,
                                 const u64 *first_n, const u64 *offsets,
                                 int num_primes, bool covers_37) {
    if (s == 0) return 0;
    u64 class_q[128];
    u64 next_n[128];
    u64 skip_n[128];
    int class_count = 0;
    for (int pi = 0; pi < num_primes; ++pi) {
        const u64 q = primes[pi];
        const u64 first = first_n[offsets[pi] + s % q];
        if (first == ~0ULL) continue;  // q | s: never killed
        u64 skip = ~0ULL;
        if (s < q && (q - 1) % s == 0) skip = (q - 1) / s;
        class_q[class_count] = q;
        next_n[class_count] = first;
        skip_n[class_count] = skip;
        ++class_count;
    }
    for (u64 block_start = 1;; block_start += 64) {
        if (block_start > (UINT64_MAX - 1) / s) return 0;
        uint64_t mask = 0;
        for (int ci = 0; ci < class_count; ++ci) {
            while (next_n[ci] - block_start < 64) {  // next_n >= block_start
                if (next_n[ci] != skip_n[ci])
                    mask |= 1ULL << (next_n[ci] - block_start);
                next_n[ci] += class_q[ci];
            }
        }
        for (int i = 0; i < 64; ++i) {
            if (mask & (1ULL << i)) continue;
            const u64 n = block_start + static_cast<u64>(i);
            if (n > (UINT64_MAX - 1) / s) return 0;
            const u64 p = s * n + 1;
            if (gpu_is_prime(p, covers_37)) return p;
        }
    }
}

__global__ void first_prime_kernel(u64 start, u64 count, const u64 *primes,
                                   const u64 *first_n, const u64 *offsets,
                                   int num_primes, int covers_37, u64 *out) {
    const u64 idx = static_cast<u64>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= count) return;
    out[idx] = first_prime_for_s(start + idx, primes, first_n, offsets,
                                 num_primes, covers_37 != 0);
}

// v2 kernel: one thread handles TILE consecutive s values, so the
// s % q residues are computed once per tile (by division) and then
// advanced incrementally -- the same trick the CPU path uses, which
// removes 25 divisions per s.  Sieve classes live in fixed-size
// register arrays (N is a template parameter, loops are unrolled),
// instead of the 128-entry local-memory arrays of the v1 kernel.
// Tables are read through __ldg (they are tiny and cache-resident).
template <int N, int TILE>
__global__ void first_prime_tile_kernel(u64 start, u64 count,
                                        const u64 *primes,
                                        const u64 *first_n,
                                        const u64 *offsets, int covers_37,
                                        u64 *out) {
    const u64 tidx = static_cast<u64>(blockIdx.x) * blockDim.x + threadIdx.x;
    const u64 s_base = start + tidx * TILE;
    if (s_base >= start + count) return;

    u32 residues[N];
    #pragma unroll
    for (int pi = 0; pi < N; ++pi)
        residues[pi] = static_cast<u32>(s_base % __ldg(primes + pi));

    #pragma unroll 1
    for (int t = 0; t < TILE; ++t) {
        const u64 idx = tidx * TILE + t;
        if (idx >= count) return;
        const u64 s = s_base + t;
        // next_n[pi] is the next n killed by prime pi, or UINT64_MAX
        // when q | s (never killed): the marking loop below then never
        // fires for that prime, so no separate active flag is needed.
        u64 next_n[N];
        #pragma unroll
        for (int pi = 0; pi < N; ++pi) {
            const u64 q = __ldg(primes + pi);
            next_n[pi] = __ldg(first_n + __ldg(offsets + pi) + residues[pi]);
            // Advance residue to (s + 1) mod q for the next s in the tile.
            if (++residues[pi] == q) residues[pi] = 0;
        }
        const u64 max_n = (UINT64_MAX - 1) / s;
        u64 result = 0;
        for (u64 block_start = 1;; block_start += 64) {
            if (block_start > max_n) break;
            u64 mask = 0;
            #pragma unroll
            for (int pi = 0; pi < N; ++pi) {
                const u64 q = __ldg(primes + pi);
                u64 skip = ~0ULL;  // n where s*n+1 == q (prime, not killed)
                if (s < q && (q - 1) % s == 0) skip = (q - 1) / s;
                while (next_n[pi] - block_start < 64) {  // next_n >= block_start
                    if (next_n[pi] != skip)
                        mask |= 1ULL << (next_n[pi] - block_start);
                    next_n[pi] += q;
                }
            }
            #pragma unroll
            for (int i = 0; i < 64; ++i) {
                if (mask & (1ULL << i)) continue;
                const u64 n = block_start + static_cast<u64>(i);
                if (n > max_n) break;
                const u64 p = s * n + 1;
                if (gpu_is_prime(p, covers_37 != 0)) { result = p; break; }
            }
            if (result != 0) break;
        }
        out[idx] = result;
    }
}


struct SieveTables {
    std::vector<u64> primes;
    std::vector<u64> first_n;  // flattened; offsets[pi] indexes prime pi
    std::vector<u64> offsets;
    bool covers_37 = false;
};

// Same construction as build_sieve() in DirichletProgression.cpp.
SieveTables build_tables(u64 limit) {
    SieveTables data;
    if (limit < 2) return data;
    std::vector<bool> composite(static_cast<std::size_t>(limit) + 1, false);
    for (u64 i = 2; i <= limit; ++i) {
        if (!composite[static_cast<std::size_t>(i)]) {
            data.primes.push_back(i);
            if (i <= limit / i)
                for (u64 j = i * i; j <= limit; j += i)
                    composite[static_cast<std::size_t>(j)] = true;
        }
    }
    for (u64 q : data.primes) {
        std::vector<u64> inv(static_cast<std::size_t>(q), 0);
        if (q > 1) inv[1] = 1;
        for (u64 a = 2; a < q; ++a)
            inv[static_cast<std::size_t>(a)] =
                q - (q / a) * inv[static_cast<std::size_t>(q % a)] % q;
        data.offsets.push_back(static_cast<u64>(data.first_n.size()));
        for (u64 a = 0; a < q; ++a) {
            if (a == 0) {
                data.first_n.push_back(~0ULL);  // q | s: never killed
            } else {
                const u64 residue = (q - inv[static_cast<std::size_t>(a)]) % q;
                data.first_n.push_back(residue == 0 ? q : residue);
            }
        }
    }
    data.covers_37 = limit >= 37;
    return data;
}

bool check(cudaError_t err, std::string &err_msg) {
    if (err != cudaSuccess) {
        err_msg = cudaGetErrorString(err);
        return false;
    }
    return true;
}

}  // namespace

namespace gpu_search {

bool available() {
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
}

bool batch(std::uint64_t start, std::uint64_t steps, std::uint64_t sieve_limit,
           std::uint64_t initial_max_p,
           std::vector<std::pair<std::uint64_t, std::uint64_t>> &records,
           std::uint64_t &final_max_p, std::string &err, bool &overflowed,
           std::uint64_t &overflow_s) {
    overflowed = false;
    overflow_s = 0;
    using u64 = std::uint64_t;
    const SieveTables tables = build_tables(sieve_limit);
    if (tables.primes.size() > 128) {
        err = "GPU path supports at most 128 sieve primes";
        return false;
    }
    u64 *d_primes = nullptr;
    u64 *d_first_n = nullptr;
    u64 *d_offsets = nullptr;
    u64 *d_out = nullptr;
    auto cleanup = [&]() {
        if (d_primes) cudaFree(d_primes);
        if (d_first_n) cudaFree(d_first_n);
        if (d_offsets) cudaFree(d_offsets);
        if (d_out) cudaFree(d_out);
    };
    if (!check(cudaMalloc(&d_primes, tables.primes.size() * sizeof(u64)), err) ||
        !check(cudaMalloc(&d_first_n, tables.first_n.size() * sizeof(u64)), err) ||
        !check(cudaMalloc(&d_offsets, tables.offsets.size() * sizeof(u64)), err)) {
        cleanup();
        return false;
    }
    if (!check(cudaMemcpy(d_primes, tables.primes.data(),
                          tables.primes.size() * sizeof(u64),
                          cudaMemcpyHostToDevice), err) ||
        !check(cudaMemcpy(d_first_n, tables.first_n.data(),
                          tables.first_n.size() * sizeof(u64),
                          cudaMemcpyHostToDevice), err) ||
        !check(cudaMemcpy(d_offsets, tables.offsets.data(),
                          tables.offsets.size() * sizeof(u64),
                          cudaMemcpyHostToDevice), err)) {
        cleanup();
        return false;
    }

    // Chunk the range so the host-side result buffer stays bounded.
    constexpr u64 kChunk = 1u << 20;
    std::vector<u64> host_out;
    u64 max_p = initial_max_p;
    for (u64 done = 0; done < steps;) {
        const u64 chunk = std::min(kChunk, steps - done);
        if (!check(cudaMalloc(&d_out, chunk * sizeof(u64)), err)) {
            cleanup();
            return false;
        }
#ifndef DP_BLOCK
// 128 beat 256 by 1.9% unloaded at sieve 50 (5,379 vs 5,483 ms median,
// 100M s, every candidate run faster); 512 lost by 2.8% (5,631 vs
// 5,479 ms).  TILE stays 2.
#define DP_BLOCK 128
#endif
        const int block = DP_BLOCK;
        const int num_primes = static_cast<int>(tables.primes.size());
        const int covers = tables.covers_37 ? 1 : 0;
        // v2 tile kernel for the common sieve sizes (compile-time N so
        // the class arrays stay in registers); the generic v1 kernel
        // handles any other prime count.
        auto launch_v2 = [&](auto tag) {
            constexpr int N = decltype(tag)::value;
#ifndef DP_TILE
#define DP_TILE 2
#endif
            constexpr int TILE = DP_TILE;
            const u64 threads = (chunk + TILE - 1) / TILE;
            const u64 grid = (threads + block - 1) / block;
            first_prime_tile_kernel<N, TILE><<<static_cast<unsigned>(grid),
                                               block>>>(start + done, chunk,
                                                        d_primes, d_first_n,
                                                        d_offsets, covers,
                                                        d_out);
        };
        switch (num_primes) {
            case 4: launch_v2(std::integral_constant<int, 4>{}); break;
            case 10: launch_v2(std::integral_constant<int, 10>{}); break;
            case 12: launch_v2(std::integral_constant<int, 12>{}); break;
            case 15: launch_v2(std::integral_constant<int, 15>{}); break;
            case 25: launch_v2(std::integral_constant<int, 25>{}); break;
            case 32: launch_v2(std::integral_constant<int, 32>{}); break;
            default: {
                const u64 grid = (chunk + block - 1) / block;
                first_prime_kernel<<<static_cast<unsigned>(grid), block>>>(
                    start + done, chunk, d_primes, d_first_n, d_offsets,
                    num_primes, covers, d_out);
            } break;
        }
        if (!check(cudaGetLastError(), err) ||
            !check(cudaDeviceSynchronize(), err)) {
            cudaFree(d_out);
            d_out = nullptr;
            cleanup();
            return false;
        }
        host_out.resize(static_cast<std::size_t>(chunk));
        if (!check(cudaMemcpy(host_out.data(), d_out, chunk * sizeof(u64),
                              cudaMemcpyDeviceToHost), err)) {
            cudaFree(d_out);
            d_out = nullptr;
            cleanup();
            return false;
        }
        cudaFree(d_out);
        d_out = nullptr;
        // A 0 result means s*n + 1 overflowed u64 before any prime was
        // found: never merge or skip it.  Report overflow so the caller
        // aborts instead of falling back to (or trusting) other data.
        for (u64 i = 0; i < chunk; ++i) {
            if (host_out[static_cast<std::size_t>(i)] == 0) {
                overflowed = true;
                overflow_s = start + done + i;
                err = "integer overflow: s*n + 1 exceeded the 64-bit range";
                cleanup();
                return false;
            }
        }
        // Merge in s order, keeping only record-breaking primes.
        for (u64 i = 0; i < chunk; ++i) {
            if (host_out[static_cast<std::size_t>(i)] > max_p) {
                records.emplace_back(start + done + i,
                                     host_out[static_cast<std::size_t>(i)]);
                max_p = host_out[static_cast<std::size_t>(i)];
            }
        }
        done += chunk;
    }
    cleanup();
    final_max_p = max_p;
    return true;
}

}  // namespace gpu_search

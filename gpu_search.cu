// GPU search path: one CUDA thread per s, sieve over n in 64-wide blocks,
// deterministic Miller-Rabin (same tiers as the CPU path) with Montgomery
// reduction.  No __int128 anywhere: 64x64->128 products are built from
// 32-bit limbs, which is what the GPU integer pipes actually execute.
//
// The fast tile kernel (first_prime_tile_kernel) handles TILE
// consecutive s per thread: s % q residues are computed once per tile
// and advanced incrementally, sieve classes live in register arrays,
// and mont_context builds mont_one = R mod p by 64 cheap doublings
// (no R^2: small bases are encoded by additions/doublings instead).
// The generic first_prime_kernel (fallback for uncommon sieve sizes)
// still computes s % q per prime per thread.  mont_mul itself is
// division-free and matches the CPU version exactly.

#include "gpu_search.h"

#include <cuda_runtime.h>

#if defined(_MSC_VER)
#include <intrin.h>
#endif
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <future>
#include <string>
#include <thread>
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
    u64 mont_one;  // R mod p (value after 64 doublings), R = 2^64
};

// For p < 2^63, x < p implies 2x < 2^64, so doubling never wraps
// and the high-bit test in double_mod() is unnecessary.
__device__ __forceinline__ u64 double_mod_small(u64 x, u64 p) {
    const u64 lo = x << 1;
    return lo >= p ? lo - p : lo;
}

// x + y mod p for x, y < p.  The comparison avoids forming x + y when
// it would overflow; when it does overflow, unsigned wraparound in
// x + y - p still yields the correct residue.
__device__ __forceinline__ u64 add_mod(u64 x, u64 y, u64 p) {
    return (x >= p - y) ? (x + y - p) : (x + y);
}

// Encode a small plain base as a*R mod p (a < p) using only modular
// additions and doublings, avoiding a full Montgomery multiplication
// against R^2.  This is what lets the context drop r2 entirely.
__device__ __forceinline__ u64 gpu_mont_encode_small(u64 a, u64 mont_one,
                                                     u64 p) {
    u64 result = 0;
    u64 x = mont_one;  // mont_one * 2^k mod p
    while (a) {
        if (a & 1) result = add_mod(result, x, p);
        a >>= 1;
        if (a) x = double_mod(x, p);
    }
    return result;
}

__device__ GpuMontgomery gpu_mont_context(u64 p) {
    GpuMontgomery ctx;
    ctx.p = p;
    ctx.p_lo = (u32)p;
    ctx.p_hi = (u32)(p >> 32);
    u32 inv = 1;  // Newton iteration mod 2^32
    #pragma unroll
    for (int i = 0; i < 5; ++i) inv *= (2u - ctx.p_lo * inv);
    ctx.nprime32 = -inv;
    if (p < (1ULL << 63)) {
        u64 x = 1;
        #pragma unroll
        for (int i = 0; i < 64; ++i) x = double_mod_small(x, p);  // R mod p
        ctx.mont_one = x;
    } else {
        u64 x = 1;
        #pragma unroll
        for (int i = 0; i < 64; ++i) x = double_mod(x, p);  // R mod p
        ctx.mont_one = x;
    }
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

// Exponentiation with an already-Montgomery-encoded base: factor is
// a*R mod p, so the result is a^exp * R mod p (each mont_mul keeps
// exactly one R factor).  Callers encode the base themselves --
// gpu_mont_encode_small for small MR bases, a single doubling for
// Pocklington's base 2 -- so no R^2 entry conversion is needed.
// Unloaded A/B (sieve 50): 3,334 vs 3,355 ms median, 3,314 vs 3,361
// ms mean for 100M s, candidate faster in 7 of 8 runs, byte-identical.
__device__ u64 gpu_mont_expmod_mont(u64 factor, u64 exp,
                                    const GpuMontgomery &ctx) {
    if (exp == 0) return ctx.mont_one;  // R mod p
    // Handle the low bit directly: when it is set, result starts at the
    // encoded base instead of multiplying mont_one * factor (which is
    // just factor), saving one Montgomery multiply for odd exponents
    // -- the common case for Miller-Rabin d, which is always odd.
    // Unloaded A/B (3 reps, plus a 2-rep run): combined mean 3,154 vs
    // 3,292 ms for 100M s (-4.2%), every pair faster, byte-identical.
    u64 result = (exp & 1) ? factor : ctx.mont_one;
    exp >>= 1;
    while (exp > 0) {
        factor = gpu_mont_mul(factor, factor, ctx);
        if (exp & 1) result = gpu_mont_mul(result, factor, ctx);
        exp >>= 1;
    }
    return result;
}

__device__ u64 gpu_gcd(u64 a, u64 b) {
    while (b) {
        const u64 t = a % b;
        a = b;
        b = t;
    }
    return a;
}

// Pocklington large-prime-factor test for p = s*n + 1, using a prime
// factor q of s with q^2 > p.  Returns 1 = proven prime,
// 0 = proven composite, -1 = inconclusive (base 2 failed the GCD
// condition; fall back to Miller-Rabin).  The exponent (p-1)/q is
// s_over_q * n, and y^q reuses the short exponentiation: total work
// is about one MR witness instead of seven.  Unloaded A/B at sieve
// 50: 3,332 vs 4,114 ms median for 100M s (-19.0%, byte-identical).
__device__ int gpu_pocklington(u64 p, u64 q, u64 s_over_q, u64 n,
                               const GpuMontgomery &ctx) {
    if ((p & 1) == 0) return 0;  // p > 2 here: even implies composite
    const u64 e = s_over_q * n;  // (p-1)/q
    // Keep y in Montgomery form throughout: y_mont = 2^e * R mod p, so
    // raising it to q with the encoded-base exponentiation gives
    // 2^(e*q) * R mod p, and the Fermat check is just mont_one.  No
    // decode/re-encode round trip.  The GCD condition also survives
    // in encoded form: |y_mont - mont_one| is congruent to
    // R*(y-1) mod p, and gcd(R, p) = 1 for odd p, so its gcd with p
    // equals gcd(y-1, p) (g == p iff y == 1, as before).
    const u64 base2_mont = double_mod(ctx.mont_one, p);  // 2*R mod p
    const u64 y_mont = gpu_mont_expmod_mont(base2_mont, e, ctx);
    if (gpu_mont_expmod_mont(y_mont, q, ctx) != ctx.mont_one)
        return 0;  // Fermat fail
    const u64 diff = (y_mont >= ctx.mont_one)
                         ? (y_mont - ctx.mont_one)
                         : (ctx.mont_one - y_mont);
    const u64 g = gpu_gcd(diff, p);
    if (g == 1) return 1;   // Pocklington certificate
    if (g < p) return 0;    // nontrivial factor
    return -1;              // y == 1: base 2 inconclusive
}

// Deterministic Miller-Rabin for 64-bit p; tiers identical to the CPU
// is_prime() in DirichletProgression.cpp.  When q is a prime factor of
// s with q^2 > p, the Pocklington test runs first; it is exact, so
// results are identical to the MR-only path.
__device__ bool gpu_is_prime(u64 p, bool covers_37);

__device__ bool gpu_is_prime_q(u64 p, bool covers_37, u64 q,
                               u64 s_over_q, u64 n) {
    if (p > 2 && q >= 2 && q > p / q) {
        const GpuMontgomery ctx = gpu_mont_context(p);
        const int r = gpu_pocklington(p, q, s_over_q, n, ctx);
        if (r != -1) return r == 1;
    }
    return gpu_is_prime(p, covers_37);  // ineligible or inconclusive
}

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
        u64 x = gpu_mont_expmod_mont(gpu_mont_encode_small(a, ctx.mont_one, p),
                                     d, ctx);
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
                                        const u64 *largest_q, u64 *out) {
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
        // Largest prime factor of s (0 when unavailable): enables the
        // Pocklington path whenever q^2 > p for a candidate.
        const u64 lpf = largest_q ? __ldg(largest_q + idx) : 0;
        const u64 s_over_q = lpf >= 2 ? s / lpf : 0;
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
        // Defer the 64-bit division for max_n: the first block (n = 1..64)
        // is overflow-free whenever s <= (UINT64_MAX - 1) / 64, which
        // covers the whole current frontier, so most s never divide.
        // The division runs only if a later block is actually needed.
        bool max_n_ready = s > (UINT64_MAX - 1) / 64;
        u64 max_n = max_n_ready ? (UINT64_MAX - 1) / s : UINT64_MAX;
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
            // Enumerate only surviving candidates, in ascending n
            // order, instead of scanning all 64 mask bits.
            u64 candidates = ~mask;
            while (candidates) {
                const int i = __ffsll(candidates) - 1;
                candidates &= candidates - 1;
                const u64 n = block_start + static_cast<u64>(i);
                if (n > max_n) break;
                const u64 p = s * n + 1;
                if (gpu_is_prime_q(p, covers_37 != 0, lpf, s_over_q, n)) {
                    result = p;
                    break;
                }
            }
            if (result != 0) break;
            if (!max_n_ready) {
                max_n = (UINT64_MAX - 1) / s;
                max_n_ready = true;
            }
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

// Simple sieve for the trial primes needed by the largest-prime-factor
// computation (primes up to sqrt of the largest s in the batch).
std::vector<u64> sieve_primes_up_to(u64 limit) {
    std::vector<bool> composite(static_cast<std::size_t>(limit) + 1, false);
    std::vector<u64> primes;
    for (u64 i = 2; i <= limit; ++i) {
        if (!composite[static_cast<std::size_t>(i)]) {
            primes.push_back(i);
            if (i <= limit / i)
                for (u64 j = i * i; j <= limit; j += i)
                    composite[static_cast<std::size_t>(j)] = true;
        }
    }
    return primes;
}

// Barrett reciprocal for division by a fixed d: mu = floor(2^64 / d)
// (computed with u64 division only, no __int128), quotient is the high
// word of mu * x, corrected by at most one multiplication step (verified
// over 3M random cases for x < 2^47, d <= 1,061,074).  Replaces the two
// div r64 instructions (% and /=) per multiple visit with one 128-bit
// multiply: ~2x faster at 6-12 threads in bench/factor_early_exit.cpp.
inline u64 barrett_mu(u64 d) {
    const u64 a = (1ULL << 63) / d;
    const u64 r = (1ULL << 63) % d;
    return 2 * a + (2 * r >= d ? 1 : 0);
}

inline u64 barrett_div(u64 x, u64 d, u64 mu) {
#if defined(_MSC_VER)
    u64 hi;
    _umul128(mu, x, &hi);  // hi = (mu * x) >> 64
    u64 q = hi;
#else
    u64 q = static_cast<u64>(((__uint128_t)mu * x) >> 64);
#endif
    while (q * d > x) --q;
    while ((q + 1) * d <= x) ++q;
    return q;
}

// Largest prime factor of each s in [start, start + count), computed by
// segmented trial division over the given trial primes (all primes up
// to sqrt(start + count - 1)).  Partitioned across host threads; each
// thread owns a disjoint slice of the output.  Returns 0 for s == 1.
// After trial division by all primes <= sqrt(end), any residual > 1 is
// prime (a composite residual would have a factor <= sqrt(end)).
std::vector<u64> largest_prime_factors(u64 start, u64 count,
                                       const std::vector<u64> &primes,
                                       unsigned max_threads = 0) {
    std::vector<u64> out(static_cast<std::size_t>(count), 0);
    if (count == 0) return out;
    // Cap the thread count so the factorization does not consume the
    // whole machine.  0 means a quarter of hardware_concurrency
    // (3 of 12 on a Ryzen 5 3600, leaving 9 free).  Pre-Barrett,
    // 6 threads cost +27% (4,022 vs 3,167 ms median) and 9 +3.2%
    // (3,211-3,710 vs 3,138-3,364 ms) unloaded for 100M s at
    // sieve 50.  Barrett division halves the factorization cost
    // (isolated: 21.8 ms per 1M s at 3 threads vs ~24 ms
    // kernel+copy window; 27-34 ms at 2).  Unloaded A/B confirmed
    // both: 6 threads + Barrett median 3,142 ms vs 3,308 ms for
    // the 12-thread control, and 3 threads + Barrett median
    // 3,102 ms vs 3,240 ms, candidate faster in all 8 pairs, all
    // byte-identical.  The CPU was never the throughput bottleneck
    // (kernel ~13 ms per 1M s), but factorization above the
    // kernel+copy window made chunks wait at the std::async join;
    // Barrett pulls 3 threads under that window.
    unsigned hw = max_threads;
    if (hw == 0) {
        unsigned hc = std::thread::hardware_concurrency();
        hw = hc ? std::max(1u, hc / 4) : 1;
    }
    if (hw > count) hw = static_cast<unsigned>(count);
    std::vector<u64> mus(primes.size());
    for (std::size_t k = 0; k < primes.size(); ++k) mus[k] = barrett_mu(primes[k]);
    auto worker = [&](u64 sub_start, u64 sub_count) {
        std::vector<u64> residual(static_cast<std::size_t>(sub_count));
        for (u64 i = 0; i < sub_count; ++i)
            residual[static_cast<std::size_t>(i)] = sub_start + i;
        const u64 sub_end = sub_start + sub_count;
        for (std::size_t k = 0; k < primes.size(); ++k) {
            const u64 q = primes[k];
            if (q == 2) {
                // q == 2 keeps the while loop: exponent passes would
                // double the visits (N/2 + N/4 + ... = N).
                const u64 first = (sub_start + q - 1) / q * q;
                for (u64 v = first; v < sub_end; v += q) {
                    const std::size_t i = static_cast<std::size_t>(v - sub_start);
                    u64 r = residual[i];
                    u64 quot = barrett_div(r, q, mus[k]);
                    while (r - quot * q == 0) {
                        r = quot;
                        out[static_cast<std::size_t>(sub_start - start + i)] = q;
                        quot = barrett_div(r, q, mus[k]);
                    }
                    residual[i] = r;
                }
            } else {
                // Exponent passes: divisibility by q is guaranteed at
                // every multiple visit (residual has only smaller,
                // coprime primes removed), so multiples of q, then q^2,
                // then q^3, ... each need exactly one Barrett division
                // instead of the while loop's speculative second one.
                u64 step = q;
                while (step < sub_end) {
                    const u64 first = (sub_start + step - 1) / step * step;
                    for (u64 v = first; v < sub_end; v += step) {
                        const std::size_t i = static_cast<std::size_t>(v - sub_start);
                        residual[i] = barrett_div(residual[i], q, mus[k]);
                        out[static_cast<std::size_t>(sub_start - start + i)] = q;
                    }
                    if (step > sub_end / q) break;
                    step *= q;
                }
            }
        }
        for (u64 i = 0; i < sub_count; ++i) {
            const std::size_t idx = static_cast<std::size_t>(sub_start - start + i);
            if (residual[static_cast<std::size_t>(i)] > 1 &&
                residual[static_cast<std::size_t>(i)] > out[idx])
                out[idx] = residual[static_cast<std::size_t>(i)];
        }
    };
    if (hw == 1) {
        worker(start, count);
        return out;
    }
    std::vector<std::thread> threads;
    threads.reserve(hw - 1);
    const u64 base = count / hw;
    const u64 rem = count % hw;
    u64 offset = 0;
    for (unsigned t = 0; t < hw; ++t) {
        const u64 len = base + (t < rem ? 1 : 0);
        if (t == 0) {
            worker(start, len);
        } else {
            threads.emplace_back(worker, start + offset, len);
        }
        offset += len;
    }
    for (auto &th : threads) th.join();
    return out;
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
           std::uint64_t &overflow_s, unsigned host_threads) {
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
    u64 *d_q = nullptr;  // largest prime factor per s (Pocklington path)
    auto cleanup = [&]() {
        if (d_primes) cudaFree(d_primes);
        if (d_first_n) cudaFree(d_first_n);
        if (d_offsets) cudaFree(d_offsets);
        if (d_out) cudaFree(d_out);
        if (d_q) cudaFree(d_q);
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
    // Allocate the device output buffer once for the largest chunk and
    // reuse it for every chunk.
#ifndef DP_CHUNK
// Chunk size in s values.  1M is the bottom of a U: smaller chunks
// lose to per-chunk fixed costs (kernel launch, async-factor spawn,
// copy round-trips) and the per-worker trial-prime scan becoming
// dominant; larger chunks blow the host trial-division residual
// arrays out of L3 (1M = ~8.4 MB across 12 workers; 16M = ~132 MB),
// so factorization grows super-linearly and the GPU starves.
// Measured unloaded at sieve 50 for 100M s at s = 1125873176308,
// every candidate run slower, all byte-identical: 256K 4,015 vs
// 3,315 ms (+21.1%), 512K 3,571 vs 3,336 ms (+7.0%), 4M 3,777 vs
// 3,300 ms (+14.5%), 16M 5,141 vs 3,268 ms (+57.3%).
#define DP_CHUNK (1u << 20)
#endif
    constexpr u64 kChunk = DP_CHUNK;
    if (!check(cudaMalloc(&d_out, kChunk * sizeof(u64)), err)) {
        cleanup();
        return false;
    }
    // Pocklington path: factor each s on the host to get its largest
    // prime factor.  Disabled when sqrt(max s) is too large to sieve
    // cheaply (s > 1e14); the kernel then uses Miller-Rabin only.
    const u64 pocklington_limit =
        static_cast<u64>(std::sqrt(static_cast<long double>(start + steps - 1))) + 2;
    const bool use_pocklington = pocklington_limit <= 10000000ULL;
    std::vector<u64> trial_primes;
    if (use_pocklington) {
        trial_primes = sieve_primes_up_to(pocklington_limit);
        if (!check(cudaMalloc(&d_q, kChunk * sizeof(u64)), err)) {
            cleanup();
            return false;
        }
    }
    std::vector<u64> cur_q;
    if (use_pocklington)
        cur_q = largest_prime_factors(start, std::min(kChunk, steps),
                                      trial_primes, host_threads);
    std::vector<u64> host_out;
    u64 max_p = initial_max_p;
    for (u64 done = 0; done < steps;) {
        const u64 chunk = std::min(kChunk, steps - done);
        if (use_pocklington &&
            !check(cudaMemcpy(d_q, cur_q.data(), chunk * sizeof(u64),
                              cudaMemcpyHostToDevice), err)) {
            cleanup();
            return false;
        }
#ifndef DP_BLOCK
// 128 beat 256 by 1.9% unloaded at sieve 50 (5,379 vs 5,483 ms median,
// 100M s, every candidate run faster); 512 lost by 2.8% (5,631 vs
// 5,479 ms). 256 re-tested on the current kernel at sieve 50: 3,126 vs
// 3,082 ms median (control faster in both pairs, byte-identical).
// 64 re-tested on the current kernel at sieve 50: 3,185 vs 3,188 ms
// median (wash, all runs byte-identical). TILE stays 2.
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
// TILE 3 re-tested on the host-fix kernel at sieve 100: 3,997 vs
// 3,918 ms median for 100M s (every candidate run slower,
// byte-identical). TILE 4: 4,045 vs 4,011 ms median (overlapping
// ranges, no win). TILE 1 re-tested on the Pocklington kernel at
// sieve 50: 3,140 vs 3,106 ms median (control faster in both pairs,
// byte-identical). So TILE 2 stays the default.
#define DP_TILE 2
#endif
            constexpr int TILE = DP_TILE;
            const u64 threads = (chunk + TILE - 1) / TILE;
            const u64 grid = (threads + block - 1) / block;
            first_prime_tile_kernel<N, TILE><<<static_cast<unsigned>(grid),
                                               block>>>(start + done, chunk,
                                                        d_primes, d_first_n,
                                                        d_offsets, covers,
                                                        d_q, d_out);
        };
        switch (num_primes) {
            case 4: launch_v2(std::integral_constant<int, 4>{}); break;
            case 9: launch_v2(std::integral_constant<int, 9>{}); break;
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
        if (!check(cudaGetLastError(), err)) {
            cleanup();
            return false;
        }
        // Factor the next chunk on the host while the GPU kernel runs;
        // the synchronous copy below waits for the kernel, by which
        // time the factorization is usually done too.
        std::future<std::vector<u64>> next_q;
        if (use_pocklington && done + chunk < steps) {
            const u64 next_chunk = std::min(kChunk, steps - done - chunk);
            next_q = std::async(std::launch::async, largest_prime_factors,
                                start + done + chunk, next_chunk,
                                std::cref(trial_primes), host_threads);
        }
        host_out.resize(static_cast<std::size_t>(chunk));
        if (!check(cudaMemcpy(host_out.data(), d_out, chunk * sizeof(u64),
                              cudaMemcpyDeviceToHost), err)) {
            cleanup();
            return false;
        }
        if (next_q.valid()) cur_q = next_q.get();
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

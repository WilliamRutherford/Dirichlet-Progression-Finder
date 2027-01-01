#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX  // windows.h's min/max macros break std::max
#endif
#include <windows.h>
#else
#include <unistd.h>
#endif

#if defined(DP_WITH_CUDA)
#include "gpu_search.h"
#endif

// Finds, for each s, the smallest prime p of the form s*n + 1.
// Only record-breaking results are kept: a result is recorded only when
// its p is larger than every p found for a smaller s.  This preserves the
// original program's semantics (and its "smallest prime" upper bound):
// we always search n from 1 upward and stop at the first prime.
//
// Optimisations over the original version
// ---------------------------------------
// 1. Segmented sieve over n.  For a fixed s, s*n+1 is divisible by a
//    small prime q exactly when n lies in one residue class mod q.
//    Marking those classes in small blocks of 64 eliminates ~88% of
//    candidates (primes <= 100) with additions only, before any
//    Miller-Rabin test.  The first prime is usually at n <= 10, so a
//    64-wide block (not 512) means most s finish after marking one
//    small block.  The first n killed by each q is looked up in a
//    table precomputed once, and s mod q is advanced incrementally
//    across consecutive s values, so no division is done per s per q
//    (a division per prime per s made larger sieve limits unusable).
// 2. Parallelism over s.  Each s is independent except for the running
//    maximum, so sub-chunks of s values are handed out dynamically to
//    worker threads and merged in s order afterwards.  Each sub-chunk
//    keeps only its own record-breaking primes (a global record must
//    break its sub-chunk's running maximum), so the merge stays cheap
//    and no record is written from a thread.
// 3. Montgomery reduction for Miller-Rabin.  Modular multiplications
//    use 64x64->128 multiplies only -- no division instruction -- with
//    the context (inverse of p mod 2^64, R^2 mod p) built once per p
//    and reused across all witness bases.
// 4. Deterministic Miller-Rabin for < 2^64 (first 12 prime bases),
//    tiered to fewer bases for small p where fewer are provably enough.
// 5. CLI arguments, relative output path, single buffered append, and
//    overflow / small-p guards.  Dead, buggy Mersenne helpers removed.
// 6. A sidecar state file ("<output>.state") records the next untested s,
//    written only after a run completes.  Resume therefore advances even
//    when a run finds no new record, instead of re-testing everything
//    after the last record.
// 7. Two-line display on a terminal (stderr), updated only when a batch
//    finishes: line 1 shows the last s/p recorded, the last batch's
//    duration and the last s tested, and line 2 accumulates across
//    --forever batches (total runtime and overall average rate).
//    Numbers use comma separators.  The two lines stay on screen and
//    are redrawn in place; nothing is printed mid-batch.  When stderr
//    is not a terminal (or --no-progress), the startup/summary lines
//    are used instead, so scripted output stays parseable.

namespace {

using u64 = std::uint64_t;
#if !defined(_MSC_VER)
using u128 = __uint128_t;  // MSVC builds (CUDA) use limb code instead
#endif

constexpr u64 kDefaultSteps = 100000000;
constexpr u64 kDefaultSieveLimit = 100;
// GPU tile kernel: sieve 50 (15 primes) beat sieve 100 by 23.4% in the
// unloaded 100M harness (median 5,442 vs 7,100 ms); sieve 37 was a wash
// (-0.5%, overlapping).  Re-tested on the host-fix kernel: 3,476 vs
// 3,918 ms median (-11.2%, every run faster, byte-identical).  On the
// Pocklington kernel sieve 37 was again a wash (3,354 vs 3,316 ms
// median, overlapping).  Sieve 25 with the tile dispatch added
// (case 9) was also a wash (3,290 vs 3,245 ms median, two pairs
// each way).  Sieve 30 (case 10) was slower (3,259 vs 3,186 ms
// median), so 50 stays the GPU default.  CPU path keeps 100
// (tuned there).
constexpr u64 kDefaultGpuSieveLimit = 50;
constexpr std::size_t kBlockSize = 64;

// ---------------------------------------------------------------------------
// Montgomery reduction modulo an odd p, with R = 2^64.
// mont_mul(a, b) returns a*b*R^{-1} mod p, using only 64x64->128
// multiplications -- no division instruction.  Values are kept in
// "Montgomery form" (x*R mod p) throughout a Miller-Rabin test; the
// context is built once per p and reused for every witness base.
// ---------------------------------------------------------------------------
struct Montgomery {
    u64 p;
    u64 nprime;  // -p^{-1} mod 2^64
    u64 r2;      // R^2 mod p
};

Montgomery mont_context(u64 p) {
    // Inverse of p modulo 2^64 by Newton iteration (unsigned overflow
    // is arithmetic mod 2^64): 1, 2, 4, ... correct bits per step.
    u64 inv = 1;
    for (int i = 0; i < 6; ++i) inv = inv * (2 - p * inv);
    Montgomery ctx{p, -inv, 0};
#if defined(_MSC_VER)
    // 2^128 mod p by repeated doubling (no __int128 on MSVC).
    u64 x = 1;
    for (int i = 0; i < 128; ++i) {
        u64 lo = x << 1;
        x = (x >> 63) ? lo - p : (lo >= p ? lo - p : lo);  // 2x < 2p
    }
    ctx.r2 = x;
#else
    // 2^128 mod p by repeated squaring: 2 -> 4 -> 16 -> ... (7 squarings).
    u64 r2 = 2 % p;
    for (int i = 0; i < 7; ++i) r2 = static_cast<u64>((u128)r2 * r2 % p);
    ctx.r2 = r2;
#endif
    return ctx;
}

#if defined(_MSC_VER)
inline u64 mont_mul(u64 a, u64 b, const Montgomery &ctx) {
    // 64x64->128 from 32-bit limbs (no __int128 on MSVC); same math as
    // the __int128 version below.
    auto mul64x64 = [](u64 x, u64 y) -> std::pair<u64, u64> {
        const u64 mask = 0xffffffffULL;
        const u64 x_lo = x & mask, x_hi = x >> 32;
        const u64 y_lo = y & mask, y_hi = y >> 32;
        const u64 p_ll = x_lo * y_lo, p_lh = x_lo * y_hi;
        const u64 p_hl = x_hi * y_lo, p_hh = x_hi * y_hi;
        const u64 t = (p_ll >> 32) + (p_lh & mask) + (p_hl & mask);
        return {(p_ll & mask) + (t << 32),
                (p_lh >> 32) + (p_hl >> 32) + p_hh + (t >> 32)};
    };
    const auto [t_lo, t_hi] = mul64x64(a, b);
    const u64 mprime = mul64x64(t_lo, ctx.nprime).first;  // low 64 bits
    const auto [y_lo, y_hi] = mul64x64(mprime, ctx.p);
    u64 lo_sum = t_lo + y_lo;
    const u64 carry0 = lo_sum < t_lo ? 1 : 0;
    u64 hi_sum = t_hi + y_hi;
    u64 carry1 = hi_sum < t_hi ? 1 : 0;
    hi_sum += carry0;
    if (hi_sum < carry0) carry1 = 1;
    if (carry1 || hi_sum >= ctx.p) return hi_sum - ctx.p;
    return hi_sum;
}
#else
inline u64 mont_mul(u64 a, u64 b, const Montgomery &ctx) {
    u64 p = ctx.p;
    u128 t = static_cast<u128>(a) * b;
    u64 mprime = static_cast<u64>(t * ctx.nprime);  // low 64 bits only
    u128 res = (t + static_cast<u128>(mprime) * p) >> 64;
    if (res >= p) res -= p;
    return static_cast<u64>(res);
}
#endif

// (a^exp) mod p, returned in Montgomery form (a^exp * R mod p).
u64 mont_expmod(u64 a, u64 exp, const Montgomery &ctx) {
    u64 result = mont_mul(1, ctx.r2, ctx);  // R mod p: identity in this form
    u64 factor = mont_mul(a, ctx.r2, ctx);  // a*R mod p
    while (exp > 0) {
        if (exp & 1) result = mont_mul(result, factor, ctx);
        exp >>= 1;
        if (exp) factor = mont_mul(factor, factor, ctx);
    }
    return result;
}

// ---------------------------------------------------------------------------
// Deterministic Miller-Rabin for 64-bit p.
// Base sets are provably sufficient below the thresholds used here
// (tightened first-k-prime tiers, plus a 4-base non-prime set below
// 1122004669633); the 12-base set {2..37} is sufficient for all p < 2^64.
// `sieve_covers_37` says the caller only ever passes p that the n-sieve
// already proved coprime to 2..37 (except p itself <= 37), in which case
// the trial-division loop below is redundant for p > 37.
// ---------------------------------------------------------------------------
bool is_prime(u64 p, bool sieve_covers_37) {
    if (p < 2) return false;
    static constexpr u64 kSmall[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (p < 1000 || !sieve_covers_37) {
        for (u64 q : kSmall) {
            if (p % q == 0) return p == q;
        }
    }
    // p > 37 and odd from here on (evens were caught above, or by the
    // sieve, which never marks an even p as composite only when p == 2).
    if ((p & 1) == 0) return p == 2;
#if defined(__GNUC__) || defined(__clang__)
    unsigned r = static_cast<unsigned>(__builtin_ctzll(p - 1));
#else
    unsigned r = 0;
    while (((p - 1) >> r & 1) == 0) ++r;
#endif
    u64 d = (p - 1) >> r;

    // Tightened tiers from OEIS A014233 (smallest strong pseudoprime
    // to the first k prime bases): psi5=2152302898747,
    // psi6=3474749660383, psi7=psi8=341550071728321,
    // psi9=psi10=psi11=3825123056546413051, psi12 > 2^64.
    // For p < 1122004669633 the non-prime set {2,13,23,1662803}
    // (Jaeschke / Sorenson-Webster) needs only 4 bases instead of 5.
    const u64 *bases = kSmall;
    std::size_t num_bases;
    static constexpr u64 kNonPrime[] = {2, 13, 23, 1662803};
    if (p < 1122004669633ULL) {
        bases = kNonPrime;
        num_bases = 4;
    } else if (p < 2152302898747ULL) num_bases = 5;          // 2,3,5,7,11
    else if (p < 3474749660383ULL) num_bases = 6;     // +13
    else if (p < 341550071728321ULL) num_bases = 7;   // +17
    else if (p < 3825123056546413051ULL) num_bases = 9;  // +19,23
    else num_bases = 12;                               // +29,31,37

    const Montgomery ctx = mont_context(p);
    const u64 mont_one = mont_mul(1, ctx.r2, ctx);        // R mod p
    const u64 mont_pminus1 = mont_mul(p - 1, ctx.r2, ctx);
    for (std::size_t i = 0; i < num_bases; ++i) {
        u64 a = bases[i] % p;
        if (a == 0) continue;  // p divides the base: no information
        u64 x = mont_expmod(a, d, ctx);
        if (x == mont_one || x == mont_pminus1) continue;
        bool passes = false;
        for (unsigned j = 1; j < r; ++j) {
            x = mont_mul(x, x, ctx);
            if (x == mont_pminus1) { passes = true; break; }
        }
        if (!passes) return false;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Sieve data: small primes up to `limit`, plus a first-n table
// first_n[prime_index][a] = smallest n >= 1 with q | (s*n + 1) when
// s == a (mod q), or UINT64_MAX when a == 0 (q | s, never killed).
// Built once at startup from modular inverses; the per-s work then
// needs only a table lookup keyed by the incrementally-maintained
// residue s mod q -- no division, no extended GCD.
// ---------------------------------------------------------------------------
struct SieveData {
    std::vector<u64> primes;
    std::vector<std::vector<u64>> first_n;  // parallel to primes
    bool covers_37 = false;
};

SieveData build_sieve(u64 limit) {
    SieveData data;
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
    data.first_n.reserve(data.primes.size());
    for (u64 q : data.primes) {
        std::vector<u64> inv(static_cast<std::size_t>(q), 0);
        if (q > 1) inv[1] = 1;
        for (u64 a = 2; a < q; ++a)  // inv[a] = -floor(q/a) * inv[q%a] mod q
            inv[static_cast<std::size_t>(a)] =
                q - (q / a) * inv[static_cast<std::size_t>(q % a)] % q;
        std::vector<u64> first(static_cast<std::size_t>(q), UINT64_MAX);
        for (u64 a = 1; a < q; ++a) {
            u64 residue = (q - inv[static_cast<std::size_t>(a)]) % q;  // n == -s^{-1} (mod q)
            first[static_cast<std::size_t>(a)] = residue == 0 ? q : residue;
        }
        data.first_n.push_back(std::move(first));
    }
    data.covers_37 = limit >= 37;
    return data;
}

struct SieveClass {
    u64 q;          // small prime
    u64 next_n;     // next n (absolute) with q | (s*n + 1)
    u64 skip_n;     // n where s*n+1 == q (that n is prime, not composite)
};

// smallest_prime_for_s returns 0 when s*n + 1 would exceed the u64
// range before any prime is found.  That is not a "no result" to be
// skipped: continuing (and advancing the resume state) would silently
// drop untested s values.  Abort loudly instead, before any record is
// appended or state written, so the run can be resumed safely.
[[noreturn]] void overflow_abort(u64 s) {
    std::cerr << "\n"
                 "============================================================\n"
                 "!!! INTEGER OVERFLOW - ABORTING !!!\n"
                 "============================================================\n"
              << "s = " << s << ": no prime of the form s*n + 1 was found\n"
              << "before s*n + 1 would exceed the 64-bit range.  Refusing\n"
              << "to skip this s or advance the resume state.\n"
              << "No records were appended and no state was written for\n"
              << "this batch; rerun (or --start at a smaller s) to retry.\n"
              << "============================================================\n"
              << std::flush;
    std::exit(1);
}

// Smallest prime of the form s*n+1, or 0 if s*n+1 would overflow u64.
// The first prime is usually at small n, so blocks are only 64 wide:
// most s are decided after marking a single block.  The per-s class
// list lives in a stack buffer (heap only for sieve limits with more
// than 512 primes) -- no heap allocation in the hot loop.
//
// `s_mods`, when given, holds s mod q for each sieve prime in order
// (initialised by the caller for the first s of a consecutive run).
// It is used and advanced in place to (s+1) mod q, so consecutive
// calls need no division at all.  Pass nullptr for a lone s.
u64 smallest_prime_for_s(u64 s, const SieveData &sieve,
                         std::vector<u64> *s_mods = nullptr) {
    if (s == 0) return 0;
    SieveClass stack_classes[512];
    std::vector<SieveClass> heap_classes;
    SieveClass *classes = stack_classes;
    if (sieve.primes.size() > 512) {
        heap_classes.resize(sieve.primes.size());
        classes = heap_classes.data();
    }
    std::size_t class_count = 0;
    for (std::size_t pi = 0; pi < sieve.primes.size(); ++pi) {
        u64 q = sieve.primes[pi];
        u64 first;
        if (s_mods) {
            u64 a = (*s_mods)[pi];
            u64 next = a + 1;
            if (next == q) next = 0;  // advance residue for the next s
            (*s_mods)[pi] = next;
            first = sieve.first_n[pi][static_cast<std::size_t>(a)];
        } else {
            first = sieve.first_n[pi][static_cast<std::size_t>(s % q)];
        }
        if (first == UINT64_MAX) continue;  // q | s: never killed
        u64 skip_n = UINT64_MAX;
        if (s < q && (q - 1) % s == 0) skip_n = (q - 1) / s;
        classes[class_count++] = {q, first, skip_n};
    }

    std::array<unsigned char, kBlockSize> marked{};
    for (u64 block_start = 1;; block_start += kBlockSize) {
        if (block_start > (UINT64_MAX - 1) / s) return 0;
        marked.fill(0);
        for (std::size_t ci = 0; ci < class_count; ++ci) {
            SieveClass &c = classes[ci];
            while (c.next_n - block_start < kBlockSize) {  // next_n >= block_start
                if (c.next_n != c.skip_n)
                    marked[static_cast<std::size_t>(c.next_n - block_start)] = 1;
                c.next_n += c.q;
            }
        }
        for (std::size_t i = 0; i < kBlockSize; ++i) {
            if (marked[i]) continue;
            u64 n = block_start + i;
            if (n > (UINT64_MAX - 1) / s) return 0;
            u64 p = s * n + 1;
            if (is_prime(p, sieve.covers_37)) return p;
        }
    }
}

// ---------------------------------------------------------------------------
// CSV resume support.
// ---------------------------------------------------------------------------
std::pair<u64, u64> last_spot(const std::string &filename) {
    std::ifstream in(filename);
    if (!in) return {0, 0};
    std::string line;
    u64 last_s = 0, last_p = 0;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        auto comma = line.find(',');
        if (comma == std::string::npos) continue;
        try {
            u64 parsed_s = std::stoull(line.substr(0, comma));
            u64 parsed_p = std::stoull(line.substr(comma + 1));
            last_s = parsed_s;
            last_p = parsed_p;
        } catch (...) {
            return {last_s, last_p};
        }
    }
    return {last_s, last_p};
}

bool file_exists(const std::string &filename) {
    std::ifstream in(filename);
    return static_cast<bool>(in);
}

// ---------------------------------------------------------------------------
// Resume state: "<output>.state" holds "next_s max_p" on one line.
// next_s is the first s not yet tested; it is advanced after every
// completed run, whether or not that run found a record.  The file is
// only written once a run finishes (via a temp file + rename), so an
// interrupted run never advances past untested values.
// ---------------------------------------------------------------------------
struct ResumeState {
    u64 next_s = 0;
    u64 max_p = 0;
    bool valid = false;
};

ResumeState read_state(const std::string &filename) {
    std::ifstream in(filename);
    if (!in) return {};
    ResumeState state;
    if (in >> state.next_s >> state.max_p && state.next_s > 0) state.valid = true;
    return state;
}

void write_state(const std::string &filename, u64 next_s, u64 max_p) {
    const std::string tmp = filename + ".tmp";
    {
        std::ofstream out(tmp, std::ios::trunc);
        if (!out) {
            std::cerr << "Could not write state file " << tmp << "\n";
            return;
        }
        out << next_s << ' ' << max_p << '\n';
        out.flush();
        if (!out) {
            std::cerr << "Failed writing state file " << tmp << "\n";
            return;
        }
    }
    std::remove(filename.c_str());  // std::rename may not replace on Windows
    if (std::rename(tmp.c_str(), filename.c_str()) != 0) {
        std::ofstream out(filename, std::ios::trunc);
        if (out) out << next_s << ' ' << max_p << '\n';
    }
}

bool append_records(const std::string &filename,
                    const std::vector<std::pair<u64, u64>> &records) {
    if (records.empty()) return true;
    std::ofstream out(filename, std::ios::app);
    if (!out) {
        std::cerr << "Could not open " << filename << " for appending\n";
        return false;
    }
    bool need_sep = false;
    {
        std::ifstream in(filename, std::ios::binary | std::ios::ate);
        if (in && in.tellg() > 0) {
            in.seekg(-1, std::ios::end);
            char last = 0;
            if (in.get(last)) need_sep = (last != '\n');
        }
    }
    for (auto [s, p] : records) {
        if (need_sep) out << '\n';
        out << s << ',' << p;
        need_sep = true;
    }
    return static_cast<bool>(out);
}

// ---------------------------------------------------------------------------
// Two-line display (stderr, terminals only by default).
//
// Exactly two lines, kept on screen at all times and updated only when
// a batch finishes (never mid-batch):
//   line 1: last s/p recorded, how long the last batch took, and the
//           last s tested (the final value of the batch)
//   line 2: how long the process has been running and the overall
//           average rate (total s tested / total runtime)
// The lines are redrawn in place (cursor-up + '\r', padded to erase
// leftovers) when a batch completes; during a batch the previous
// batch's values stay visible.  When stderr is not a terminal the
// display stays off and the program falls back to the old
// startup-line + per-batch-summary output.
// ---------------------------------------------------------------------------
enum class ProgressMode { Auto, Force, Off };

bool stderr_is_terminal() {
#if defined(_WIN32)
    HANDLE h = GetStdHandle(STD_ERROR_HANDLE);
    DWORD mode = 0;
    if (!GetConsoleMode(h, &mode)) return false;
    // ANSI/VT sequences (cursor-up) need this enabled on the console.
    SetConsoleMode(h, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
    return true;
#else
    return isatty(STDERR_FILENO) != 0;
#endif
}

struct TwoLineDisplay {
    bool enabled_ = false;
    bool drawn_ = false;
    std::size_t last_len1_ = 0, last_len2_ = 0;
    std::chrono::steady_clock::time_point overall_start_{};

    TwoLineDisplay(ProgressMode mode) {
        enabled_ = (mode == ProgressMode::Force) ||
                   (mode == ProgressMode::Auto && stderr_is_terminal());
        if (enabled_) overall_start_ = std::chrono::steady_clock::now();
    }

    bool enabled() const { return enabled_; }

    double runtime_seconds() const {
        return std::chrono::duration<double>(
                   std::chrono::steady_clock::now() - overall_start_)
            .count();
    }

    // Put the two placeholder lines on screen before the first batch
    // finishes; later batches leave the previous results in place
    // until they complete, so the lines are always there.
    void begin_batch() {
        if (!enabled_ || drawn_) return;
        draw("last record: s=-, p=-  |  last batch: -  |  last tested: s=-",
             "overall: running " + fmt1(runtime_seconds()) + "s, avg rate -/s");
    }

    void draw(const std::string &line1, const std::string &line2) {
        std::string l1 = line1, l2 = line2;
        // Pad to the previous width so a shorter line erases leftovers.
        if (l1.size() < last_len1_) l1.append(last_len1_ - l1.size(), ' ');
        if (l2.size() < last_len2_) l2.append(last_len2_ - l2.size(), ' ');
        last_len1_ = l1.size();
        last_len2_ = l2.size();
        // '\n' alone is translated to CRLF by the Windows CRT, and a
        // leading '\r' fixes the column on POSIX, so this is exactly
        // two lines on both (no stray blank lines).
        if (drawn_) std::cerr << "\x1b[2A";
        std::cerr << "\r" << l1 << "\n" << "\r" << l2 << "\n" << std::flush;
        drawn_ = true;
    }

    // Called once a batch has been searched, appended and checkpointed.
    void finish_batch(u64 last_s, u64 last_p, bool has_last, u64 last_tested,
                      double batch_seconds, double avg_rate) {
        if (!enabled_) return;
        draw("last record: s=" + (has_last ? commas(last_s) : "-") +
                 ", p=" + (has_last ? commas(last_p) : "-") +
                 "  |  last batch: " + fmt1(batch_seconds) + "s" +
                 "  |  last tested: s=" + commas(last_tested),
             "overall: running " + fmt1(runtime_seconds()) + "s, avg rate " +
                 commas(static_cast<unsigned long long>(avg_rate)) + "/s");
    }

    // Integer with comma separators, e.g. 1234567 -> "1,234,567".
    static std::string commas(unsigned long long v) {
        std::string digits = std::to_string(v);
        std::string out;
        for (std::size_t i = 0; i < digits.size(); ++i) {
            if (i > 0 && (digits.size() - i) % 3 == 0) out += ',';
            out += digits[i];
        }
        return out;
    }

    // Fixed one-decimal number with comma separators in the integer
    // part, e.g. 1234.5 -> "1,234.5".
    static std::string fmt1(double v) {
        std::ostringstream out;
        out.setf(std::ios::fixed);
        out.precision(1);
        out << v;
        std::string s = out.str();
        const auto dot = s.find('.');
        if (dot == std::string::npos) return s;
        std::string int_part = s.substr(0, dot);
        const bool negative = !int_part.empty() && int_part.front() == '-';
        std::string grouped;
        for (std::size_t i = negative ? 1 : 0; i < int_part.size(); ++i) {
            if (i > (negative ? 1 : 0) && (int_part.size() - i) % 3 == 0)
                grouped += ',';
            grouped += int_part[i];
        }
        return (negative ? "-" : "") + grouped + s.substr(dot);
    }

};

void print_usage(const char *prog) {
    std::cout
        << "Usage: " << prog
        << " [--output FILE] [--start N] [--steps N] [--threads T] [--sieve LIMIT]\n"
        << " [--state FILE] [--single S] [--forever] [--progress|--no-progress]\n"
        << "  --output   CSV file to read/write (default: exhaustive_results.csv)\n"
        << "  --start    first s to test, inclusive (default: resume from the state\n"
        << "             file -- the first s not yet tested -- or last s in CSV + 1,\n"
        << "             or 1).  The state file advances after every completed run,\n"
        << "             even one that found no new record; pass --start explicitly\n"
        << "             to override, or delete the state file to restart.\n"
        << "  --state    state file to read/write (default: <output>.state)\n"
        << "  --steps    number of s values to test (default: " << kDefaultSteps << ")\n"
        << "  --threads  worker threads (default: hardware_concurrency)\n"
        << "  --gpu-threads  host threads for the GPU path's largest-prime-\n"
        << "             factor computation (default: a quarter of\n"
        << "             hardware_concurrency, leaving the rest free)\n"
        << "  --low-priority  run at BelowNormal priority (Windows) /\n"
        << "             nice +10, so other apps preempt the search\n"
        << "  --gpu      search with the CUDA GPU path instead of CPU threads\n"
        << "             (requires a CUDA build; --cpu selects the CPU path,\n"
        << "             the default; on any GPU failure the batch falls back\n"
        << "             to CPU.  --single always uses the CPU path)\n"
        << "  --hybrid   search with GPU and CPU threads concurrently on\n"
        << "             disjoint s ranges (85% GPU / 15% CPU, merged in s\n"
        << "             order; on GPU failure the GPU range is redone on\n"
        << "             CPU).  Requires a CUDA build.\n"
        << "  --sieve    sieve primes up to LIMIT (default: " << kDefaultSieveLimit
        << " CPU / " << kDefaultGpuSieveLimit << " GPU)\n"
        << "  --single   print the smallest prime for this one s, then exit\n"
        << "  --forever  keep searching indefinitely in --steps batches,\n"
        << "             checkpointing the state file after each batch (the\n"
        << "             default runs exactly one batch and exits).  Ctrl+C /\n"
        << "             killing it mid-batch loses at most that batch -- it\n"
        << "             is re-tested on the next run, never skipped.\n"
        << "  --progress  force the two-line display on stderr (last s/p\n"
        << "             recorded and last batch duration, plus total\n"
        << "             runtime and overall average rate), updated only\n"
        << "             when a batch finishes; --no-progress disables it.\n"
        << "             Default: on only when stderr is a terminal,\n"
        << "             otherwise the old startup/summary lines are printed.\n";
}

// CPU sub-chunk search for [start, start+steps).  Returns per-sub-chunk
// record lists (each filtered only by its own sub-chunk running maximum);
// the caller merges them in s order against the global running maximum.
// Used by both the plain CPU path and the --hybrid path (where the CPU
// half runs in a thread while the GPU half runs in the main thread).
std::vector<std::vector<std::pair<u64, u64>>> cpu_subchunk_records(
    u64 start, u64 steps, const SieveData &sieve, unsigned threads) {
    constexpr u64 kSubChunkSize = 1024;
    const u64 num_subchunks = (steps + kSubChunkSize - 1) / kSubChunkSize;
    std::vector<std::vector<std::pair<u64, u64>>> sub_results(num_subchunks);
    std::atomic<u64> next_subchunk{0};
    std::vector<std::thread> workers;
    workers.reserve(threads);
    for (unsigned t = 0; t < threads; ++t) {
        workers.emplace_back([&] {
            for (;;) {
                u64 idx = next_subchunk.fetch_add(1, std::memory_order_relaxed);
                if (idx >= num_subchunks) break;
                u64 lo = start + idx * kSubChunkSize;
                u64 hi = lo + std::min(kSubChunkSize, start + steps - lo);
                std::vector<u64> s_mods;
                s_mods.reserve(sieve.primes.size());
                for (u64 q : sieve.primes) s_mods.push_back(lo % q);
                u64 local_max = 0;
                for (u64 s = lo; s < hi; ++s) {
                    u64 p = smallest_prime_for_s(s, sieve, &s_mods);
                    if (p == 0) overflow_abort(s);  // s*n + 1 overflowed u64
                    if (p > local_max) {
                        sub_results[idx].emplace_back(s, p);
                        local_max = p;
                    }
                }
            }
        });
    }
    for (auto &w : workers) w.join();
    return sub_results;
}

}  // namespace

int main(int argc, char *argv[]) {
    std::string output = "exhaustive_results.csv";
    u64 start = 0;  // 0 = resume
    bool start_given = false;
    u64 steps = kDefaultSteps;
    unsigned threads = 0;
    unsigned gpu_threads = 0;  // 0 = a quarter of hardware_concurrency
    bool low_priority = false;
    u64 sieve_limit = kDefaultSieveLimit;
    bool sieve_given = false;
    u64 single_s = 0;
    bool single_given = false;
    std::string state_path;
    bool state_given = false;
    bool forever = false;
    bool use_gpu = false;
    bool hybrid = false;
    ProgressMode progress_mode = ProgressMode::Auto;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto next = [&](const char *name) -> std::string {
            if (i + 1 >= argc) { std::cerr << name << " needs a value\n"; std::exit(1); }
            return argv[++i];
        };
        if (arg == "--help" || arg == "-h") { print_usage(argv[0]); return 0; }
        else if (arg == "--output") output = next("--output");
        else if (arg == "--start") { start = std::stoull(next("--start")); start_given = true; }
        else if (arg == "--steps") steps = std::stoull(next("--steps"));
        else if (arg == "--threads") threads = static_cast<unsigned>(std::stoul(next("--threads")));
        else if (arg == "--gpu-threads") gpu_threads = static_cast<unsigned>(std::stoul(next("--gpu-threads")));
        else if (arg == "--low-priority") { low_priority = true; }
        else if (arg == "--sieve") { sieve_limit = std::stoull(next("--sieve")); sieve_given = true; }
        else if (arg == "--state") { state_path = next("--state"); state_given = true; }
        else if (arg == "--single") { single_s = std::stoull(next("--single")); single_given = true; }
        else if (arg == "--forever" || arg == "--continuous") { forever = true; }
        else if (arg == "--gpu") { use_gpu = true; hybrid = false; }
        else if (arg == "--hybrid") { hybrid = true; use_gpu = false; }
        else if (arg == "--cpu") { use_gpu = false; hybrid = false; }
        else if (arg == "--progress") { progress_mode = ProgressMode::Force; }
        else if (arg == "--no-progress") { progress_mode = ProgressMode::Off; }
        else { std::cerr << "Unknown argument: " << arg << "\n"; print_usage(argv[0]); return 1; }
    }
    if (threads == 0) {
        unsigned hw = std::thread::hardware_concurrency();
        threads = hw == 0 ? 1 : hw;
    }
    if (gpu_threads == 0) {
        unsigned hw = std::thread::hardware_concurrency();
        gpu_threads = hw == 0 ? 1 : std::max(1u, hw / 4);
    }
    if (steps == 0 || threads == 0 || gpu_threads == 0) { std::cerr << "steps and threads must be > 0\n"; return 1; }
    if (low_priority) {
#if defined(_WIN32)
        SetPriorityClass(GetCurrentProcess(), BELOW_NORMAL_PRIORITY_CLASS);
#else
        nice(10);
#endif
    }
    if (use_gpu || hybrid) {
#if !defined(DP_WITH_CUDA)
        std::cerr << "--gpu/--hybrid require a CUDA build (nvcc); this binary is CPU-only\n";
        return 1;
#else
        if (!gpu_search::available()) {
            std::cerr << "No CUDA device available\n";
            return 1;
        }
#endif
    }

    if (!state_given) state_path = output + ".state";

    // Resume: prefer the state file (first untested s), falling back to
    // the last CSV record.  Taking the max of both never skips a value,
    // so a manually-edited CSV cannot make resume miss anything.
    u64 initial_max_p = 0;
    u64 previous_next_s = 0;  // next_s recorded in the state file, if any
    bool resumed = false;
    if (!single_given) {
        auto state = read_state(state_path);
        if (state.valid) {
            previous_next_s = state.next_s;
            initial_max_p = state.max_p;
            if (!start_given) { start = state.next_s; resumed = true; }
        }
        if (file_exists(output)) {
            auto last = last_spot(output);
            initial_max_p = std::max(initial_max_p, last.second);
            if (!start_given) {
                start = std::max(start, last.first + 1);
                resumed = true;
            }
        }
    }
    if (!start_given && !resumed) start = 1;
    if (start == 0) start = 1;
    if (steps > UINT64_MAX - start) { std::cerr << "start + steps overflows u64\n"; return 1; }
    if (sieve_limit > 100000000ULL) { std::cerr << "--sieve too large\n"; return 1; }
    // Without an explicit --sieve, the GPU path uses its own optimum (50);
    // the CPU SieveData below is always built from sieve_limit (100).
    const u64 gpu_sieve_limit = sieve_given ? sieve_limit
        : ((use_gpu || hybrid) ? kDefaultGpuSieveLimit : sieve_limit);

    const SieveData sieve = build_sieve(sieve_limit);

    if (single_given) {
        if (single_s == 0) {
            std::cerr << "s must be > 0\n";
            return 1;
        }
        u64 p = smallest_prime_for_s(single_s, sieve);
        if (p == 0) overflow_abort(single_s);  // s*n + 1 overflowed u64
        std::cout << single_s << "," << p << "\n";
        return 0;
    }

    // One batch per iteration; with --forever, loop until killed.
    // State is checkpointed after each batch, so an interruption loses
    // at most the batch in progress (re-tested next time, never skipped).
    TwoLineDisplay display(progress_mode);
    bool first_batch = true;
    u64 total_tested = 0;  // s tested by completed batches this process
    // Last record ever written to the CSV (0, 0 if none yet); updated
    // from each batch that finds a new record, so line 1 keeps showing
    // the most recent record even when a batch finds none.
    u64 last_s = 0, last_p = 0;
    if (file_exists(output)) {
        auto last = last_spot(output);
        last_s = last.first;
        last_p = last.second;
    }
    for (;;) {
    if (steps > UINT64_MAX - start) { std::cerr << "start + steps overflows u64\n"; return 1; }
    // Partition [start, start+steps) into contiguous chunks.
    auto t_start = std::chrono::steady_clock::now();
    const std::string backend_desc =
        hybrid ? "GPU+CPU (hybrid, 85/15)" :
                 (use_gpu ? "GPU" : std::to_string(threads) + " thread(s)");
    if (display.enabled()) {
        // Draw the placeholder lines once, before the first batch
        // finishes; afterwards the previous batch's values stay up.
        display.begin_batch();
    } else {
        std::cerr << (first_batch ? "Starting: " : "Restarting (--forever): ")
                  << "s in [" << start << ", " << start + steps - 1
                  << "], " << backend_desc << ", sieve <= " << sieve_limit
                  << ((gpu_sieve_limit != sieve_limit)
                          ? (" (GPU " + std::to_string(gpu_sieve_limit) + ")") : "")
                  << " (output: " << output << ")\n" << std::flush;
    }
    first_batch = false;
    std::vector<std::pair<u64, u64>> records;
    u64 max_p = initial_max_p;
    bool gpu_ok = false;
    if (hybrid) {
#if defined(DP_WITH_CUDA)
        // GPU takes the first 85% of the batch, CPU threads the last
        // 15%, concurrently (balanced for GPU ~18.6M s/s at sieve 50
        // vs CPU ~3.2M s/s at sieve 100, 12 threads; at 80/20 the CPU
        // range was the bottleneck).  GPU results are already record-filtered
        // against initial_max_p (they are the first range), so CPU
        // sub-chunk records are merged against the GPU final maximum.
        // On GPU failure the GPU range is redone on CPU (after joining
        // the CPU thread, to avoid oversubscription) and merged first.
        const u64 gpu_steps = steps >= 2 ? std::max<u64>(1, steps * 85 / 100)
                                         : steps;
        const u64 cpu_start = start + gpu_steps;
        const u64 cpu_steps = steps - gpu_steps;
        std::vector<std::vector<std::pair<u64, u64>>> cpu_sub;
        std::thread cpu_thread;
        if (cpu_steps > 0) {
            cpu_thread = std::thread([&] {
                cpu_sub = cpu_subchunk_records(cpu_start, cpu_steps, sieve,
                                               threads);
            });
        }
        std::string gpu_err;
        bool gpu_overflowed = false;
        u64 gpu_overflow_s = 0;
        gpu_ok = gpu_search::batch(start, gpu_steps, gpu_sieve_limit,
                                   initial_max_p, records, max_p, gpu_err,
                                   gpu_overflowed, gpu_overflow_s, gpu_threads);
        if (cpu_thread.joinable()) cpu_thread.join();
        if (!gpu_ok && gpu_overflowed) overflow_abort(gpu_overflow_s);
        if (!gpu_ok) {
            std::cerr << "GPU batch failed (" << gpu_err
                      << "); redoing GPU range on CPU\n";
            records.clear();
            max_p = initial_max_p;
            auto first_sub = cpu_subchunk_records(start, gpu_steps, sieve,
                                                  threads);
            for (const auto &sub_res : first_sub)
                for (auto [s, p] : sub_res)
                    if (p > max_p) { records.emplace_back(s, p); max_p = p; }
        }
        for (const auto &sub_res : cpu_sub)
            for (auto [s, p] : sub_res)
                if (p > max_p) { records.emplace_back(s, p); max_p = p; }
#else
        gpu_ok = false;  // unreachable: --hybrid rejected in CPU-only builds
#endif
    } else if (use_gpu) {
#if defined(DP_WITH_CUDA)
        std::string gpu_err;
        bool gpu_overflowed = false;
        u64 gpu_overflow_s = 0;
        gpu_ok = gpu_search::batch(start, steps, gpu_sieve_limit, initial_max_p,
                                   records, max_p, gpu_err, gpu_overflowed,
                                   gpu_overflow_s, gpu_threads);
        if (!gpu_ok && gpu_overflowed) overflow_abort(gpu_overflow_s);  // no fallback
        if (!gpu_ok)
            std::cerr << "GPU batch failed (" << gpu_err
                      << "); falling back to CPU\n";
#else
        gpu_ok = false;
#endif
    }
    if (!gpu_ok && !hybrid) {
        auto sub_results = cpu_subchunk_records(start, steps, sieve, threads);
        for (const auto &sub_res : sub_results)
            for (auto [s, p] : sub_res)
                if (p > max_p) { records.emplace_back(s, p); max_p = p; }
    }

    auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(
                       std::chrono::steady_clock::now() - t_start).count();
    bool appended = append_records(output, records);

    // Advance the resume point only after the run completed and any
    // records were written.  Never move it backwards: an explicit
    // --start run over already-tested values must not rewind it.
    u64 final_next_s = std::max(start + steps, previous_next_s);
    if (appended) write_state(state_path, final_next_s, max_p);
    else std::cerr << "State not advanced (records could not be written)\n";

    if (!display.enabled()) {
        std::cout << "Tested s in [" << start << ", " << start + steps - 1
                  << "] with " << backend_desc << " in " << elapsed << " ms\n";
        std::cout << "New records: " << records.size()
                  << " (running maximum p = " << max_p << ")\n";
        if (!records.empty()) std::cout << "Last record: s=" << records.back().first
                                        << ", p=" << records.back().second << "\n";
        std::cout << "Next run will resume at s = " << final_next_s
                  << " (state: " << state_path << ")\n";
    }
    // Batch finished: update the two display lines in place.  This is
    // the only time they change -- nothing is printed mid-batch, and
    // looping back leaves the previous values on screen until the
    // next batch completes.
    total_tested += steps;
    if (appended && !records.empty()) {
        last_s = records.back().first;
        last_p = records.back().second;
    }
    if (display.enabled()) {
        const double batch_seconds = elapsed / 1000.0;
        const double runtime = display.runtime_seconds();
        display.finish_batch(last_s, last_p, last_p != 0, start + steps - 1,
                             batch_seconds,
                             runtime > 0 ? total_tested / runtime : 0.0);
    }
    if (!forever || !appended) return appended ? 0 : 1;
    start = final_next_s;
    initial_max_p = max_p;
    previous_next_s = final_next_s;
    }  // end batch loop
    return 0;  // unreachable
}

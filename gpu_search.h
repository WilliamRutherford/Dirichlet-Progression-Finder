// Parallel GPU search path for DirichletProgression.
//
// This is a drop-in alternative to the CPU worker-thread search in
// DirichletProgression.cpp: same record definition (smallest prime of the
// form s*n + 1, kept only when it beats every previous p), same sieve over
// n, same deterministic Miller-Rabin tiers.  The only difference is that
// one CUDA thread handles each s and the running-maximum merge happens on
// the host in s order.
//
// The CPU path remains the default and is completely untouched by this
// module; select the backend at runtime with --gpu / --cpu.  If a GPU
// batch fails for any reason, the caller falls back to the CPU path for
// that batch, so a GPU failure can never skip or corrupt the search.
//
// Compiled only into builds made with nvcc (see README "GPU build").
// Without DP_WITH_CUDA, DirichletProgression.cpp compiles and runs as a
// pure CPU program and --gpu is rejected at startup.

#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace gpu_search {

// True when a CUDA device is present.
bool available();

// Search s in [start, start + steps) with the GPU, keeping only primes
// larger than initial_max_p (the running maximum from earlier s values).
// On success, records holds the new record-breaking (s, p) pairs in s
// order and final_max_p is the updated running maximum.  Returns false
// (with a description in `err`) on any CUDA failure, in which case the
// caller should fall back to the CPU search for the same range.  If a
// result is 0 (s*n + 1 would exceed the u64 range), `overflowed` is set
// and the caller must abort rather than fall back or skip that s.
// host_threads caps the threads used for the host-side largest-prime-
// factor computation (Pocklington path); 0 means a quarter of
// hardware_concurrency, leaving three quarters free for other work.
bool batch(std::uint64_t start, std::uint64_t steps, std::uint64_t sieve_limit,
           std::uint64_t initial_max_p,
           std::vector<std::pair<std::uint64_t, std::uint64_t>> &records,
           std::uint64_t &final_max_p, std::string &err, bool &overflowed,
           std::uint64_t &overflow_s, unsigned host_threads = 0);

}  // namespace gpu_search

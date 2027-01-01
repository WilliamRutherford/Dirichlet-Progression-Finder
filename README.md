# Dirichlet Progression Finder

Finds the smallest primes of the form `s*n + 1`.

## Results

The results are stored in `exhaustive_results.csv` in ascending order of
`s`, strictly increasing in `p`. If there is a gap between these numbers,
it means the result was smaller than a previous result. This is sufficient
to find an upper bound, and avoids needing to store every pair.

Given a value `s`, we return a value `p` such that `s*n + 1 = p` is the
smallest prime of this form. Only record-breaking results are kept: a
result is recorded only when its `p` is larger than every `p` found for a
smaller `s`. The search always starts at `n = 1` and stops at the first
prime, so every recorded `p` is the true smallest prime for its `s`.

This data can be used to compute a potential upper bound, and the upper
bound of the data is less than any data previously published.

## Use

Build with the included `Makefile` (from an MSYS2 UCRT64 shell on
Windows, or a normal terminal on Linux/macOS):

```
make            # CPU and GPU executables (GPU skipped if nvcc is missing)
make cpu        # CPU only: DirichletProgression
make gpu        # GPU only: DirichletProgression-gpu
make check      # build both and verify CPU/GPU outputs are byte-identical
make clean      # remove both executables
```

Useful overrides: `make gpu CUDA_ARCH=sm_90`, `make gpu DP_BLOCK=128
DP_TILE=4`, `make DEBUG=1`, `make cpu CXXFLAGS="..."`. The CPU build
also works with any C++17 compiler directly:

```
g++ -O3 -march=native -std=c++17 -pthread -o DirichletProgression DirichletProgression.cpp
```

Run:

```
./DirichletProgression [--output FILE] [--start N] [--steps N] [--threads T] [--sieve LIMIT]
./DirichletProgression --single S
```

- `--output FILE` — CSV file to read/write (default:
  `exhaustive_results.csv`). New records are appended in a single write.
- `--start N` — first `s` to test, inclusive. Default: resume from the
  state file (see below), or the last `s` in the CSV plus 1, or 1.
- `--state FILE` — state file to read/write (default: `<output>.state`).

### Resuming ("where we left off")

Each completed run writes a sidecar state file (`exhaustive_results.csv.state`
by default) containing the first `s` not yet tested and the running
maximum `p`. The state is written only after a run finishes, via a
temporary file and rename, so an interrupted run never advances past
untested values.

Because records get rarer as `s` grows, a run may find no new record at
all — the state file still advances, so the next run (with no `--start`)
picks up exactly where the previous one stopped instead of re-testing
everything after the last record. An explicit `--start` run never moves
the resume point backwards. Delete the state file to restart from the
last CSV record (or from `s = 1` if there is no CSV).
- `--steps N` — number of `s` values to test (default: `100000000`).
- `--threads T` — worker threads (default: hardware concurrency). Each
  `s` is independent except for the running maximum, so chunks are
  computed in parallel and merged in `s` order afterwards.
- `--gpu-threads T` — host threads for the GPU path's largest-prime-factor
  computation (default: a quarter of hardware concurrency, e.g. 3
  of 12 on a Ryzen 5 3600, leaving 9 free for other work;
  `--gpu-threads 12` restores the old full-machine behaviour).
  Pre-Barrett, 10 of 12 measured a wash vs 12 (3,263 vs 3,284 ms
  median for 100M `s` at sieve 50), while 6 of 12 cost +27%
  (4,022 vs 3,167 ms) and 9 of 12 +3.2% with a wide 3,211–3,710
  ms spread. Barrett reciprocal division in the factorization
  (~2× faster, `bench/factor_early_exit.cpp`) restored the
  6-thread default: unloaded A/B median 3,142 ms (6 threads +
  Barrett) vs 3,308 ms (12-thread control), all byte-identical.
  Isolated Barrett factorization is 21.8 ms per 1M `s` at 3
  threads (27–34 ms at 2), and unloaded A/B confirmed the
  3-thread default: median 3,102 ms (3 threads + Barrett) vs
  3,240 ms (12-thread control), candidate faster in all 8
  pairs, all byte-identical. The CPU was never the throughput
  bottleneck (kernel ~13 ms per 1M `s`), but factorization
  above the kernel+copy window made chunks wait at the
  `std::async` join; Barrett pulls 3 threads under that
  window. An early-exit variant of the
  factorization (retiring an `s` once `q² > residual` proves its
  residual prime, plus sweeps and a `residual >= q` guard) was
  prototyped in the same bench and rejected: 30–45% slower than the
  plain scan at every thread count (all outputs identical) — the
  multiples iteration dominates and most residuals only become
  provably prime near the end of the prime list, so there is little
  work to skip. Moving the factorization to the GPU was also
  rejected: a segmented prototype (one block per 1024 `s`, then a
  warp-local variant with one 512-`s` subrange per warp and Barrett
  first multiples) took 357–485 ms, then 96–99 ms per 1M `s` at
  `s = 1125873176308` (vs 35–56 ms host single-threaded, 21.8 ms at
  3 host threads). An ablation doing zero multiples work — just the
  prime loop, first-multiple computation and warp synchronisation —
  still took 74–80 ms, so the serial per-prime loop paid once per
  warp (82,905 primes × 1,953 warps) dominates; host factorization
  pays it only once per worker. `gpu_search.cu` is unchanged.
  One host-side improvement did land: the worker now uses exponent
  passes for `q > 2` (multiples of `q`, then `q^2`, then `q^3`, ...,
  exactly one Barrett division per visit, since divisibility by `q`
  is guaranteed once smaller coprime primes have been removed)
  while keeping the while-loop for `q = 2`, where exponent passes
  would double the visits. Isolated in `bench/factor_powpass.cpp`
  this was faster at the 3-thread default and best-or-tied at 2/6/12
  threads (pure exponent passes only won single-threaded; a
  Barrett-computed first multiple was a wash). Gated with `make check`
  and a byte-identical 2.1M-s frontier run, then confirmed unloaded
  end-to-end (sieve 50/50, 4 reps): median 2,950 ms vs 2,983 ms
  (−1.1%, candidate faster in 3 of 4 pairs, all 16 runs
  byte-identical).
- `--low-priority` — run at BelowNormal priority (Windows) / `nice +10`,
  so other applications preempt the search when they compete for CPU.
- `--sieve LIMIT` — sieve primes up to `LIMIT` (default: `100` on the CPU
  path, `50` on the GPU path — see below). For a
  fixed `s`, `s*n + 1` is divisible by a small prime `q` exactly when
  `n` lies in one residue class mod `q`; those classes are marked in
  blocks of 64 before any primality test, eliminating ~88% of
  candidates with additions only. Primality is a deterministic
  Miller–Rabin test using Montgomery multiplication (no division in
  the hot loop).
- `--single S` — print the smallest prime for this one `s`, then exit
  (always uses the CPU path).
- `--gpu` / `--cpu` — select the search backend at runtime (`--cpu` is
  the default). `--gpu` uses the parallel CUDA path in `gpu_search.cu`
  (same sieve and Miller–Rabin tiers, with incremental residues across
  consecutive `s`); it requires a
  CUDA build (see below). On any GPU failure the batch falls back to the
  CPU path, so a GPU error can never skip or corrupt the search.
- `--hybrid` — run the GPU and CPU threads concurrently on disjoint `s`
  ranges within each batch (85% GPU / 15% CPU), merged in `s` order.
  Requires a CUDA build. On GPU failure the GPU range is redone on CPU
  (after the CPU thread joins) and merged first, so a GPU error can
  never skip or corrupt the search. Verified byte-identical to `--gpu`
  on a 100M-`s` ABBA test at `s = 1125873176308`. The split was
  retuned from 80/20 to 85/15 after the GPU sieve-50/block-128
  speedups, but `--hybrid` is **slower than `--gpu`** in practice
  (13,334 ms vs 4,652 ms on an unloaded 100M-`s` ABBA): the CPU
  range runs inside the MSVC-built GPU executable, whose CPU path
  is ~2.7× slower than the MinGW build (12,759 ms vs 4,692 ms for
  the same 15M `s`, even with `-Xcompiler /O2` — the `__int128`
  shim Montgomery path, not the optimization level). Use `--gpu`
  for production runs; `--hybrid` is kept only as a correctness-
  verified option, and a hard/easy routing split would not help
  (hard `s` cost both paths the same extra Miller–Rabin work).
- `--forever` (alias `--continuous`) — keep searching indefinitely in
  `--steps`-sized batches, checkpointing the state file after each batch.
  Without it, the program runs exactly one batch and exits; returning to
  the shell prompt means the batch completed, not that it crashed. To
  search continually, use e.g. `./DirichletProgression --forever`.
  Ctrl+C / killing it mid-batch loses at most that batch
  (it is re-tested next time, never skipped).

When stderr is a terminal, exactly two lines are kept on screen and
updated only when a batch finishes (nothing is printed mid-batch):
line 1 shows the last s/p recorded, how long the last batch took, and
the last s tested (the final value of the batch), and line 2 shows how
long the process has been running and the overall average rate (total
s tested / total runtime), accumulating across `--forever` batches.
Numbers use comma separators. `--progress` forces this display even when stderr
is not a terminal; `--no-progress` disables it. Otherwise each batch
prints one line to stderr (`Starting:` for the first batch,
`Restarting (--forever):` for each subsequent one) and a summary to
stdout.

### GPU build (separate executable)

The CPU build above is unchanged and remains the default. A separate GPU
executable is built with nvcc (the shared source compiles under MSVC via
`_MSC_VER`-only limb-based Montgomery code, since MSVC has no `__int128`;
the CUDA kernel itself uses 32-bit limbs throughout):

```
make gpu        # nvcc -O3 -arch=sm_120 -std=c++17 -DDP_WITH_CUDA ...
```

On Windows this needs an MSVC host compiler (`cl.exe`) in PATH — `make
gpu` auto-locates the newest MSVC Build Tools / Windows Kits x64 install
if it is missing, so a CUDA-only PATH is enough. The equivalent manual
command is:

```
nvcc -O3 -arch=sm_120 -std=c++17 -DDP_WITH_CUDA -Xcompiler /EHsc -Xcompiler /MD -o DirichletProgression-gpu.exe DirichletProgression.cpp gpu_search.cu
```

Then run it with `--gpu` (all other flags, resume state, and `--forever`
behaviour are identical). The GPU kernel is byte-identical to the CPU
path on tested ranges. At the frontier (sieve ≤ 100) it is currently
faster than the 12-thread CPU path on an RTX 5080: about 0.77–0.85 s
vs 1.5–1.6 s for 5M `s` at `s = 824273176308`, measured with the GPU
otherwise idle (the first, cold run took ~1.45 s). The tuning is
sieve-specific: the fast tile kernel covers the common sieve sizes
(4, 10, 12, 15, 25, 32 primes); other limits fall back to a slower
generic GPU kernel, so verify timings before relying on `--gpu` with
an unusual `--sieve`. Larger sieves are not faster on the GPU either
(a hybrid 25-register + local-array kernel for sieves 150–1000 was
measured ~2× slower than sieve 100 at 100M `s`, uncontended). The GPU
default is now sieve 50 (15 primes): an unloaded harness run measured
5,442 ms vs 7,100 ms median for 100M `s` at `s = 1125873176308` (-23.4%,
every candidate run beating every control run, all runs byte-identical);
sieve 37 was a wash against 50 (5,396 vs 5,421 ms, overlapping), so 50
stays the GPU default while the CPU default remains 100. Sieve 131
(32 primes, the largest dispatch-covered sieve) was also rejected
unloaded: 5,858 ms vs 4,618 ms median for 100M `s` at
`s = 1125873176308` (~27% slower, every candidate run slower than
every control run, all runs byte-identical). Literal-constant
(device-resident) primes for the N=25 setup divisions were also rejected
unloaded at sieve 100: 7,336 vs 7,120 ms median for 100M `s` at
`s = 1125873176308` (every candidate run slower than every control run,
all runs byte-identical) — the setup divisions are negligible next to
Miller–Rabin, so the 4.3x isolated setup win does not transfer.
`DP_BLOCK=128` (was 256) beat it by 1.9% unloaded at sieve 50
(5,379 vs 5,483 ms median, every candidate run faster) while
`DP_BLOCK=512` lost by 2.8% (5,631 vs 5,479 ms), so 128 is the default. The Miller–Rabin base
reduction `bases[i] % p` is skipped for `p > 1662803` (all bases are
≤ 1662803, so it is a no-op there): an unloaded harness run measured
6,816 ms vs 6,913 ms median for 100M `s` at `s = 1125873176308`
(~1.4%, all runs byte-identical). `gpu_mont_mul` uses CIOS
(HAC 14.42) on 32-bit limbs with PTX carry chains (`mad.lo`/`mad.hi`
+ `add.cc`/`addc`), replacing the `mul64x64` formulation: an unloaded
harness run measured 6,709 ms vs 6,980 ms median for 100M `s` at
`s = 1125873176308` (~3.9%, every candidate run beating every control
run, all runs byte-identical). The isolated expmod win (~1.7×) did not
show up in contended 5M full-kernel checks, so the unloaded harness
was the deciding test. `DP_TILE=3` was also rejected unloaded
(7,078 ms vs 6,760 ms median for 100M `s`, every candidate run slower
than every control run, all runs byte-identical), so TILE 2 stays the
default. A later round (deferred `max_n` division, `__ffsll` candidate
enumeration in the tile kernel, and allocating the device output buffer
once instead of per 1M-`s` chunk) measured 4,001 ms vs 5,984 ms median
for 100M `s` at `s = 1125873176308` with `--sieve 100` (−33.1%, every
candidate run faster, all 8 runs byte-identical). The kernel-side
changes alone do not explain this — register counts (N=25: 124→120,
N=15: 94→92) and SASS size (10,741 vs 10,837 lines for `<25, 2>`) are
essentially unchanged — so the win is attributed to removing the
per-chunk `cudaMalloc`/`cudaFree` and redundant
`cudaDeviceSynchronize()` on the host. The sieve-50 GPU default was
re-tested on the new kernel: 3,476 ms vs 3,918 ms median for 100M `s`
at `s = 1125873176308` (−11.2%, every candidate run faster, all 8 runs
byte-identical), so sieve 50 stays the GPU default. `DP_TILE=3` was
also re-tested on the new kernel at sieve 100: 3,997 ms vs 3,918 ms
median for 100M `s` (every candidate run slower, all runs
byte-identical). `DP_TILE=4` gave 4,045 ms vs 4,011 ms median
(overlapping ranges, no win), so TILE 2 stays the default. A Pocklington
large-prime-factor path was then added to the GPU tile kernel: when a
prime factor `q` of `s` satisfies `q² > p`, a single short exponentiation
plus `y^q` proves primality (or compositeness) exactly, replacing the
seven MR witnesses; the largest prime factor of each `s` is computed by
parallel segmented trial division on the host, overlapped with the
kernel. Measured unloaded at sieve 50: 3,332 ms vs 4,114 ms median for
100M `s` at `s = 1125873176308` (−19.0%, every candidate run faster, all
8 runs byte-identical; coverage measured at 63.1% of first primes).
Sieve 37 was re-tested on the Pocklington kernel: 3,354 ms vs 3,316 ms
median for 100M `s` at `s = 1125873176308` (overlapping ranges, no
win, all runs byte-identical), so sieve 50 stays the GPU default.
Sieve 25 needed a `case 9` tile dispatch first (it previously fell
back to the generic v1 kernel, measuring 5,327 vs 3,103 ms median);
with the dispatch it was a wash: 3,290 ms vs 3,245 ms median for
100M `s` at `s = 1125873176308` (two pairs each way, all runs
byte-identical), so sieve 50 stays the GPU default.
Sieve 30 (10 primes, `case 10` dispatch) was also re-tested on the
current kernel: 3,259 ms vs 3,186 ms median for 100M `s` at
`s = 1125873176308` (+2.3%, slower in 3 of 4 pairs, all runs
byte-identical), so sieve 50 stays the GPU default.
`DP_TILE=1` was re-tested on the current kernel at sieve 50:
3,140 ms vs 3,106 ms median for 100M `s` at `s = 1125873176308`
(control faster in both pairs, all runs byte-identical), so TILE 2
stays the default. `DP_BLOCK=256` was likewise re-tested on the
current kernel at sieve 50: 3,126 ms vs 3,082 ms median for 100M `s`
at `s = 1125873176308` (control faster in both pairs, all runs
byte-identical), so BLOCK 128 stays the default. `DP_BLOCK=64` was
likewise re-tested on the current kernel at sieve 50: 3,185 ms vs
3,188 ms median for 100M `s` at `s = 1125873176308` (wash, all runs
byte-identical), so BLOCK 128 stays the default. A Montgomery setup
cleanup was then adopted: `gpu_mont_expmod` handles
the low exponent bit directly (saving a wasted `mont_one * factor`
multiply for odd exponents, the MR case) and `gpu_mont_context`
specializes doubling for `p < 2^63`. A first A/B was inconclusive
(3,359 vs 3,518 ms median, overlapping), but a 3-rep confirmation
favored the candidate in every pair (3,078 vs 3,179 ms median);
combined over 10 runs per side: 3,154 vs 3,292 ms mean (−4.2%),
all runs byte-identical. The `R²` entry conversion was then
eliminated: `gpu_mont_context` now builds only `mont_one` (64
doublings instead of 128), small MR bases are encoded by additions
and doublings (`gpu_mont_encode_small`), and the Pocklington path
keeps `y` in Montgomery form (GCD via `|y_mont − mont_one|`, no
decode/re-encode). Measured unloaded at sieve 50: 3,334 ms vs
3,355 ms median (3,314 vs 3,361 ms mean, candidate faster in 7 of 8
runs) for 100M `s` at `s = 1125873176308`, all runs byte-identical —
a small win, kept mainly for the simpler context. A fused
4-instruction `muladd_ptx` (`mad.lo.cc` + `madc.hi` + `add.cc` +
`addc` in one asm block) was then rejected: it did shrink SASS
(27,832 vs 28,360 instruction lines) but measured 3,348 ms vs
3,339 ms median for 100M `s` at `s = 1125873176308` (mean 3,352 vs
3,341 ms, all runs byte-identical) — the SASS win did not translate
end-to-end.
A sliding-window exponentiation (window 4, odd-power table for
`exp >= 256` in `gpu_mont_expmod_mont`) was rejected unloaded at
sieve 50: 3,740 ms vs 3,353 ms median for 100M `s` at
`s = 1125873176308` (+11.5%, every candidate run slower, all runs
byte-identical) — the dynamically-indexed table costs more than the
saved general multiplications. A register-variable window-3
variant (MSB-first, all powers `p2`–`p7` in named registers, no
indexed table, `exp >= 2^28`) was also rejected unloaded at sieve
50: 3,294 ms vs 3,091 ms median for 100M `s` at
`s = 1125873176308` (+6.6%, slower in 7 of 8 pairs, all runs
byte-identical) — the extra register pressure offsets the saved
multiplications. Remaining Pocklington follow-ups were
audited rather than benchmarked: a base-3 retry for inconclusive
base-2 results can never fire, since base 2 was inconclusive on 0 of
2,629,681 eligible candidates in a 1M-`s` frontier audit
(`bench/pocklington_base3.cpp`, all decisions MR-verified); a
prime-power-only extension (`q^a > sqrt(p)` with `q <= sqrt(p)`)
adds only 77 first primes per 1M `s`; and a shared squaring ladder
only helps the generalized path, whose host factorization already
dominates. A dedicated `gpu_mont_square` (full-product formation with 3
multiplications instead of 4, then the two CIOS reduction steps) was
rejected unloaded at sieve 50: 3,619 ms vs 3,471 ms median for 100M `s`
at `s = 1125873176308` (+4.3%, candidate slower in 6 of 8 runs, all
runs byte-identical) — the extra middle-term carry bookkeeping costs
more than the saved `muladd_ptx`. The generalized (multi-factor)
Pocklington path was likewise rejected: even after three host
factorization rewrites, host trial division (~58 ms per 1M-`s` chunk)
could not hide behind the ~13 ms kernel. The cheaper top-2 variant
(two largest prime powers per `s`, O(1) host insertion, one Fermat
check plus a batched GCD; covers `k <= 2`, ~98% of first primes) was
rejected unloaded at sieve 50: 5,021 ms vs 3,473 ms median for 100M `s`
at `s = 1125873176308` (+44.6%, every candidate run slower, all runs
byte-identical) — the extra host insertion and 4x upload dominate any
kernel saving. Re-tested after Barrett division and exponent passes
cut the host cost (two largest distinct prime factors, a shift-only
record, 16 B/`s` upload): still 3,748 ms vs 2,961 ms median
(+26.6%, every pair slower, all 16 runs byte-identical). The
generalized attempt costs ~2 exponentiations plus a Fermat check on
the ~37% of candidates single-`q` misses, most of which are composites
Miller–Rabin rejects with one witness — so the kernel, not the host,
was the blocker both times. The multi-factor Pocklington line is
closed. Chunk size (`DP_CHUNK`, default 1M `s`) was also
re-tested: 1M is the bottom of a U — 256K measured 4,015 ms vs
3,315 ms median (+21.1%) and 512K 3,571 vs 3,336 ms (+7.0%), while
4M measured 3,777 vs 3,300 ms (+14.5%) and 16M 5,141 vs 3,268 ms
(+57.3%) for 100M `s` at `s = 1125873176308`, sieve 50, every
candidate run slower, all runs byte-identical. Small chunks lose
to per-chunk fixed costs and the per-worker trial-prime scan
becoming dominant; large chunks blow the host trial-division
residual arrays out of L3 (1M = ~8.4 MB across 12 workers; 16M =
~132 MB), so factorization grows super-linearly and the GPU
starves. Re-tested post-Barrett at 3 host threads: 2M measured
3,995 vs 3,351 ms (+19.2%) and 4M 5,846 vs 3,132 ms (+86.7%) —
the per-worker slice (699K / 1.4M `s`) is what blows up, not
the chunk total, so 1M stays the default. Double-buffered async copies (ping-pong `d_q`/`d_out`
buffers, pinned staging, next-chunk H2D on a copy stream overlapping
the running kernel, async D2H) were also rejected: 5,325 ms vs
3,165 ms median for 100M `s` at `s = 1125873176308` (+68%, every
candidate run slower, all runs byte-identical) — the stream/event
plumbing serialized worse than the synchronous copies it replaced.
A 32-wide sieve block
(progressive-window first step) was rejected: 4,872 ms vs 3,305 ms
median for 100M `s` at `s = 1125873176308` (+47%, every candidate run
slower, all runs byte-identical) — the per-block prime-loop overhead
doubles while total marking work is unchanged. A split sieve/MR design (separate sieve and
MR kernels so the MR kernel could run at full occupancy) was also
rejected unloaded: 6,922 ms vs 6,700 ms median for 100M `s` at
`s = 1125873176308` (~3.3% slower, every candidate run slower than
every control run, all runs byte-identical) — the fused tile kernel
is already integer-pipe-saturated. Primorial-wheel variants were also
rejected unloaded: a 510510 wheel (primes ≤ 17, 8 blocks) measured
6,757 ms vs 6,612 ms median, and the better-structured 30030 wheel
(primes ≤ 13, 2 blocks, continuation marking, 117 registers) measured
7,134 ms vs 7,166 ms median for 100M `s` at `s = 1125873176308` — a
−0.4% wash with one candidate run slower than every control run, all
8 runs byte-identical. Lookup tables for the per-tile
`s % q` setup were also re-checked boosted (SM ~2,865 MHz): a global
byte table measured 4.0–4.3 B `s`/s vs 4.0 B `s`/s for runtime
division and 106–120 B `s`/s for the incremental form, and
literal-constant (magic-multiply) setup divisions, 4.3× faster than
runtime division in isolation (55–57 B `s`/s vs 13 B `s`/s), were a
wash in the fused kernel (499/488 ms vs 489/478 ms for 5M `s`) — the
25 setup divisions are negligible next to Miller-Rabin.
  An `IMAD.WIDE` muladd (PTX `mul.wide.u32` + 64-bit add, which ptxas
  fuses into a single `IMAD.WIDE.U32` + `IADD.64`, verified in SASS)
  was rejected on a dependent-chain microbenchmark
  (`bench/wide_muladd.cu`): 617-633 Gmuladd/s vs 1,073-1,103
  Gmuladd/s for the current `mad.lo`/`mad.hi` pair - 64-bit multiplies
  are ~10 cycles/op on SM_120 (no dedicated 64-bit ALU), so the
  shorter SASS loses. A binary (Stein) GCD replacing `gpu_gcd`'s
  `a % b` (`bench/binary_gcd.cu`) was also rejected: correct on 1M
  random pairs, but only 4,968 vs 4,140 Mgcd/s in throughput - the
  `div.u64` subroutine pipelines across warps, and one GCD per ~110
  Montgomery multiplies caps the end-to-end win well under 1%.
  Forcing `__launch_bounds__(128, 5)` on the tile kernel was also
  rejected: it drops the N=15 instantiation from 108 to 94 registers
  with 0 spills (4 -> 5 blocks/SM), but measured 3,590 ms vs 3,345 ms
  median for 100M `s` at `s = 1125873176308` (sieve 50, 4 reps,
  slower in every pair, all 16 runs byte-identical) - the kernel is
  integer-pipe-bound, not occupancy-bound, so the extra resident
  blocks only add scheduling pressure.
  A 3-limb CIOS `gpu_mont_mul` for `p < 2^63` (the 4th limb is
  provably zero: the `i=0` partial sum is `< 2^96` and the final
  value is `< 2p < 2^64`, so `T[2]` ends at 0 with one conditional
  subtract; verified against the 4-limb version on 2M adversarial
  pairs in `bench/mont3.cu`, plus `double_mod_small` specialization
  of the small-base encoding) was also a wash: 3,181 ms vs 3,179 ms
  median for 100M `s` at `s = 1125873176308` (sieve 50, 4 reps,
  faster in 2 of 8 runs, all 16 runs byte-identical). The saved
  carry blocks are not on the critical path, so the 4-limb version
  stays.
  Alternative compilers were also tested: Clang 23.1.7 (LLVM NVPTX
  backend, `--cuda-gpu-arch=sm_120`, MSVC host) builds the kernel
  cleanly and byte-identically, but uses far more registers
  (`first_prime_tile_kernel<15, 2>`: 162 vs 94, `<25, 2>`: 254 vs 124
  with stack) and emits ~20% more integer SASS; interleaved 5M-`s`
  A/B runs at sieve 50 were a wash (clang median ~385 ms vs nvcc
  ~387 ms, both byte-identical), so nvcc 13.5 stays the GPU
  compiler. DPX instructions are genomics-specific and not a
  general 64-bit-multiply path on Blackwell.

On an RTX 5080 the kernel is clock-bound: with the GPU otherwise idle
it pins the SM clock at 2,100 MHz (66 W, 43 °C, no power/thermal cap).
Locking the clock to 2,800 MHz (actual 2,797 MHz, 114 W, 47–50 °C)
cuts a 100M-`s` batch from 12,168 ms to 8,515 ms (1.43×); locking to
3,090 MHz (actual 2,970 MHz, 130 W, 51–52 °C) gives 7,933 ms (1.53×) —
roughly linear in clock, with no plateau and still far below the
360 W / temperature limits. The executable deliberately does **not**
lock clocks itself (no CUDA API exists for it, it needs admin and
persistence mode, and a hard kill would leave the GPU locked). Use
the `run_gpu_forever.ps1` launcher instead — it locks the clock,
runs the search, and releases the lock in a `finally` block:

```
# admin PowerShell, GPU otherwise idle:
.\run_gpu_forever.ps1 -Clock 3090 -- --gpu --forever
```

(`bench_dmon.ps1 -LockClock 3090` does the same for a single isolated
batch under `nvidia-smi dmon`.)

Switching the Windows power plan to High performance does not change
this: an unlocked isolated run under High performance still pinned at
2,107 MHz and took 11,757 ms (vs 12,168 ms / 2,100 MHz under
Balanced) — the plan is CPU-side; the GPU driver still does not ramp
this low-power integer kernel, so the clock lock remains the only
thing that demonstrably moves it.

The pin is not workload-specific and not a persisted overclock:
integer, FP32 and FP64 cuBLAS GEMM probes (up to 99% utilization,
118–119 W) all pin at 2,092–2,100 MHz, and stopping MSI Afterburner
plus an elevated `nvidia-smi -rgc` (reset GPU clocks to defaults)
changed nothing — power limit still 360 W, max clocks still 3,090 MHz,
only the spurious "Reliability" throttle flag active (0 µs of
slowdown). A **driver restart** (disable/enable the display adapter)
fixed it: GEMM probes then ran at 2,812–2,872 MHz and the search
kernel did 5M `s` in 558 ms. The pin was driver state accumulated
since boot (likely MSI Afterburner applying its saved profile), so
keep Afterburner closed and do not apply its profile; the clock
lock in `run_gpu_forever.ps1` is now only a fallback for when the
driver again refuses to boost.

Nsight Compute (`--set full`, one `first_prime_tile_kernel` launch
of a 5M-`s` frontier batch) shows the kernel is integer
throughput / dependency-latency bound, not occupancy- or memory-bound:
the pre-CIOS profile (`<25, 2>`, sieve 100, block 256) had achieved
occupancy 30.3% vs a 33.3% theoretical cap set by the 126-register
limit, DRAM throughput 0.37% and L1/L2 ≈ 0.1%, with warp stalls of
6.32 cycles/issued instruction dominated by `Wait` (1.97) and math-pipe
throttle (1.42), scoreboards ≈ 0. The current profile
(`<15, 2>`, sieve 50, block 128, CIOS `gpu_mont_mul`) repeats the
picture at 94 registers: achieved occupancy 37.7% vs 41.7%
theoretical, IPC 2.53 (was 2.31), issue slots busy 62.3% (was 56.0%),
DRAM 5.21% and L1 0.15%, stalls 7.16 cycles/instruction with `Wait`
2.04, math-pipe throttle 1.72 and not-selected 1.66, scoreboards
≈ 0. Occupancy improved but the stall mix did not — there is no
remaining occupancy/memory lever; the remaining cost is the serial
`mont_mul` dependency chain and integer-pipe throughput. Interleaving
two independent exponentiation chains to hide the `Wait` stalls was
tested in isolation (`mont_dual.cu`) and showed no clean win under
contention (median 1.015×, identical-code control swinging
0.72–1.14×), so it was not adopted.

## Primality test

`is_prime` is a deterministic Miller–Rabin test for all `p < 2^64`,
using the first 12 prime bases (`2..37`), tiered to fewer bases for
small `p` where fewer are provably sufficient (including a 4-base
non-prime set `{2, 13, 23, 1662803}` for `p < 1122004669633`).
`expmod` performs
square-and-multiply modular exponentiation in `O(log_2 y)` time, where
`y` is the exponent.

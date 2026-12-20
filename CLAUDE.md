# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

C++ BigInteger library in namespace `BigMath`, built with CMake. Public headers live under `include/biginteger/` (plus `include/bigdecimal/`); non-inline implementations (dispatchers, parser, thread pool, ops) live under `src/`. Consumers link `bigmath::bigmath` and `#include "biginteger/BigInteger.h"` plus whatever ops/algorithms they need. The Visual Studio solution `bigtst.sln` / `bigtst.vcxproj` is a Windows leftover; CMake is the build everywhere.

## Build & run

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
cd build && ctest --output-on-failure       # unit tests + correctness + mfa_roundtrip
./build/mult_correctness && ./build/div_correctness   # canonical correctness harnesses
./build/bench_vs_gmp                        # needs libgmp (brew install gmp)
```

Requires a C++20 compiler with `unsigned __int128` (GCC ≥ 10 / Clang ≥ 11; uses `std::span` in division paths). One-off probes compile as `c++ -std=c++20 -O2 -Iinclude probe.cpp build/libbigmath.a` — header-only compilation no longer works; the dispatchers are out-of-line in `src/`.

`tests/algotest.cpp` uses deprecated `<strstream>` and may not compile on modern toolchains — prefer `mult_correctness`/`div_correctness` as the canonical correctness harnesses.

CI (`.github/workflows/qa.yaml`) runs `nanoclaw-task qa-agent` on PRs against `origin/main` and uploads `qa-report.md`.

## Architecture

**Number representation.** `BigInteger` (in `include/biginteger/BigInteger.h`) holds little-endian limbs plus a sign bool. Values of up to `BigInteger::InlineLimbs` = 4 limbs (`BIGMATH_INLINE_LIMBS`) are stored inside the object; longer ones in a `std::vector<DataT>` (invariant: inline exactly when ≤ 4 limbs after trimming, so copying a small value never allocates). Read limbs with `Limbs()` (a `std::span`, no copy) or pass `x.AsVector()` to vector-based algorithms (no copy for heap values; never bind `x.AsVector().get()` to a reference). `GetInteger()` returns a copy. The operators in `ops/` combine operands of ≤ 16 limbs (`BIGMATH_SMALL_OPS_MAX_LIMBS`) on the stack with the limb kernels (`ops/SmallOps.h`, 64-bit limbs only) before falling back to the dispatchers. `DataT = uint64_t` and limbs hold true 64-bit values by default (`BIGMATH_LIMB_64=1`, `BigInteger::Base()` returns the `Base2_64` sentinel `0`); carry/borrow chains use `__uint128_t`, except the multiplication basecase loops, which go through the flag-chain kernels in `include/biginteger/common/LimbKernels.h` (`AddN`/`SubN`/`Mul1`/`AddMul1`/`MulBasecase`/`SqrBasecase`); the carry chains are inline assembly from `common/LimbKernelsX86.h` (the multiply ones need BMI2: called directly when the target has it, otherwise after a CPU check at startup) and `common/LimbKernelsArm64.h` (which also holds the Toom-3 passes `DivExact3`/`AddLsh1N` and the squaring leaf's last pass); `-DBIGMATH_X86_ASM=0` / `-DBIGMATH_ARM64_ASM=0` turn it off. `-DBIGMATH_LIMB_64=0` restores the legacy base-2^32-in-64-bit layout. Type aliases (`DataT`, `SizeT`, `BaseT`, `Long`, etc.) come from `include/biginteger/common/Constants.h`.

**Layer split — `ops/` vs `algorithms/`:**
- `include/biginteger/ops/*.h` (+ `src/ops/*.cpp`) — top-level entry points operating on `BigInteger` (sign handling, IO, `Operations.h` umbrella).
- `include/biginteger/algorithms/*.h` — `vector<DataT>`-level routines. Dispatch headers (`algorithms/Multiplication.h`, `algorithms/Division.h`) declare the strategy pick; the out-of-line dispatchers live in `src/algorithms/*.cpp`. Concrete implementations live under `algorithms/multiplication/` and `algorithms/division/`.

**Multiplication dispatch** (`algorithms/Multiplication.h`):
- single-limb operand → `ClassicMultiplication::Multiply(vec, scalar, base)`
- `a.size()+b.size() <= 56`, or `min <= 24` (`BIGMATH_CLASSIC_MIN_LIMB_THRESHOLD`, the Karatsuba leaf cutoff `BIGMATH_KARATSUBA_THRESHOLD`) → classic schoolbook
- `sum >= 640` and `min >= 64` and `la·lb >= 96000` (`NTT_MULTIPLICATION_THRESHOLD` / `NTT_MIN_LIMB_THRESHOLD` / `NTT_AREA_THRESHOLD`; balanced from ~310 limbs per operand) → `NTTMultiplication` (3-prime CRT effectively always: `BIGMATH_NTT_CRT_THRESHOLD = 256`); transform length is `bit_ceil(coeffs)`, except just above a power of two `H` (coeffs ≤ 1.5·H, 2048 ≤ H ≤ 2^20) where the truncated `H + L` scheme (product mod `x^H+1` and mod `x^L−1`, recombined) replaces the `2H` transform. With a single thread (`-DBIGMATH_USE_THREADS=0` or a one-thread pool) the scheme also covers 2^21 ≤ H ≤ 2^25 for every coefficient count (`CrtTruncSerial`: MFA transforms, one prime at a time; `BIGMATH_NTT_TRUNC_SERIAL_MAX`); threaded builds keep the full `2H` transform there
- Above one transform (2^26 coefficients), fused builds use standard CRT residues while the shorter operand fits 185,794,560 coefficients and the product fits 7·2^26 coefficients. For a shorter operand above 2^25 coefficients, exceeding either limit selects wide CRT residues with up to 836,075,521 terms (about 8.05B digits) and 1,811,939,328 product coefficients. Larger pairs use overlap-add within the available limits. `BIGMATH_NTT_WIDE=0` selects the standard-prime limits.
- x86-64 builds with AVX2+FMA (64-bit limbs, `BIGMATH_AVX2_NTT`, default on) first try `NTTMultiplicationAvx2` (`src/algorithms/multiplication/NTTMultiplicationAvx2.cpp`): a three-prime (< 2^50) transform on doubles with FMA modular products and truncated pieces, taken when the shorter operand has ≥ 200 limbs, or ≥ 80 when it is at most half the longer, squares from 200, while the shorter operand is ≤ 3M limbs and the product ≤ 2^26 limbs (not for held-spectrum calls); threaded from 2400 terms. Thresholds are initial (`BIGMATH_AVX2_NTT_*` in `DispatchThresholds.h`); the file is built with `-ffp-contract=off`.
- otherwise → `KaratsubaMultiplication`, which slices operands that are ≥ 2:1 apart into balanced pieces (the area test, not the sum alone, decides NTT because sliced Karatsuba's cost follows `max · K(min)/min`: a short operand keeps it ahead — 48 × 6144 limbs still favors Karatsuba)
- Between `NTT_AREA_THRESHOLD` and `NTT_COLD_AREA_THRESHOLD = 262144` (≈ 512 × 512) the NTT is taken only while the thread pool is warm (`ParallelWarmOrPrewarm()`): with parked workers a small NTT costs its serial time (~52 µs vs 24 µs warm) and loses to Karatsuba. Cold calls run Karatsuba; a burst prewarms the pool and switches to the NTT. Squares: `NTT_SQUARE_THRESHOLD = 352` warm, `NTT_SQUARE_COLD_THRESHOLD = 608` cold.
- Re-swept 2026-11-20 over a (min, max) shape grid; the old `min <= 64 and max >= 10·min → classic` skew guard is retired (`BIGMATH_CLASSIC_SKEW_MIN_LIMB_THRESHOLD = 0`), NTT entry was `sum >= 1280` before.
- Inside the Karatsuba recursion (64-bit limbs), a near-balanced level whose shorter operand has ≥ 168 limbs (`BIGMATH_MUL_TOOM33_THRESHOLD`) splits three ways (Toom-3, points 0, ±1, 2, ∞, Bodrato interpolation on unsigned limbs; kernels in `algorithms/multiplication/ToomKernels.h`); squares from 160 limbs (`BIGMATH_SQR_TOOM3_THRESHOLD`). A Toom-4 split is implemented but off (`BIGMATH_MUL_TOOM44_THRESHOLD = 1000000`; no window below the NTT entry on M1). `KaratsubaMultiplication::MultiplyToomLevel` forces one level for tests; `tests/performance/toom_threshold_sweep.cpp` retunes.
- `ToomHigherMultiplication.h` implements direct-call limb Toom-5, Toom-6.5, and Toom-8.5, each with one forced outer split. The [benchmark on M1 Max](BENCHMARK.md#higher-degree-toom-on-64-bit-limbs) retained the existing automatic dispatch.

**Schönhage-Strassen.** The experimental Fermat outer FFT is available for 64-bit limbs above the wide CRT limits in fused builds. `BIGMATH_NTT_FERMAT_MIN_COEFFS` is disabled by default. The inner multiply uses the existing dispatcher and folds the full product. Local tests use a 32 GiB M1 Max. Actual crossover and peak RSS above the wide CRT limits await a larger machine. See [the Fermat benchmark](BENCHMARK.md#experimental-fermat-outer-fft).

**Platform profiles.** The thresholds quoted here are the generic defaults. `include/biginteger/build/platform/*.h` overrides them per OS, architecture and compiler, with separate values for `-DBIGMATH_USE_THREADS=0` and, on x86-64, for builds with BMI2. The NTT and Newton division start much later on x86-64. See `docs/PLATFORM_TUNING.md`.

**Division dispatch** (`algorithms/Division.h`; canonical thresholds in `include/biginteger/build/DispatchThresholds.h` with value-identical `#ifndef` fallbacks in `algorithms/Division.h`, snapshotted into `const SizeT` in `src/algorithms/Division.cpp`). 64-bit limbs, re-swept 2026-11-21 on a divisor-length × ratio grid; `nb` = divisor limbs, `δ = na − nb` (quotient has `δ+1` limbs):
- `nb < 96` (`DIV_BZ_MIN_B`) → `FastDivision` (Knuth Algorithm D; a raw-buffer loop on `LimbKernel::SubMul1` with the Möller–Granlund 3/2 quotient digit; stack workspace up to 192 limbs)
- `δ ≥ nb` (ratio ≥ 2): `NewtonDivision` when `nb ≥ 1536` (`DIV_NEWTON_MIN_B`), or `nb ≥ 768` at ratio ≥ 3 (`DIV_NEWTON_SKEW_MIN_B` / `_RATIO`); otherwise `BurnikelZieglerDivision`
- `δ < nb` (quotient shorter than the divisor): `QuotientSizedDivision` when `δ ≥ 3072` (`DIV_QSIZED_MIN_QUOTIENT`; it divides the operand tops — `t = δ+4` limbs of b — with Newton, then one `δ × nb` back-multiply); else `NewtonDivision` when `nb ≥ 3072` and ratio ≥ 7/4 (`DIV_NEWTON_NEAR2_MIN_B`); otherwise `BurnikelZieglerDivision`
- `BurnikelZieglerDivision` on 64-bit limbs is an in-place divide-and-conquer in the shape of GMP's `mpn_dcpi1_div_qr`: it works inside the shifted dividend buffer, splits the divisor into floor/ceil halves by pointer offset (odd lengths need no padding), corrects each half-quotient with one product against the divisor's other half, and bottoms out in `FastDivision::DivideNormalized64` at `BIGMATH_DC_DIV_THRESHOLD = 64`. A quotient shorter than the divisor recurses on the divisor's top limbs only, so thin quotients cost what quotient-sized division costs.
- `NewtonDivision`: reciprocal via a guarded precision schedule (`ApproxReciprocal`: exact base of ≤ 32 limbs, each earlier precision `ceil((p+2)/2)`, unpadded step `R·B^e + floor(R·E'/B^(2cur))`; contract `0 ≤ floor(B^(2n)/D) − R ≤ 3`, no refinement iteration), then blockwise chunks of ≤ 2n limbs with wrapped (cyclic) remainders. A leading block of ≤ 32 quotient limbs (`BIGMATH_NEWTON_SCHOOLBOOK_HEAD`; typically the one limb the normalization shift pushes out of a `k·n`-limb dividend) goes to `FastDivision` instead of a full-size chunk. `NewtonDivision::FallbackCount()` counts silent drops to schoolbook; tests assert it stays 0.
- Quotient-only calls (`Divide`, `computeRemainder = false`) with `δ + 4 < nb` skip the rule above: the quotient comes from a `(2δ+4)`-by-`(δ+4)` division of the operands' top limbs (through the dispatcher), exact unless the top remainder is below `B^(δ+2)`, in which case one `δ × nb` product decides between `q'` and `q' − 1`.
- single-limb divisor → `ClassicDivision`
- `ReciprocalDivision` wraps `NewtonDivision::Divider` for the public `CacheDivision()` API.
- `tests/support/DivisionReference.h` provides a textbook Algorithm D reference for correctness cross-checks.
- The legacy 32-in-64 layout (`-DBIGMATH_LIMB_64=0`) keeps the pre-2026-11 dispatch bands (`NEWTON_*`, `QSIZED_*`, `BZ_DIVISOR_THRESHOLD`), the vector-based zero-padding BZ (`BIGMATH_BZ_RECURSION_THRESHOLD = 128`) and Newton's exact-doubling reciprocal with its refinement iteration.

When adding a new algorithm, slot the implementation under `algorithms/<op>/<Name>.h`, then update the dispatch in `algorithms/<Op>.h` and add the canonical threshold `#define` to `include/biginteger/build/DispatchThresholds.h` (the `#ifndef` fallbacks in algorithm headers must stay value-identical to it).

**Tests cross-check by construction.** Correctness tests (`mult_correctness.cpp`, `div_correctness.cpp`) run every algorithm against classic/BurnikelZiegler and compare results limb-for-limb via `Compare(...)`; the division test also verifies the identity `q*b + r == a` and `r < b`. When changing an algorithm, run these — passing tests means the new code agrees with the reference path, not just that it ran.

**Calculator app** (`calculator/`): REPL frontend using `ExpressionEvaluator.h` over `BigInteger`. Independent of the test binaries.

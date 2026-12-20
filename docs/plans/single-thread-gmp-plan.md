# Closing BigMath's single-thread gaps with GMP

**Implementation plan · 20 December 2026 · baseline `d55038e`**

Start with **decimal parsing**, then **the product used to estimate each Newton quotient block**. Both have measurable opportunities with the existing arithmetic. Investigate the 2M-digit multiplication separately. Its ranking against GMP reverses when the preceding calls change. Keep the current transform threshold while investigating.

The goal is lower latency for public integer operations with `BIGMATH_USE_THREADS=0`, preserving the default threaded build, memory use and exact results. The first target is Apple silicon with 64-bit limbs. All experiments used existing build switches or separate probes. The library and its defaults are unchanged.

| Work item | First deliverable | Decision |
|---|---|---|
| Measurement | Paired runner with explicit case order and untimed conversion checks | Establish separate baselines for repeated calls and fresh processes |
| Parsing | Sweep the existing cutoff, then benchmark a new leaf loop separately | A 512-digit cutoff saved 5–18% in the pilot. Test nearby values before choosing one |
| Division | Compare the true transform lengths for two existing quotient estimates | The smaller products took 24–30% less time. Measure complete divisions next |
| Large products | Reproduce the order effect while varying only one source of retained state | Keep the global transform threshold unchanged |
| Medium and small arithmetic | Time recursive steps, bare limb kernels and public calls separately | Optimize the stage that accounts for the gap |
| Formatting | Repeat the split and leaf measurements after division changes | Tune only the remaining slow ranges |

## Where time is going

The [December 19 single-thread run](../benchmarks/2026-12-19-full-6570414-m1-max-single-thread.csv) measured `6570414`. Its library, tests and top-level CMake file match this checkout. The published ratios below use warm BigMath time divided by GMP time. Values above 1 mean BigMath took longer. Q requests the quotient, QR requests both outputs.

| Operation and decimal digits | Published ratio | What to investigate |
|---|---:|---|
| Parse 1k, 10k, 100k, 1M, 2M | 1.53, 1.42, 1.30, 1.32, 1.32 | The scalar loop in every leaf and repeated products by powers of ten |
| Divide 100k by 10k, Q / QR | 1.44 / 1.43 | Burnikel–Ziegler (BZ) with many blocks and a 520-limb divisor |
| Divide 200k by 50k, Q / QR | 1.51 / 1.39 | Blockwise Newton with a 2,596-limb divisor |
| Divide 500k by 100k, Q / QR | 1.49 / 1.39 | The same Newton work at 5,191 limbs |
| Balanced multiply 10k | 1.22 | Toom-3 and its recursive leaves at 520 limbs |
| Balanced multiply 1M, 2M, 5M, 10M | 0.95, 1.31, 0.76, 0.50 | Transform size and the history of earlier allocations and calls |
| Format 50k, 1M, 5M, 10M, 20M | 1.09, 0.81, 1.09, 1.07, 1.05 | Divider setup, warm splits and the smaller formatting leaves |

Protect all ten 10:1 products, all measured skewed divisions from 50M up and the 500k–2M formatting wins. Treat equal-digit division separately. Its quotient can be zero or very short, and some GMP samples took zero timer ticks. Older billion-digit and number-theory data need a fresh baseline before prioritizing those workloads. BigDecimal and GMP `mpf` differ in semantics, so their ratios cannot establish integer parity.

### What the assembly changed

[LimbKernels.h](../../include/biginteger/common/LimbKernels.h) accelerates `AddN`, `SubN`, `Mul1`, `AddMul1` and `SubMul1`. On AArch64 the entry points use assembly from four limbs. Apple Clang's fixed schoolbook widths 12–24 deliberately call the unrolled C++ loops. The scalar parser loop, Toom evaluation and interpolation, reciprocal setup, result construction and CRT transforms each have work outside those five kernels. In particular, a full three-prime transform of distinct operands needs six forward transforms, three inverses, pointwise multiplication and reconstruction on one core.

I compared two fresh native Release builds on the same M1 Max, changing only `BIGMATH_ARM64_ASM`. NEON, the platform profile and the single-thread setting stayed fixed. Each cell is the median of six within-round warm ratios from the [diagnostic CSV](../benchmarks/2026-12-20-single-thread-diagnostics-m1-max.csv). For the last column, a value of 1.15 means disabling assembly added 15% to the time.

| Case | Assembly on / GMP | Assembly off / on |
|---|---:|---:|
| Balanced multiply 10k | 1.250 | 1.147 |
| Balanced multiply 1M | 0.966 | 1.006 |
| Divide 100k by 10k, Q | 1.464 | 1.156 |
| Divide 200k by 50k, Q | 1.529 | 1.024 |
| Divide 500k by 100k, Q | 1.492 | 0.998 |
| Parse 1M | 1.357 | 1.008 |

Assembly substantially helps the 10k product and the 520-limb divisor. Its measured effect is small in the 1M parse and 500k by 100k division. These are sensitivities to a build switch. They cannot identify the share of cycles spent in each routine. For perspective, a 1.49 ratio requires about a **33% reduction** in BigMath time to reach parity. Optimizing a stage that takes 10% of the call cannot close that gap by itself.

## Implementation sequence

### 0. Make the comparisons reproducible

Add a focused driver under [tests/performance/benchsuite](../../tests/performance/benchsuite/README.md). Select manifest IDs without renumbering them, retain the original operand files, and keep Q and QR paired with the corresponding GMP operation. Support a single case, an ordered prefix, a shuffled sequence and repeated calls on different operands of the same size. Store the sequence, seed, effective build flags, toolchain, GMP version, limb counts, first time, each warm time and result check. Keep the existing published benchmark output compatible.

Add opt-in counters compiled out of timed builds. Record algorithm choice, recursive widths, transform lengths, allocation counts, bytes copied and retained vector capacities. For division record reciprocal setup, block widths, estimate method, correction products, retries and `NewtonDivision::FallbackCount()`. For conversion separate scanning, leaf accumulation, cached power construction, combines and formatting splits. Use sampled profiles and separate counter runs to choose the next change.

**Exit condition.** Reproduce the target rows and the 2M order effect on the unmodified baseline. Add untimed parse and format equality checks against GMP for canonical inputs. Preserve BigMath's own syntax contract for noncanonical strings. Batch tiny operations to at least 10 ms per sample and consume the output. Report nanoseconds and allocations per call.

### 1. Shorten the parser's linear work

**Status: items 1–3 done (2026-12-20).** Item 3 (low-zero combine) is in `CombineDecimalHalves` behind `BIGMATH_PARSE_LOW_ZERO_COMBINE` (default 1). Paired serial BigMath/previous: 0.75–0.86 at 300k–2M, 0.83–0.94 at 20k–100k, 1.00 at 1k. Threaded: 0.84–0.92 at 10k–2M. Acceptance met: 1k–100k geometric mean ≈ 0.91, 500k–2M ≈ 0.84. The leaf uses `LimbKernel::Mul1`, 19-digit chunks and eight-digit scanning. Ten paired rounds gave 0.69 of the baseline time as a geometric mean over 10 digits to 2M. BigMath / GMP is now 0.72 at 1k digits, 1.00 at 10k, 1.15 at 100k and 1.25 at 1M and 2M. From 61k up, the remaining gap is mostly outside the leaf.

- The kernel gave most of the gain, then the scanning. Moving from 18 to 19 digits was neutral overall, with 2 to 4% at 1k–2k digits once scanning was fast.
- The 512-digit cutoff is obsolete. It shortened a slow leaf. With the new leaf, 1,024 and 3,072 to 6,144 were slower on average than 2,048, and 1,536 was within about 1%.
- The fused multiply with a carry-in was not tried.
- Data: [single thread](../benchmarks/2026-12-20-parse-leaf-m1-max-single-thread.csv), [threaded](../benchmarks/2026-12-20-parse-leaf-m1-max.csv).

[ParseUnsignedLinear](../../src/common/Parser.cpp) reads 18 digits at a time. It calls [ClassicMultiplication::MultiplyTo](../../include/biginteger/algorithms/multiplication/ClassicMultiplication.h), which uses a scalar 128-bit product and `SetOrPush` for every limb, then calls scalar `AddTo` for the chunk. This path bypasses `LimbKernel::Mul1`. Addition can stop when its carry dies. The growing multiply runs for every chunk. The default linear leaf spans up to 2,048 digits.

Changing only `BIGMATH_PARSE_DC_THRESHOLD` to 512 gave the following results in a parse-only sequence. The remaining gap at 1M is substantial.

| Digits | 1k | 10k | 50k | 100k | 500k | 1M | 2M |
|---|---:|---:|---:|---:|---:|---:|---:|
| Median paired time, 512 / 2,048 | 0.819 | 0.864 | 0.882 | 0.902 | 0.948 | 0.943 | 0.954 |
| Median paired time, 512 / GMP | 1.284 | 1.255 | 1.199 | 1.123 | 1.244 | 1.275 | 1.290 |

1. Sweep 256, 384, 512, 768, 1,024, 1,536 and 2,048 with the current loop. Include lengths one digit either side of each cutoff and its doubles, plus odd lengths and different prefixes. If warranted, use the 64-bit serial branch of [macos-arm64-clang.h](../../include/biginteger/build/platform/macos-arm64-clang.h) with an override guard. Keep the generic setting until tested elsewhere.
2. In a separate change, add a private 64-bit accumulation helper in `Parser.cpp`. Compare in-place `Mul1` plus chunk addition against a fused multiply with the chunk as initial carry. Preserve the high carry and append at most one limb. Start with 18 digits. Then test 19 independently. For radix `R` and limb base `B = 2^64`, carry starts below `R`, and `(B−1)R + (R−1) = BR−1 < B²` for either radix. Use unsigned arithmetic throughout. Leave the 32-bit path and public parse semantics intact. Re-sweep the cutoff after changing the loop.
3. If the large-input profile points to `CombineDecimalHalves`, exploit the exact low zeros of `10^d`. With `k = floor(d/64)`, multiply the high part by the cached power starting at limb `k`, place it at offset `k`, then add the low part including its overlapping suffix and propagate carries. Keep the current in-place addition and decimal scratch policy. Charge any extra output copy. Compare transform lengths and allocations by depth. Consider preparing a power's spectrum only for repeated compatible products within one call, including setup and memory cost.

**Acceptance.** Target at least 8% lower geometric mean time over 1k–100k and 5% over 500k–2M on held-out lengths. Evaluate the two bands independently. Test chunk and limb boundaries, all nines, interior zero blocks, signs, leading zeros, suffixes, offsets, `char_processed` and canonical zero in [test_string_conversion.cpp](../../tests/unit/test_string_conversion.cpp). Check both the serial recursion and the threaded split and combine path. If the cutoff alone passes, land it separately before deciding whether the extra code pays for itself.

### 2. Use the actual product cost in Newton division

**Status, 2026-12-20: items 1–4 done.** The predictor is `NttCrt::ProductTransformLength`. Single-thread Q and QR took 0.83 to 0.86 of the baseline time at 200k/50k, 500k/100k and 1M/200k digits, with no retries or fallbacks. The threaded build gains too, so the rule is not limited to serial builds. See [the division notes](../DIVISION.md).

- Item 4 (lazy reciprocal transforms) is covered by held spectra: the reciprocal and divisor spectra are computed on first use and reused by later blocks, single-thread only at 400+ limbs. Measured earlier: divqr 200k/50k 0.87, 500k/100k 0.84, 1M/200k 0.84. Threaded builds keep the full-transform path.
- Blockwise division with a partial reciprocal (mu_div shape) was added and is enabled for macOS arm64 serial at 2000+ limbs, ratio 2–3 (0.67–0.93×).
- Done: the macOS arm64 serial floors are now 1,600 (ratio 3 and up, was 2,560) and 5,376 (was 10,240), with short leading blocks sent to BZ. Switched shapes took 0.68 to 1.05 of the previous time. The 2:1 floor for shorter quotients (`BIGMATH_DIV_NEWTON_NEAR2_MIN_B`) was not swept again. Other platforms need their own sweep.

[Division.cpp](../../src/algorithms/Division.cpp) selects BZ at 520 divisor limbs. At a ratio of at least 3, this serial profile enters Newton at 2,560 divisor limbs. The general Newton floor is 10,240. A direct QR probe on seeded limbs favored BZ over Newton at 520 and 10:1 (0.650 vs 1.046 ms), then Newton at 2,596 and 4:1 (2.360 vs 2.750 ms) and 5,191 and 5:1 (6.339 vs 9.586 ms). A wholesale change of the crossover would lose on some of these shapes.

[NewtonDivision::DivideChunk](../../include/biginteger/algorithms/division/NewtonDivision.h) can estimate the quotient using just the top `n+1` limbs of the dividend chunk. The current gate requires a smaller rounded power of two. [MultiplyWithinTransform](../../include/biginteger/algorithms/multiplication/NTTMultiplicationCrt.h) can also run a shorter transform of length `H + L` **inside** the same rounded size. The reciprocal builder already accounts for this distinction in one of its decisions.

For example, take a full `2n`-limb chunk at `n = 2,596` with a reciprocal of `n+1` limbs. The full and top products need 15,577 and 10,387 coefficients. Both round to 16,384. The top product qualifies for 8,192 + 4,096. The full one needs all 16,384. The current cost test misses this difference.

| Divisor limbs | Full product µs | Top product µs | Median paired top / full |
|---:|---:|---:|---:|
| 2,596 | 412.6 | 301.5 | 0.731 |
| 5,191 | 871.0 | 651.9 | 0.756 |
| 10,381 | 2,012.5 | 1,411.9 | 0.696 |

These are **isolated multiplications** on synthetic operands. The measurements exclude reciprocal construction, quotient extraction, remainder correction and retries. End-to-end savings remain unmeasured.

1. Add a pure internal helper beside the CRT length selectors to predict the transform actually chosen for each eligible product. Use wide arithmetic, `(la + lb) * CoeffsPerLimb(base) − 1`, existing truncation gates, the matrix transform (MFA) cutover and ceiling checks. Verify predictions against observed paths. Initially restrict the new decision to serial 64-bit CRT products in the measured size range. Preserve existing behavior for unsupported shapes.
2. In `DivideChunk`, test the existing top estimate when equal rounded lengths hide a cheaper truncated product. Compare old, forced and predicted choices, including the extra fold and reconstruction cost. Preserve the drop calculation, correction limits of 12 and 8, full-product retry and schoolbook fallback. Do not alter reciprocal precision in this change.
3. Measure Q and QR separately. Both currently compute corrected remainders inside the block loop. Every nonfinal block needs one. Only consider skipping the last back-product for Q after deriving an exact quotient certificate with a fallback for ambiguous intervals. Never discard the correction just because the caller does not request a remainder.
4. If repeated forward transforms still dominate, benchmark lazy preparation of the reciprocal within one divide. Charge setup and scratch, and compare against the actual truncated or cyclic route. The [earlier threaded experiment](../DIVISION.md#prepared-transform-reuse-in-newtondivisiondividechunk-2026-06-11) saved CPU time but failed to reduce wall time. The current prepared API uses full transforms. Keep the existing path if reuse cannot repay that cost. For near-2:1 inputs only, [the half-reciprocal probe](../../tests/performance/division_half_reciprocal_probe.cpp) is a later experiment informed by [GMP's block-wise division design](https://gmplib.org/manual/Block_002dWise-Barrett-Division).

**Acceptance.** Seek at least 8% lower end-to-end geometric mean time in each of Q and QR over the 200k/50k, 500k/100k and 1M/200k neighborhoods. Sweep 3:1, 4:1, 5:1 and 10:1 plus `2n±1`, powers of two and both sides of truncation boundaries. Check exact multiples and their neighbors, small and maximal remainders, normalization shifts 0, 1 and 63, and both signs. Require zero unexpected fallbacks, bounded corrections and no discrepancy with GMP or the independent division reference.

### 3. Isolate the 2M-digit multiplication slowdown

**Status, 2026-12-20: done.** Plane placement fix (`ResizePlane`) removes the ordered effect: after a 2M parse, the 2M product runs at 1.02× its alone time (paired, 8 rounds; limit 1.03). Prefix scan with `--order-prefix`: no earlier case of 20k–2M digits moved the 2M product by more than 4%. Opt-in counters (`BIGMATH_NTT_DIAGNOSTICS=1`, printed per case by `single_thread_bench`) report plane allocations, reserved bytes, and transforms by kind and length.

The [published isolated result](../benchmarks/2026-12-19-full-6570414-m1-max-memory.csv) was 19.76 ms against GMP's 21.18 ms. The [five full rounds](../benchmarks/2026-12-19-full-6570414-m1-max-rounds.csv) all lost at the same size. The memory harness loads raw magnitudes. To control for that difference, I used the ordinary decimal-input runners for both sequences below, with the same executable, files and hash. Each process performed one first and one warm 2M product.

| New experiment, six rounds | BigMath warm median | GMP warm median | Median paired BigMath / GMP |
|---|---:|---:|---:|
| Run case 7 alone | 20.71 ms | 21.63 ms | 0.959 |
| Run cases 0–7 in manifest order | 27.71 ms | 21.42 ms | 1.293 |

The 2M case was slower after the prefix in all six pairs. Each operand has 103,811 limbs. The 415,243 coefficients exceed the 393,216 limit for the shorter transform. Both sequences select the full 524,288-point CRT transform, below the balanced MFA threshold of 1,048,576. Padding alone cannot explain the difference. Retained buffers, address alignment, table placement, cache pressure and CPU state are hypotheses.

In a separate paired comparison, setting `BIGMATH_NTT_MFA_THRESHOLD=524288` cut warm time by 11.1% after the prefix but increased it by 12.0% in isolation. **Reject that global threshold change.** It also affects skewed and cyclic products which use the same macro.

1. Minimize the prefix that triggers the slowdown. Run earlier parses alone, earlier products with raw input, reversed sizes and same-size repeats. Record every warm call to see whether the effect persists. Compare wall time, CPU time, page faults and peak RSS.
2. In a diagnostic build, record the sizes, capacities and alignments of `GetProductWorkspace()` planes and the tables in `CachedTransformTable`. Time packing, forward transforms, pointwise work, inverses and `FinalizeProductInto` separately. Test pre-sizing the planes, changing alignment and rebuilding one class of storage at a time between complete calls. Keep diagnostic resets outside production. Never evict a table while a plan holds references to it.
3. If placement explains the loss, try a bounded change to plane layout or growth. If transform passes dominate, compare processing one prime at a time with the existing batch, including packing and retained scratch. If the signal follows CPU state, report that variation and leave dispatch alone. Test 1.5M–2.6M digits, both sides of the truncation boundary, squares, 10:1 inputs, and 1M, 5M, 10M and 200M controls.

**Acceptance.** Recover at least half the baseline difference between the ordered and isolated medians by improving the ordered case. Require the isolated case to remain within 3% of its own baseline. Do not condition dispatch on benchmark IDs, prior input sizes or the host's name.

### 4. Separate recursive arithmetic from result allocation

**Medium products and BZ.** At 520 × 520 limbs, [ChooseProductPath](../../src/algorithms/Multiplication.cpp) holds the serial balanced product below the 768-limb transform floor. [KaratsubaMultiplication](../../include/biginteger/algorithms/multiplication/KaratsubaMultiplication.h) selects Toom-3 from 168 limbs for compatible shapes. Sweep the 24-limb leaf, 168-limb Toom and 768-limb transform boundaries jointly, including 511–521 and offset holdouts. Compare direct recursive, transform and public paths. Count evaluation, interpolation, temporary writes and fixed-width versus assembly rows. Only test new assembly where the profile shows a dominant row width and a direct gap against the matching GMP limb primitive.

At a 520-limb divisor, [BZ's 64-bit loop](../../include/biginteger/algorithms/division/BurnikelZieglerDivision.h) reuses its normalized arrays across blocks. Measure `DivBlock`, the 48-limb basecase and correction multiplies at 4:1 and 10:1. The full-block half products at this size fit below the 640-limb sum gate in `MulInto` and already write to scratch. For larger corrections, check how often it allocates a vector and copies it to `tp` even when the dispatcher ultimately chooses recursion. Share the actual recursive eligibility decision and direct write path if this cost matters. Protect scratch sizes, disjoint output, zero padding, skewed shapes and the existing square path. Require a 5% public gain on adjacent held-out sizes before changing a crossover. The [higher Toom holdout](../../BENCHMARK.md#higher-degree-toom-on-64-bit-limbs) already argues against enabling those splits broadly.

**Small values and equal-digit QR.** One fresh [small-operator run](../../tests/performance/small_ops_vs_gmp.cpp) measured 16-limb addition at 28.74 vs 6.73 ns, but 16-limb multiplication at 122.41 vs 134.02 ns. The 1 × 17-limb product took 29.85 vs 7.86 ns. [SmallOps](../../include/biginteger/ops/SmallOps.h) covers inputs through 16 limbs. Only results through four limbs stay inline. The arithmetic harness reuses GMP output while BigMath returns a value. Parse creates and destroys both libraries' results each time, so that asymmetry cannot explain the parse gap.

- Compare public value returns, fresh GMP outputs, reused GMP outputs and preallocated limb kernels. Record allocations, bytes initialized and bytes copied at 1–6 and 12–18 limbs, with and without result growth. Retain the original public benchmark. [GMP's efficiency notes](https://gmplib.org/manual/Efficiency) explain its storage reuse.
- If construction dominates, prototype writing directly into final result storage for guaranteed heap-sized results. Keep the four-limb representation and value semantics. If kernels dominate, test scalar or fixed-width specializations. Operand views already avoid input copies. Reusing an output across calls would be a separate API decision.
- For equal-digit division, split `a < b`, `a == b`, one-digit quotients and exact multiples. Count the remainder copy and normalization separately. Protect the existing short-quotient guard. Require stable absolute savings and at least 10% on the target tiny operation without hurting inline values or copy speed.

### 5. Re-measure formatting after the shared changes

[ToString](../../src/common/Parser.cpp) already caches a rounded divider chain, uses scaled leaves and switches to cached Newton dividers at 13,000 split digits on one thread. Re-test 50k–200k and 5M–20M against the faster 500k–2M band. Measure first call, repeated identical length and nearby lengths that cross a cache key. Profile chain construction, `SplitAtLevel`, scaled leaves, padding and output writes separately. Tune the serial split threshold or leaf interval only if at least 5% remains recoverable on held-out lengths. Preserve the threaded 6,500-digit setting. Compare complete strings to GMP, including powers of ten and neighbors, negative values and zero-filled interior groups.

## Decision rules and verification

The percentages above are proposed engineering targets. A successful optimization can still leave a gap to GMP. Report both the candidate / baseline and BigMath / GMP ratios.

- Change one mechanism per comparison. Use at least ten alternating paired rounds, at least three seeds and a disjoint holdout of nearby sizes. Keep identical inputs and flags within pairs. For each case report the median paired ratio, dispersion and a paired 95% interval resampled by round. For a band, weight each shape equally in the geometric mean and preserve pairs when resampling. Require improvement on holdout with the interval below 1. If the baseline cannot reproduce the gap, pause that change.
- Recheck any slowdown over 3% on a protected warm case, or over 5% in first-call time or peak RSS, in a second session. Reject a repeatable regression or narrow the path. Check retained memory after alternating large and small calls. Keep all single-thread changes independently reversible. Apply measured cutoffs only to tested profiles through [the existing tuning process](../PLATFORM_TUNING.md).
- Run all five CTest targets for native serial, default threaded, assembly off, NEON off on Arm and legacy 32-bit limbs. Run sanitizer correctness builds separately because sanitizers can disable assembly. Before expanding scope, verify x86-64 baseline and BMI2-enabled builds separately. The release x86-64 baseline has assembly add/subtract, while its multiply rows require BMI2. Do not infer x86 results from this M1 Max.
- Compare products limb-for-limb with an independent reference, including aliases, all-ones carries, zeros and skew. For magnitudes require `q*b+r == a` and `0 <= r < b`. For signed operators require truncation toward zero, `abs(r) < abs(b)` and the dividend's sign on nonzero remainders. Check Q equals the QR quotient. Add targeted tests to the existing dispatch, Newton, CRT, limb, small-buffer and conversion suites. Run the relevant performance harness with each arithmetic change.
- For the final combined candidate, repeat the [full protocol](../../BENCHMARK.md#methodology) for serial and default builds. Run `bash tests/performance/benchsuite/run_benchmark.sh full --force-gmp` with distinct `BENCH_DIR` and `HISTORY_MD` paths, setting `CXXFLAGS=-DBIGMATH_USE_THREADS=0` for the serial run. Confirm 111 rows per run, all 24 multiplication and 40 division hashes, and independent conversion checks. Run `full --memory` from a default build. Publish new benchmark tables and regenerate the matching figures only after validation.

### Commands for the first comparison

Run from the repository root with GMP installed. These commands build two independent trees and run the existing checks. Use a fresh directory for each comparison. The full profile materializes several gigabytes of data. Reuse an existing verified full dataset when available.

```sh
mkdir -p "$PWD/.benchcache"
root=$(mktemp -d "$PWD/.benchcache/st-$(git rev-parse --short HEAD)-XXXXXX")
for cutoff in 2048 512; do
  build="$root/parse-$cutoff"
  flags="-DBIGMATH_USE_THREADS=0 -DBIGMATH_PARSE_DC_THRESHOLD=$cutoff"
  cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="$flags"
  cmake --build "$build" -j8 --target unit_tests mult_correctness div_correctness \
    pool_temperature mfa_roundtrip bench_gen_dataset bench_run_bigmath bench_run_gmp \
    small_ops_vs_gmp division_floor_probe dispatch_tuner
  "$build/bench_run_bigmath" --thread-mode
  (cd "$build" && ctest --output-on-failure)
done

base="$root/parse-2048"
"$base/small_ops_vs_gmp" baseline
"$base/small_ops_vs_gmp" baseline --limb-handoff
"$base/division_floor_probe" 520:4 520:10 2048:4 2049:4 2559:4 2560:4 \
  2596:4 3072:4 4096:5 4097:5 5191:5
"$base/dispatch_tuner" --holdout
```

For a focused run, set `data` to the full dataset directory containing `manifest.csv`. If needed, create an empty directory and run `"$base/bench_gen_dataset" "$data" full` there. The following makes a separate parse-only manifest with the original IDs. It uses the existing split runners and leaves the source dataset and tracked history untouched. Add the other cutoff values and holdout fixtures in step 1.

```sh
subset="$root/parse-data"
mkdir -p "$subset"
awk -F, 'NR == 1 || ($1 >= 44 && $1 <= 50)' "$data/manifest.csv" > "$subset/manifest.csv"
for id in 44 45 46 47 48 49 50; do
  cp "$data/e${id}_0.txt" "$subset/"
done
for round in 1 2 3 4 5 6 7 8 9 10; do
  gmp="$root/gmp-$round.csv"
  "$base/bench_run_gmp" "$subset" "$gmp" "$(uname -m)"
  for position in 1 2; do
    cutoff=2048
    if [ $(((round + position) % 2)) -eq 1 ]; then cutoff=512; fi
    "$root/parse-$cutoff/bench_run_bigmath" "$subset" "$gmp" \
      "$root/parse-$cutoff-$round.csv" "$round" "$(uname -m)" parse "$root/history.md"
  done
done
```

## How to read the exploratory data

[Local observations](../benchmarks/2026-12-20-single-thread-diagnostics-m1-max.csv) use Apple Clang 21, native Release, 64-bit limbs, NEON, GMP 6.3.0 and `BIGMATH_USE_THREADS=0`. All five CTest targets passed on both the assembly-enabled baseline and the 512-digit parse build. The baseline also completed `dispatch_tuner --holdout`. These focused probes leave the full benchmark, other platforms and the release validation matrix for implementation.

- `assembly` uses full manifest IDs 0, 2, 6, 7, 32–36, 44, 45, 47, 49, 57 and 61 in that order. `parse_cutoff` uses 44–50. `history` reports case 7 alone and at the end of 0–7. `mfa_prefix` and `mfa_alone` vary the MFA threshold for those two sequences. Each study used six rounds with alternating BigMath order. Fresh GMP timings were shared within each pair with identical sequences. `history` ran GMP separately for each sequence. `position` records order within the comparison. `min` means the fastest warm sample. Many large cases have just one per round.
- `estimate` used `Multiply` on limb vectors. A single `std::mt19937_64` seeded with 20261220 filled a `2n`-limb vector then an `n+1`-limb vector for each ascending size. Set the latter's high limb to 1. Compare the full first vector with its top `n+1` limbs against the same second vector. Alternate order for ten rounds of `max(5, floor(50000/n))` calls. Each row is one batch mean. These inputs model operand dimensions only.
- `div_floor` records the direct probe's best of seven QR calls per method in fixed order. `small` and `handoff` use the small-operator harness's minimum of seven batch means. The `small` size refers to the divisor for division and modulus, with a dividend twice as long. These single invocations are screening evidence.
- `hash` denotes 288 arithmetic observations matching the GMP runner and [published reference hashes](../benchmarks/2026-12-19-full-6570414-m1-max-gmp-single-thread.csv), including repeated cases. `separate` denotes conversion fixtures checked outside the timer by importing parsed limbs into GMP and comparing with `mpz_set_str`, then checking the full formatted string against the original canonical decimal input. All nine fixtures passed in all four builds. `mpz` denotes a direct GMP value comparison, `identity` a recomposition and remainder check, and `sink` a consumed timing result without a correctness comparison.

## Experiments not adopted (2026-12-20)

Each row was measured on the macOS arm64 serial build (M1 Max, 64-bit limbs), paired against the current build, with the ratio taken as candidate ÷ current. Nothing below changed the defaults.

| Experiment | Setting tried | Result | Decision |
|---|---|---|---|
| Inline limbs | 8 instead of 4 | add 5 limbs 0.40×, mul 3 limbs 0.48×; add 1–2 limbs +7%; `sizeof(BigInteger)` 64 → 96 B. Per value in a `vector`: 1-limb +49% RSS, 5–8 limbs −15 to −25%, 9–16 limbs +16–22% | Keep 4 (memory-favouring; decided 2026-12-20) |
| Toom-3 start | 100 and 200 limbs (current 140) | 100 neutral; 200 +9–11% at 520–580 limbs | Keep 140 |
| Serial NTT floor | 700 and 800 limbs (current 928) | 800 and 880 limbs +26% and +11% | Keep 928 |
| Karatsuba leaf | 12 and 16 limbs (current 24) | 16: +3 to +15% at 580–720 limbs; 12: +11 to +27% | Keep 24 |
| Unrolled rows | assembly rows for 18–24 limbs | kernel probe 0.94–1.00× GMP vs 1.16–1.21× unrolled, but full 520–800 limb products +2–4% | Reverted |
| Two-row addmul in C++ | `addmul_2` basecase | 1.4–2× slower than the current kernel | Not pursued (needs assembly) |
| Formatting split | serial Newton split at 8k, 20k and 30k digits (current 13k) | within ±3% across 30k–300k digits | Keep 13k |

The remaining gap at 520–960 limbs sits in the schoolbook leaves and the Toom/Karatsuba combine code, not in these thresholds.

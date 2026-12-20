# BigMath

BigMath is an arbitrary-precision integer and decimal library in C++20. It multiplies with number-theoretic transforms, divides with Newton reciprocals, and converts to and from decimal by divide and conquer. Large operations use up to eight threads by default. Optional NEON and assembly kernels speed up AArch64 and x86-64, with portable fallbacks elsewhere.

On an Apple M1 Max, the default build is 2 to 14 times as fast as single-threaded GMP on the multiplications, skewed divisions and decimal conversions we measured from 500,000 digits up. On one thread, BigMath and GMP trade places depending on size and operation. GMP remains faster on most very small operands and usually needs less memory.

[Quick start](#quick-start) · [Performance](#performance) · [Features](#features) · [How it works](#how-it-works) · [Documentation](#documentation)

## Quick start

You need CMake 3.16 or newer and a C++20 GCC, Clang or Apple Clang with `__uint128_t`. On Windows, use MSYS2 UCRT64 Clang.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

```cpp
#include <iostream>

#include "biginteger/BigInteger.h"
#include "biginteger/common/Builder.h"
#include "biginteger/common/Parser.h"
#include "biginteger/ops/Operations.h"

using namespace BigMath;

int main() {
  BigInteger a = BigIntegerBuilder::From("123456789012345678901234567890");
  BigInteger b = BigIntegerBuilder::From("987654321098765432109876543210");
  std::cout << ToString(a * b) << '\n';
}
```

After installing, link it from CMake:

```cmake
find_package(bigmath REQUIRED)
target_link_libraries(my_app PRIVATE bigmath::bigmath)
```

[BUILDING.md](BUILDING.md) covers installation, shared libraries and build flags. Prebuilt static libraries for Linux, macOS and Windows are described in the [release guide](docs/RELEASING.md).

## Performance

Unless noted otherwise, results come from the December 20, 2026 run of revision `653ffe9` on an Apple M1 Max, against GMP 6.3.0. Times are for warm calls, taking the median of five rounds. **Ratios are BigMath time divided by GMP time, so below 1× means BigMath is faster.** GMP always runs on one thread. [Methodology](BENCHMARK.md#methodology)

### Large operands gain the most from threads

With up to eight threads, BigMath overtakes GMP at 10,000 digits for balanced multiplication and by 100,000 digits for parsing. From 500,000 digits up, it takes 0.07× to 0.26× GMP's time for balanced products, 0.09× to 0.44× for skewed division, and 0.16× to 0.25× for decimal conversion. A 200-million-digit product takes 0.67 s, compared with 2.88 s for GMP.

![Default-build BigMath time divided by single-thread GMP time for multiplication, division, decimal parsing and formatting](docs/images/bigmath_vs_gmp.png)

### One thread is close to GMP

With one thread each, the algorithms compete directly. Balanced products from 50,000 to 200 million digits take 0.56× to 1.03× GMP's time. The best case is 10 million digits, and the worst is 50,000 digits. Skewed division trails GMP by up to 1.41× at 100,000 ÷ 10,000 digits, is level at 500,000 ÷ 100,000, and leads from 1 million digits up, at 0.60× to 0.96×. Parsing takes 0.74× to 1.08× GMP's time from 1,000 to 20 million digits, and 0.75× at 50 million. Formatting takes between 0.60× and 0.99×.

![Single-thread BigMath time divided by single-thread GMP time for multiplication, division, decimal parsing and formatting](docs/images/bigmath_vs_gmp_single_thread.png)

### Products scale to five billion digits

The threaded lead continues well beyond the main benchmark. In November 2026 sweeps, a product of two 1-billion-digit numbers took 3.7 s with threads, compared with 18.3 s for GMP. At 5 billion digits it took 25.8 s, compared with 101.0 s. On one thread, BigMath was slower at both sizes, at 21.0 s and 134.0 s. Peak memory was within 5% of GMP's at both sizes. [All sizes](BENCHMARK.md#balanced-products-through-five-billion-digits)

![Warm multiplication time and peak memory through five billion digits per operand](docs/images/bigmath_vs_gmp_large_products.png)

### The cost is memory at medium sizes

Transform tables and per-thread buffers raise peak memory, most noticeably between about 1 and 20 million digits. The threaded build peaks at 8.5× GMP's memory for a 5M × 500k-digit product (88 MiB against 10 MiB) and 7.2× for formatting 10 million digits (329 MiB against 46 MiB). For balanced products the gap narrows with size, to 1.8× at 200 million digits and about equal at 1 billion. One thread usually needs less, at 1.2× for the 200-million-digit product. [Memory results](BENCHMARK.md#peak-memory-and-large-product-time)

![Multithreaded BigMath peak memory relative to GMP, including balanced products through five billion digits per operand](docs/images/bigmath_vs_gmp_memory.png)

### Small values avoid allocation

Values of up to four 64-bit limbs (256 bits) are stored inside the `BigInteger` object. Copying one takes 0.12× GMP's time, and a one-limb product takes 2.1×, down from 5.7× before inline storage. Larger results need an allocation, so a 16-limb addition still takes about 4.9×. These November 2026 timings compare operators that return a new value with GMP calls that reuse their output. [Small-operand data](BENCHMARK.md#small-operands)

![BigMath time divided by GMP time on 1 to 16 limb operands, before and after inline storage](docs/images/bigmath_vs_gmp_small.png)

### Release builds are tuned for each platform

The best point to switch algorithms depends on the processor and compiler, so each release target has its own thresholds. Compared with the generic thresholds, over consecutive calls on the four x86-64 targets, tuning speeds up balanced multiplication by 1.12× to 1.42×, squaring by 1.26× to 1.74×, and balanced division by 1.24× to 1.64×. Builds for `x86-64-v3` gain more, up to 2.13× for squaring. The Apple silicon points below come from a virtual machine with noisy timings. [Per-platform results](BENCHMARK.md#platform-tuning-for-release-builds)

In this figure, **higher is better**. Burst means consecutive calls, and parked means the worker threads had gone idle.

![Five release platforms compared on balanced multiplication and squaring in burst and parked states. Values above 1× favor the tuned profile.](docs/images/bigmath_platform_tuning.png)

### Performance numbers

Times are in milliseconds. The GMP column is from the single-thread run. The eight-thread ratio uses the GMP timings paired with that run, so it can differ slightly from the ratio of the columns shown.

| Operation | Decimal digits | GMP | BigMath, 1 thread | BigMath, up to 8 | Ratio, 1 thread | Ratio, up to 8 |
|---|---:|---:|---:|---:|---:|---:|
| Multiply | 1,000 × 1,000 | 0.000917 | 0.000958 | 0.000917 | 1.04× | 1.00× |
| Multiply | 10,000 × 10,000 | 0.029 | 0.03238 | 0.02225 | 1.12× | 0.76× |
| Multiply | 100,000 × 100,000 | 0.5905 | 0.6064 | 0.2233 | 1.03× | 0.37× |
| Multiply | 1,000,000 × 1,000,000 | 8.894 | 8.571 | 1.865 | 0.96× | 0.21× |
| Multiply | 2,000,000 × 2,000,000 | 20.61 | 19.51 | 5.29 | 0.95× | 0.25× |
| Multiply | 10,000,000 × 10,000,000 | 213.8 | 120.1 | 14.59 | 0.56× | 0.07× |
| Multiply | 50,000,000 × 50,000,000 | 665.8 | 600.3 | 149.8 | 0.90× | 0.22× |
| Multiply | 200,000,000 × 200,000,000 | 2,879 | 2,810 | 671.6 | 0.98× | 0.23× |
| Multiply | 5,000,000 × 500,000 | 31.03 | 23.75 | 6.243 | 0.77× | 0.20× |
| Multiply | 200,000,000 × 20,000,000 | 1,980 | 1,572 | 339.2 | 0.79× | 0.17× |
| Divide, quotient | 200,000 ÷ 50,000 | 1.515 | 1.601 | 0.7903 | 1.06× | 0.52× |
| Divide, quotient | 10,000,000 ÷ 2,000,000 | 141.5 | 119.6 | 36.6 | 0.84× | 0.26× |
| Divide, quotient | 200,000,000 ÷ 40,000,000 | 4,323 | 3,321 | 547.9 | 0.77× | 0.13× |
| Divide, quotient and remainder | 200,000 ÷ 50,000 | 1.683 | 1.737 | 0.8761 | 1.03× | 0.53× |
| Divide, quotient and remainder | 10,000,000 ÷ 2,000,000 | 150.5 | 123.5 | 38.41 | 0.82× | 0.26× |
| Divide, quotient and remainder | 200,000,000 ÷ 40,000,000 | 4,642 | 3,540 | 584.4 | 0.76× | 0.13× |
| Parse | 1,000 | 0.001583 | 0.001166 | 0.001166 | 0.74× | 0.76× |
| Parse | 100,000 | 1.058 | 1.067 | 0.3805 | 1.01× | 0.36× |
| Parse | 1,000,000 | 20.38 | 20.2 | 4.376 | 0.99× | 0.22× |
| Parse | 50,000,000 | 2,648 | 1,993 | 411.1 | 0.75× | 0.16× |
| Format | 1,000 | 0.003417 | 0.002041 | 0.002 | 0.60× | 0.59× |
| Format | 100,000 | 2.307 | 2.172 | 0.8673 | 0.94× | 0.38× |
| Format | 1,000,000 | 49.79 | 39.44 | 9.935 | 0.79× | 0.20× |
| Format | 20,000,000 | 2,118 | 1,626 | 335.2 | 0.77× | 0.16× |

Full data: [single-thread CSV](docs/benchmarks/2026-12-20-full-653ffe9-m1-max-single-thread.csv) · [default-build CSV](docs/benchmarks/2026-12-20-full-653ffe9-m1-max.csv) · [memory CSV](docs/benchmarks/2026-12-20-full-653ffe9-m1-max-memory.csv) · [all benchmarks](BENCHMARK.md)

## Features

Include `biginteger/ops/Operations.h` for everything below except `BigDecimal`.

| Area | What you get |
|---|---|
| Arithmetic | `+ - * / %`, shifts and comparisons on signed integers, and `DivideExact(a, b)` when `b` is known to divide `a` |
| Decimal text | `BigIntegerBuilder::From` and `ToString` |
| Modular arithmetic | [`PowMod`](BENCHMARK.md#modular-exponentiation), [`ChineseRemainderPlan`](BENCHMARK.md#product-tree-chinese-remaindering), [`ReconstructRational`](BENCHMARK.md#bounded-rational-reconstruction) |
| Divisors | [`Gcd`, `ExtendedGcd`](BENCHMARK.md#greatest-common-divisors) |
| Primes | [`IsProbablePrime`](BENCHMARK.md#primality-testing), which is exact below 2⁶⁴, and [`NextProbablePrime`](BENCHMARK.md#next-probable-prime) |
| Roots | [`SqrtRem`](BENCHMARK.md#integer-square-root-and-remainder) and [`RootRem`](BENCHMARK.md#integer-nth-root-and-remainder), each with the exact remainder |
| Combinatorics | [`Factorial`](BENCHMARK.md#prime-swing-factorial), [`Binomial`](BENCHMARK.md#binomial-coefficients) |
| Decimals | [`BigDecimal`](docs/BIGDECIMAL.md), a fixed-point type in the style of Java's, with eight rounding modes |

Separate threads can safely work on separate objects, and can read a shared one. [Thread safety](docs/THREAD_SAFETY.md)

### Calculator

The build also produces a command-line calculator with variables, hex and binary output, timing, and file load and save. Type `:help` for the full list.

```
$ ./build/calculator
x = 2^256 - 1
x * x
:base 16
x
:quit
```

## How it works

Numbers are stored as little-endian arrays of 64-bit limbs, about 19 decimal digits each. Each operation picks an algorithm from the operands' size and shape. These are the generic switch points; [platform profiles](docs/PLATFORM_TUNING.md) override some of them.

| Operation | Small | Medium | Large |
|---|---|---|---|
| Multiply | Schoolbook | Karatsuba, with Toom-3 splits from 168 limbs | Three-prime NTT, from 320 limbs per balanced operand (512 when the thread pool is idle) |
| Divide | Knuth's Algorithm D, for divisors below 96 limbs | Burnikel–Ziegler | Newton reciprocal, for divisors from 1,536 limbs (768 when the dividend is at least three times as long) |
| Parse and format | Linear, in chunks | Divide and conquer | Divide and conquer across threads, from about 100,000 digits |

Very large transforms are split into cache-sized rows, which the thread pool shares. Division handles quotients shorter than the divisor separately, using mostly the operands' leading limbs.

To turn off a default, compile with `-DBIGMATH_USE_THREADS=0`, `-DBIGMATH_NEON=0`, `-DBIGMATH_X86_ASM=0`, `-DBIGMATH_ARM64_ASM=0` or `-DBIGMATH_LIMB_64=0`.

## Testing

```sh
cd build && ctest --output-on-failure
```

The correctness tests compare the algorithms with one another and check that `q * b + r == a` for division. `div_correctness` takes a few minutes. If GMP is installed, `./build/bench_vs_gmp` runs a quick comparison on your machine. The [benchmark suite guide](tests/performance/benchsuite/README.md) explains how to reproduce the published results.

## Documentation

- [Algorithms guide (PDF)](docs/algorithms-guide/algorithms-guide.pdf): every algorithm in plain language, with worked examples and figures
- [Number representation](docs/BASE.md)
- [Multiplication](docs/MULTIPLICATION.md)
- [Division](docs/DIVISION.md)
- [Decimal conversion](docs/STRING_CONVERSION.md)
- [BigDecimal](docs/BIGDECIMAL.md)
- [Thread safety and the thread pool](docs/THREAD_SAFETY.md)
- [Platform tuning](docs/PLATFORM_TUNING.md)
- [Benchmarks](BENCHMARK.md) and [changelog](CHANGELOG.md)

## License

See [LICENSE](LICENSE).

## Author

S. M. Mahbub Murshed (murshed@gmail.com)

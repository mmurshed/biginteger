/**
 * BigMath: number-theoretic-transform product on AVX2/FMA vectors of doubles.
 *
 * AVX2 has no 64-bit integer product, but it has fused products of doubles.
 * Three primes below 2^50 (each 1 more than a multiple of 2^26) hold residues
 * as whole numbers in doubles, kept near zero and not always reduced. A
 * product a·w modulo p takes the rounded product h = a·w, its exact error
 * fma(a, w, -h), a whole quotient q near h/p, and h - q·p from one more fused
 * product. The transform runs two levels at a time (radix 4) with cache
 * blocking; the product is taken modulo up to four polynomials x^h + 1, ...,
 * x^l - 1 (a truncated product) and put back together; Garner's form of the
 * Chinese remainder theorem then gives 64-bit limbs. Each limb is one
 * coefficient: coefficients are below n·2^128 for n limbs in the shorter
 * operand, so three primes take a shorter operand of up to TermsMost limbs.
 *
 * Built only for x86-64 targets with AVX2 and FMA and 64-bit limbs;
 * -DBIGMATH_AVX2_NTT=0 turns it off. Elsewhere BIGMATH_AVX2_NTT_ACTIVE is 0
 * and nothing here is declared beyond the switch.
 *
 * S. M. Mahbub Murshed (murshed@gmail.com)
 */

#ifndef NTT_MULTIPLICATION_AVX2
#define NTT_MULTIPLICATION_AVX2

#include <cstddef>
#include <span>
#include <vector>

#include "../../common/Constants.h"

#ifndef BIGMATH_AVX2_NTT
#define BIGMATH_AVX2_NTT 1
#endif

#if BIGMATH_AVX2_NTT && BIGMATH_LIMB_64 && defined(__x86_64__) && defined(__AVX2__) && defined(__FMA__)
#define BIGMATH_AVX2_NTT_ACTIVE 1
#else
#define BIGMATH_AVX2_NTT_ACTIVE 0
#endif

// Value-identical fallbacks of build/DispatchThresholds.h (the canonical home).
#ifndef BIGMATH_AVX2_NTT_THRESHOLD
#define BIGMATH_AVX2_NTT_THRESHOLD 200
#endif
#ifndef BIGMATH_AVX2_NTT_LOPSIDED_THRESHOLD
#define BIGMATH_AVX2_NTT_LOPSIDED_THRESHOLD 80
#endif
#ifndef BIGMATH_AVX2_NTT_SQUARE_THRESHOLD
#define BIGMATH_AVX2_NTT_SQUARE_THRESHOLD 200
#endif
#ifndef BIGMATH_AVX2_NTT_THREADED_MIN
#define BIGMATH_AVX2_NTT_THREADED_MIN 2400
#endif

#if BIGMATH_AVX2_NTT_ACTIVE
namespace BigMath
{
  namespace NTTMultiplicationAvx2
  {
    // The shorter operand has at most this many limbs.
    inline constexpr std::size_t TermsMost = 3000000;
    // The product has at most this many limbs: the primes have roots of unity of this order.
    inline constexpr std::size_t LengthMost = std::size_t(1) << 26;

    // Whether the transform takes operands of these lengths.
    inline bool Takes(std::size_t a, std::size_t b)
    {
      const std::size_t lo = a < b ? a : b;
      return lo >= 1 && lo <= TermsMost && a + b <= LengthMost;
    }

    // Whether the dispatcher uses it: shorter operand from the threshold, or
    // from the lopsided threshold when the longer is at least about twice as long.
    inline bool Preferred(std::size_t shorter, std::size_t longer)
    {
      if (!Takes(shorter, longer))
        return false;
      if (shorter <= (longer + 1) / 2)
        return shorter >= BIGMATH_AVX2_NTT_LOPSIDED_THRESHOLD;
      return shorter >= BIGMATH_AVX2_NTT_THRESHOLD;
    }
    inline bool PreferredSquare(std::size_t n)
    {
      return n >= BIGMATH_AVX2_NTT_SQUARE_THRESHOLD && Takes(n, n);
    }

    // r = a·b with la + lb limbs, or a·a when b is null (then lb = la).
    // Takes(la, lb) must hold; neither operand may alias r.
    void MultiplyInto(const DataT *a, std::size_t la, const DataT *b, std::size_t lb, DataT *r);

    // Trimmed products.
    std::vector<DataT> Multiply(std::span<const DataT> a, std::span<const DataT> b);
    std::vector<DataT> Square(std::span<const DataT> a);

    // Sets the product length from which threads are used, 0 for the default;
    // tests lower it. It changes the time, not the product.
    void SetThreadedFrom(std::size_t terms);
  }
}
#endif

#endif

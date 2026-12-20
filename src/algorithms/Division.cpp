/**
 * BigMath: Division dispatcher implementation.
 *
 * S. M. Mahbub Murshed (murshed@gmail.com)
 */

#include "biginteger/algorithms/Division.h"
#include "biginteger/algorithms/division/QuotientSizedDivision.h"
#include "biginteger/common/BitShifts.h"
#include "PowerOfTwo.h"

#include <stdexcept>

#ifndef BIGMATH_DIVEXACT_NEWTON_MIN_QUOTIENT
#define BIGMATH_DIVEXACT_NEWTON_MIN_QUOTIENT (LimbBits == 64 ? 1024 : 256)
#endif
#ifndef BIGMATH_DIVEXACT_BLOCK_MIN_DIVISOR
#define BIGMATH_DIVEXACT_BLOCK_MIN_DIVISOR (LimbBits == 64 ? 128 : 64)
#endif
#ifndef BIGMATH_DIVEXACT_HALF_BLOCK_MIN
#define BIGMATH_DIVEXACT_HALF_BLOCK_MIN (LimbBits == 64 ? 640 : 0)
#endif
#ifndef BIGMATH_DIVEXACT_BLOCK_MIN_RATIO
#define BIGMATH_DIVEXACT_BLOCK_MIN_RATIO (LimbBits == 64 ? 8 : 4)
#endif

namespace BigMath
{
  const SizeT NEWTON_MEDIUM_B = BIGMATH_NEWTON_MEDIUM_B;
  const SizeT NEWTON_RATIO20_B = BIGMATH_NEWTON_RATIO20_B;
  const SizeT NEWTON_RATIO20_NUMERATOR = BIGMATH_NEWTON_RATIO20_NUMERATOR;
  const SizeT NEWTON_RATIO20_DENOMINATOR = BIGMATH_NEWTON_RATIO20_DENOMINATOR;
  const SizeT NEWTON_RATIO2_B = BIGMATH_NEWTON_RATIO2_B;
  const SizeT NEWTON_RATIO2_NUMERATOR = BIGMATH_NEWTON_RATIO2_NUMERATOR;
  const SizeT NEWTON_RATIO2_DENOMINATOR = BIGMATH_NEWTON_RATIO2_DENOMINATOR;
  const SizeT BZ_DIVISOR_THRESHOLD = BIGMATH_BZ_DIVISOR_THRESHOLD;
  const SizeT NEWTON_SKEW_NUMERATOR = BIGMATH_NEWTON_SKEW_NUMERATOR;
  const SizeT NEWTON_SKEW_DENOMINATOR = BIGMATH_NEWTON_SKEW_DENOMINATOR;
  const SizeT NEWTON_RATIO35_B = BIGMATH_NEWTON_RATIO35_B;
  const SizeT NEWTON_RATIO35_NUMERATOR = BIGMATH_NEWTON_RATIO35_NUMERATOR;
  const SizeT NEWTON_RATIO35_DENOMINATOR = BIGMATH_NEWTON_RATIO35_DENOMINATOR;
  const SizeT NEWTON_MID_B = BIGMATH_NEWTON_MID_B;
  const SizeT NEWTON_MID_NUMERATOR = BIGMATH_NEWTON_MID_NUMERATOR;
  const SizeT NEWTON_MID_DENOMINATOR = BIGMATH_NEWTON_MID_DENOMINATOR;
  const SizeT NEWTON_BALANCED_B = BIGMATH_NEWTON_BALANCED_B;
  const SizeT NEWTON_BALANCED_NUMERATOR = BIGMATH_NEWTON_BALANCED_NUMERATOR;
  const SizeT NEWTON_BALANCED_DENOMINATOR = BIGMATH_NEWTON_BALANCED_DENOMINATOR;
  const SizeT QSIZED_MAIN_B = BIGMATH_QSIZED_MAIN_B;
  const SizeT QSIZED_MIN_DELTA = BIGMATH_QSIZED_MIN_DELTA;
  const SizeT QSIZED_SMALL_B = BIGMATH_QSIZED_SMALL_B;
  const SizeT QSIZED_SMALL_DELTA_DIV = BIGMATH_QSIZED_SMALL_DELTA_DIV;
  const SizeT NEWTON_HIGH_SKEW_B = BIGMATH_NEWTON_HIGH_SKEW_B;
  const SizeT NEWTON_HIGH_SKEW_NUMERATOR = BIGMATH_NEWTON_HIGH_SKEW_NUMERATOR;
  const SizeT NEWTON_HIGH_SKEW_DENOMINATOR = BIGMATH_NEWTON_HIGH_SKEW_DENOMINATOR;
  const SizeT DIV_BZ_MIN_B = BIGMATH_DIV_BZ_MIN_B;
  const SizeT DIV_NEWTON_MIN_B = BIGMATH_DIV_NEWTON_MIN_B;
  const SizeT DIV_NEWTON_SKEW_MIN_B = BIGMATH_DIV_NEWTON_SKEW_MIN_B;
  const SizeT DIV_NEWTON_SKEW_RATIO = BIGMATH_DIV_NEWTON_SKEW_RATIO;
  const SizeT DIV_NEWTON_SKEW_MIN_QUOTIENT = BIGMATH_DIV_NEWTON_SKEW_MIN_QUOTIENT;
  const SizeT DIV_BLOCK_MIN_B = BIGMATH_DIV_BLOCK_MIN_B;
  const SizeT DIV_BLOCK_MIN_RATIO = BIGMATH_DIV_BLOCK_MIN_RATIO;
  const SizeT DIV_BLOCK_MAX_RATIO = BIGMATH_DIV_BLOCK_MAX_RATIO;
  const SizeT DIV_NEWTON_NEAR2_MIN_B = BIGMATH_DIV_NEWTON_NEAR2_MIN_B;
  const SizeT DIV_QSIZED_MIN_QUOTIENT = BIGMATH_DIV_QSIZED_MIN_QUOTIENT;

  namespace
  {
    void DivideExactSchoolbook(std::span<DataT> quotient, std::span<const DataT> divisor)
    {
      const DataT inverse = detail::PowerOfTwo::InvertOddLimb(divisor.front());
      if (divisor.size() == 1)
      {
        if (divisor.front() == 1)
          return;
        DataT carry = 0;
        for (auto &limb : quotient)
        {
          const DataT digit = ((limb - carry) * inverse) & LimbMask;
          carry = static_cast<DataT>((ULong128{digit} * divisor.front() + carry) >> LimbBits);
          limb = digit;
        }
        return;
      }

      // Cancel one low limb of the dividend at a time. Store the quotient
      // digit in the vacated limb and ignore borrows past the quotient width.
      for (std::size_t i = 0; i + 1 < quotient.size(); ++i)
      {
        const DataT digit = (quotient[i] * inverse) & LimbMask;
        const auto length = std::min(divisor.size(), quotient.size() - i);
        DataT borrow = 0;
        if constexpr (LimbBits == 64)
          borrow = LimbKernel::SubMul1(quotient.data() + i, divisor.data(), length, digit);
        else
        {
          for (std::size_t j = 0; j < length; ++j)
          {
            const DataT product = digit * divisor[j] + borrow;
            const DataT low = product & LimbMask;
            const DataT limb = quotient[i + j];
            quotient[i + j] = (limb - low) & LimbMask;
            borrow = (product >> LimbBits) + (limb < low);
          }
        }
        for (std::size_t j = i + length; borrow != 0 && j < quotient.size(); ++j)
        {
          const DataT limb = quotient[j];
          quotient[j] = (limb - borrow) & LimbMask;
          borrow = limb < borrow;
        }
        quotient[i] = digit;
      }
      quotient.back() = (quotient.back() * inverse) & LimbMask;
    }

    void DivideExactBlocks(std::span<DataT> quotient, std::span<const DataT> divisor, std::size_t blockSize)
    {
      using namespace detail::PowerOfTwo;
      const auto inverse = InvertOddLimbs(divisor, blockSize);
      while (!quotient.empty())
      {
        const auto width = std::min(quotient.size(), blockSize);
        auto digits = MultiplyLow(quotient.first(width), inverse, width);
        digits.resize(width);
        auto tail = quotient.subspan(width);
        if (!tail.empty())
        {
          // Only the product's low quotient.size() limbs are subtracted.
          const auto product = detail::MultiplyLimbs(
              divisor.first(std::min(divisor.size(), quotient.size())), digits, CurrentBase);
          const auto high = High(product, width);
          // The product and dividend have identical low limbs. Subtracting
          // the low block produces no borrow into this remaining window.
          if (!high.empty())
          {
            if constexpr (LimbBits == 64)
              LimbKernel::SubInPlace(tail.data(), tail.size(), high.data(), high.size());
            else
            {
              DataT borrow = 0;
              const auto shared = std::min(tail.size(), high.size());
              std::size_t i = 0;
              for (; i < shared; ++i)
              {
                const DataT subtrahend = high[i] + borrow;
                const DataT limb = tail[i];
                tail[i] = (limb - subtrahend) & LimbMask;
                borrow = limb < subtrahend;
              }
              for (; i < tail.size() && borrow != 0; ++i)
              {
                const DataT limb = tail[i];
                tail[i] = (limb - borrow) & LimbMask;
                borrow = limb < borrow;
              }
            }
          }
        }
        std::copy(digits.begin(), digits.end(), quotient.begin());
        quotient = tail;
      }
    }

    std::vector<DataT> ShiftRightLow(std::span<const DataT> limbs, Int bits, std::size_t count)
    {
      // A partial shift also needs the limb just above the requested window.
      auto low = ShiftRightBits(detail::PowerOfTwo::Low(limbs, count + (bits != 0)), bits, LimbBits);
      if (low.size() > count)
        low.resize(count);
      return low;
    }
  }

  std::vector<DataT> detail::DivideExactLimbs(std::span<const DataT> a, std::span<const DataT> b)
  {
    a = a.first(LimbDetail::TrimmedLimbCount(a));
    b = b.first(LimbDetail::TrimmedLimbCount(b));
    if (b.empty() || (b.size() == 1 && b.front() == 0))
      throw std::invalid_argument("Division by zero");
    if (a.empty() || (a.size() == 1 && a.front() == 0))
      return {0};

    const auto dividendBits = LimbDetail::BitLength(a);
    const auto divisorBits = LimbDetail::BitLength(b);
    if (dividendBits < divisorBits)
      throw std::invalid_argument("DivideExact requires an exact multiple");
    // The quotient fits in this many limbs. Modulo B^count therefore
    // determines it uniquely after both operands are shifted by v2(b).
    const auto count = (dividendBits - divisorBits) / LimbBits + 1;
    std::size_t zeroLimbs = 0;
    while (b[zeroLimbs] == 0)
      ++zeroLimbs;
    b = b.subspan(zeroLimbs);
    a = a.subspan(zeroLimbs);
    const Int shift = std::countr_zero(b.front());

    auto quotient = ShiftRightLow(a, shift, count);
    std::vector<DataT> shiftedDivisor;
    if (shift != 0)
    {
      shiftedDivisor = ShiftRightLow(b, shift, count);
      b = shiftedDivisor;
    }
    b = PowerOfTwo::Low(b, count);
    b = b.first(LimbDetail::TrimmedLimbCount(b));

    // Lifting costs more than the schoolbook loop on narrow divisors,
    // even when the quotient is long. See the exact division benchmark.
    constexpr std::size_t newtonMin = BIGMATH_DIVEXACT_NEWTON_MIN_QUOTIENT;
    const std::size_t minDivisor = LimbBits == 32 ? 128 : (count >= 2048 ? 256 : 512);
    if (newtonMin != 0 && count >= newtonMin && b.size() >= minDivisor)
      return PowerOfTwo::MultiplyLow(quotient, PowerOfTwo::InvertOddLimbs(b, count), count);

    quotient.resize(count);
    // A quotient about as long as the divisor: two blocks of half its length,
    // each one product with an inverse of half the length and one with the
    // divisor, in place of the quadratic loop.
    constexpr std::size_t halfMin = BIGMATH_DIVEXACT_HALF_BLOCK_MIN;
    if (halfMin != 0 && b.size() >= halfMin && count >= halfMin)
    {
      DivideExactBlocks(quotient, b, std::min(b.size(), (count + 1) / 2));
      return quotient;
    }
    // Reuse a shorter inverse when full-width lifting costs too much
    // but the quotient has enough blocks to amortize the setup.
    constexpr std::size_t blockMin = BIGMATH_DIVEXACT_BLOCK_MIN_DIVISOR;
    if (newtonMin != 0 && blockMin != 0 && b.size() >= blockMin &&
        count / b.size() >= BIGMATH_DIVEXACT_BLOCK_MIN_RATIO)
      DivideExactBlocks(quotient, b, b.size());
    else
      DivideExactSchoolbook(quotient, b);
    return quotient;
  }

  std::pair<std::vector<DataT>, std::vector<DataT>> DivideAndRemainder(
      std::vector<DataT> const &a,
      std::vector<DataT> const &b,
      BaseT base,
      bool computeRemainder)
  {
    return detail::DivideAndRemainderLimbs(a, b, base, computeRemainder);
  }

  std::pair<std::vector<DataT>, std::vector<DataT>> detail::DivideAndRemainderLimbs(
      std::span<const DataT> a, std::span<const DataT> b, BaseT base, bool computeRemainder)
  {
    if (IsZero(b))
      throw std::invalid_argument("Division by zero");

    if (IsZero(a))
    {
      auto q = std::vector<DataT>{0};
      return {q, q};
    }

    Int cmp = Compare(a, b);
    if (cmp == 0)
      return {std::vector<DataT>{1}, std::vector<DataT>{0}};
    if (cmp < 0)
      return {std::vector<DataT>{0}, computeRemainder ? std::vector<DataT>(a.begin(), a.end())
                                                    : std::vector<DataT>()};

    if (base == Base2_64)
    {
      // 64-bit limbs: rule and measurements in build/DispatchThresholds.h.
      const ULong nb = b.size();
      const ULong na = a.size();
      const ULong delta = na > nb ? na - nb : 0; // quotient has delta + 1 limbs

      // Quotient only, quotient shorter than the divisor: the operands' top
      // limbs determine it. With t = delta + 4 and s = nb - t, let
      // a' = floor(a / B^s), b' = floor(b / B^s) and (q', r') their quotient
      // and remainder. Then
      //   a/b < (a' + 1) / b'  = q' + (r' + 1) / b' <= q' + 1
      //   a/b > a' / (b' + 1)  > a'/b' - B^-2 = q' + r'/b' - B^-2
      // (a' < B^(delta+t) and b' >= B^(t-1), so a' / (b'(b'+1)) < B^-2).
      // So q is q' or q' - 1, and it is q' whenever r' >= B^(delta+2) — for
      // random operands all but ~2^-128 of the time. That costs a
      // (2*delta+4)-by-(delta+4) division instead of work proportional to
      // delta * nb. Otherwise (exact multiples of b always land here: their
      // r' is tiny) one delta x nb product settles it, which is what the
      // full division would have cost anyway.
      constexpr ULong QGuard = 4;
      if (!computeRemainder && delta + QGuard < nb && a.back() != 0 && b.back() != 0)
      {
        const size_t s = (size_t)(nb - (delta + QGuard));
        auto top = delta + QGuard < DIV_BZ_MIN_B
            ? FastDivision::DivideAndRemainder(a.subspan(s), b.subspan(s), base, true)
            : DivideAndRemainderLimbs(a.subspan(s), b.subspan(s), base, true);
        std::vector<DataT> &q = top.first;
        TrimZerosToOne(q);
        TrimZerosToOne(top.second);
        if (top.second.size() < delta + 3) // r' < B^(delta+2)
        {
          std::vector<DataT> product = MultiplyLimbs(q, b, base);
          TrimZerosToOne(product);
          if (Compare(product, a) > 0)
          {
            static const std::vector<DataT> one{1};
            q = Subtract(q, one, base);
            TrimZerosToOne(q);
          }
        }
        return {std::move(q), std::vector<DataT>()};
      }

      if (nb < DIV_BZ_MIN_B)
        return FastDivision::DivideAndRemainder(a, b, base, computeRemainder);

      // Blockwise Newton with a partial reciprocal: see DispatchThresholds.h.
      if (DIV_BLOCK_MIN_B != 0 && nb >= DIV_BLOCK_MIN_B &&
          na >= (ULong)DIV_BLOCK_MIN_RATIO * nb && na <= (ULong)DIV_BLOCK_MAX_RATIO * nb)
      {
        std::vector<DataT> q, r;
        if (NewtonDivision::DivideInBlocksAuto(a, b, q, r))
          return {std::move(q), computeRemainder ? std::move(r) : std::vector<DataT>()};
      }

      if (delta >= nb)
      {
        // Ratio >= 2: a full-size reciprocal pays off from DIV_NEWTON_MIN_B,
        // earlier when there are several quotient blocks to amortize it over.
        if (nb >= DIV_NEWTON_MIN_B ||
            (nb >= DIV_NEWTON_SKEW_MIN_B && na >= (ULong)DIV_NEWTON_SKEW_RATIO * nb &&
             delta >= DIV_NEWTON_SKEW_MIN_QUOTIENT))
          return NewtonDivision::DivideAndRemainderLimbs(a, b, base, computeRemainder);
        return BurnikelZieglerDivision::DivideAndRemainder(a, b, base, computeRemainder);
      }

      // Quotient shorter than the divisor. Long quotients: divide the operand
      // tops with Newton and back-multiply once. (QuotientSizedDivision needs
      // delta + GUARD < nb; the margin here keeps well inside that.)
      if (delta >= DIV_QSIZED_MIN_QUOTIENT && delta + 2 * QuotientSizedDivision::GUARD < nb)
        return QuotientSizedDivision::DivideAndRemainderLimbs(a, b, base, computeRemainder);
      if (nb >= DIV_NEWTON_NEAR2_MIN_B && 4 * delta >= 3 * nb)
        return NewtonDivision::DivideAndRemainderLimbs(a, b, base, computeRemainder);
      return BurnikelZieglerDivision::DivideAndRemainder(a, b, base, computeRemainder);
    }

    // Legacy 32-in-64 layout and other bases: the pre-2026-11 bands.
    // Newton handles any ratio via blockwise mode; pick when divisor is large enough
    // for reciprocal-setup amortization and skew is in band.
    bool newton_medium_skew =
        b.size() >= NEWTON_MEDIUM_B &&
        NEWTON_SKEW_DENOMINATOR * a.size() >= NEWTON_SKEW_NUMERATOR * b.size();
    // Ratio ≥ 7/2 from 1280: Newton wins ratio 4-5 at 1280-1408; 1024 stays BZ.
    bool newton_ratio35 =
        b.size() >= NEWTON_RATIO35_B &&
        NEWTON_RATIO35_DENOMINATOR * a.size() >= NEWTON_RATIO35_NUMERATOR * b.size();
    // Exactly-2.5 band: padded BZ beats Newton below NEWTON_MID_B at ratio
    // 2.5, while the medium band's 14/5 keeps the ratio-3 knife-edge.
    bool newton_mid_skew =
        b.size() >= NEWTON_MID_B &&
        NEWTON_MID_DENOMINATOR * a.size() >= NEWTON_MID_NUMERATOR * b.size();
    // Near-balanced (ratio ≥ 4/3) band: only above NEWTON_BALANCED_B, where BZ's
    // near-balanced path degrades erratically (measured 2×–4.5× slower than
    // Newton at b ≥ 100k limbs); below it BZ wins, so leave it alone.
    bool newton_balanced =
        b.size() >= NEWTON_BALANCED_B &&
        NEWTON_BALANCED_DENOMINATOR * a.size() >= NEWTON_BALANCED_NUMERATOR * b.size();
    bool newton_high_skew =
        b.size() >= NEWTON_HIGH_SKEW_B &&
        NEWTON_HIGH_SKEW_DENOMINATOR * a.size() >= NEWTON_HIGH_SKEW_NUMERATOR * b.size();
    // Ratio-≥2 band between the mid (5/2) and ratio-8/5 bands.
    bool newton_ratio20 =
        b.size() >= NEWTON_RATIO20_B &&
        NEWTON_RATIO20_DENOMINATOR * a.size() >= NEWTON_RATIO20_NUMERATOR * b.size();
    // Ratio-≥8/5 band between the ratio-2 and balanced (4/3) bands.
    bool newton_ratio2 =
        b.size() >= NEWTON_RATIO2_B &&
        NEWTON_RATIO2_DENOMINATOR * a.size() >= NEWTON_RATIO2_NUMERATOR * b.size();
    bool newton_eligible = newton_medium_skew || newton_ratio35 || newton_mid_skew || newton_balanced || newton_high_skew || newton_ratio20 || newton_ratio2;
    if (newton_eligible)
      return NewtonDivision::DivideAndRemainderLimbs(a, b, base, computeRemainder);

    // Short-quotient band: large divisors below the Newton balanced band
    // (ratio < 4/3) with a quotient big enough that FastDivision's O(n*delta)
    // loses. BZ's near-balanced path blows up 7-128x on 2^k+1-family divisor
    // sizes here; quotient-sized division scales with the quotient instead.
    bool qsized_main =
        b.size() >= QSIZED_MAIN_B &&
        a.size() >= b.size() + QSIZED_MIN_DELTA &&
        NEWTON_BALANCED_DENOMINATOR * a.size() < NEWTON_BALANCED_NUMERATOR * b.size();
    // Thin-quotient extension below the balanced floor: delta <= b/8. Generic
    // wins are modest; the point is the 3-14x BZ pathology on 2^k+1-family
    // divisor sizes in this band.
    bool qsized_thin =
        b.size() >= QSIZED_SMALL_B &&
        a.size() >= b.size() + QSIZED_MIN_DELTA &&
        (a.size() - b.size()) * QSIZED_SMALL_DELTA_DIV <= b.size();
    bool qsized_eligible =
        (base == Base2_32 || base == Base2_64) && (qsized_main || qsized_thin);
    if (qsized_eligible)
      return QuotientSizedDivision::DivideAndRemainderLimbs(a, b, base, computeRemainder);

    // BZ for large near-balanced divisors and for big-and-skewed cases.
    // The +32-limb quotient-bulk guard in the near-balanced clause excludes
    // degenerate cases where a ≈ b and the quotient is 0-2 limbs — BZ would
    // split a into m = n/2 blocks and run wasted m×m multiplies on mostly-zero
    // high blocks, while FastDivision short-circuits via a single qhat
    // iteration. Regressed 5M×5M balanced 1.45 → 4.48 ms before this guard.
    bool bz_eligible =
        (base == Base2_32 || base == Base2_64) &&
        b.size() > BZ_DIVISOR_THRESHOLD &&
        ((b.size() >= 1024 && a.size() >= b.size() + 32 && a.size() <= 3 * b.size()) ||
         (a.size() > 2048 && a.size() > 3 * b.size()));
    if (bz_eligible)
      return BurnikelZieglerDivision::DivideAndRemainder(a, b, base, computeRemainder);

    return FastDivision::DivideAndRemainder(a, b, base, computeRemainder);
  }

  std::vector<DataT> Divide(std::vector<DataT> const &a,
                            std::vector<DataT> const &b,
                            BaseT base)
  {
    return DivideAndRemainder(a, b, base, false).first;
  }

  std::pair<std::vector<DataT>, std::vector<DataT>> DivideAndRemainder(
      std::vector<DataT> const &a,
      DataT b,
      BaseT base)
  {
    if (b == 0)
      throw std::invalid_argument("Division by zero");

    if (IsZero(a))
    {
      auto q = std::vector<DataT>{0};
      return {q, q};
    }

    Int cmp = Compare(a, b);
    if (cmp == 0)
      return {std::vector<DataT>{1}, std::vector<DataT>{0}};
    if (cmp < 0)
      return {std::vector<DataT>{0}, a};

    return ClassicDivision::DivideAndRemainder(a, b, base);
  }

  std::vector<DataT> Divide(std::vector<DataT> const &a,
                            DataT b,
                            BaseT base)
  {
    if (b == 0)
      throw std::invalid_argument("Division by zero");

    if (IsZero(a))
      return std::vector<DataT>{0};

    Int cmp = Compare(a, b);
    if (cmp == 0)
      return std::vector<DataT>{1};
    if (cmp < 0)
      return std::vector<DataT>{0};

    return ClassicDivision::Divide(a, b, base);
  }
}

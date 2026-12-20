// Newton division: the reciprocal's accuracy contract, and "no silent
// schoolbook fallback".
//
// ApproxReciprocal builds its result with Newton steps along a guarded
// precision schedule. The contract is 0 <= floor(B^(2n)/D) - R <= 3 at every
// size; an earlier exact-doubling schedule drifted by ~B^6 at n = 1024 and was
// patched with an extra full-size iteration. NewtonDivision::FallbackCount()
// counts the times a division gave up on the reciprocal path; the result is
// still right when that happens, only quadratic, so it has to be asserted.

#include "unit_test_framework.h"

#include <cstdint>
#include <random>
#include <vector>

#include "biginteger/algorithms/Addition.h"
#include "biginteger/algorithms/Multiplication.h"
#include "biginteger/algorithms/Subtraction.h"
#include "biginteger/algorithms/division/BurnikelZieglerDivision.h"
#include "biginteger/algorithms/division/FastDivision.h"
#include "biginteger/algorithms/division/NewtonDivision.h"
#include "biginteger/common/Comparator.h"

using namespace BigMath;

namespace
{
  std::vector<DataT> Trimmed(std::vector<DataT> v)
  {
    while (v.size() > 1 && v.back() == 0)
      v.pop_back();
    return v;
  }

  // kind 0: random; 1: all ones; 2: B^n/2 + 1 (reciprocal just under 2·B^n);
  // 3: B^n/2 exactly; 4: random with a zeroed low half.
  std::vector<DataT> Divisor(SizeT n, int kind, std::mt19937_64 &gen)
  {
    std::vector<DataT> d(n);
    for (auto &x : d)
      x = (kind == 0 || kind == 4) ? gen() : (kind == 1 ? ~(DataT)0 : 0);
    if (kind == 4)
      for (SizeT i = 0; i < n / 2; ++i)
        d[i] = 0;
    d.back() |= (DataT)1 << 63;
    if (kind == 2)
      d[0] |= 1;
    return d;
  }
}

#if BIGMATH_LIMB_64

// Quotient-only division leaves out the last remainder product when its guard
// limb proves the quotient. Exact multiples of b and their neighbors put that
// limb at a wrap, where it must not.
REGISTER_TEST(NewtonDivision, QuotientOnlyMatchesFullDivision)
{
  std::mt19937_64 gen(0x60A2DULL);
  const std::vector<DataT> one{1};
  for (SizeT n : {40, 129, 700, 1025, 1700})
    for (int kind = 0; kind < 5; ++kind)
      for (SizeT m : {n - 2, n - 1, n, n + 1, 2 * n, 2 * n + 1, 3 * n - 1, 3 * n + 7})
      {
        auto b = Divisor(n, kind, gen);
        if (kind == 0)
          b.back() >>= 13; // a normalization shift
        std::vector<DataT> q(m);
        for (auto &x : q) x = gen();
        q.back() |= 1;
        std::vector<DataT> rest(n);
        for (auto &x : rest) x = gen();
        rest.back() >>= 14;
        const auto exact = Multiply(q, b, Base2_64);
        const long before = NewtonDivision::FallbackCount();
        const long skipped = NewtonDivision::SkippedRemainderCount();

        // a = qb: the fraction is zero, so the guard limb sits at the wrap.
        ASSERT_TRUE(Trimmed(NewtonDivision::DivideAndRemainder(exact, b, Base2_64, false).first) == Trimmed(q));
        // a = qb - 1: quotient q - 1, with a fraction just below one.
        auto below = NewtonDivision::DivideAndRemainder(Subtract(exact, one, Base2_64), b, Base2_64, false).first;
        ASSERT_TRUE(Trimmed(below) == Trimmed(Subtract(q, one, Base2_64)));
        ASSERT_EQ(skipped, NewtonDivision::SkippedRemainderCount());

        // a = qb + rest: an ordinary fraction, so the product is left out.
        const auto a = Add(exact, rest, Base2_64);
        auto quotient = NewtonDivision::DivideAndRemainder(a, b, Base2_64, false).first;
        auto full = NewtonDivision::DivideAndRemainder(a, b, Base2_64, true);
        ASSERT_TRUE(Trimmed(quotient) == Trimmed(full.first));
        ASSERT_TRUE(Trimmed(quotient) == Trimmed(q));
        if (kind == 0)
          ASSERT_TRUE(NewtonDivision::SkippedRemainderCount() > skipped);
        ASSERT_EQ(before, NewtonDivision::FallbackCount());

        // The cached form, used twice.
        NewtonDivision::Divider divider(b, Base2_64);
        ASSERT_TRUE(Trimmed(divider.Divide(a)) == Trimmed(q));
        ASSERT_TRUE(Trimmed(divider.Divide(exact)) == Trimmed(q));
      }
}

// Products that share an operand's transforms match products that do not,
// also when the lengths change in between.
REGISTER_TEST(NewtonDivision, HeldSpectrumMatchesFreshProduct)
{
  std::mt19937_64 gen(0x4E1DULL);
  for (SizeT n : {700, 1024, 1300, 2596, 5000})
  {
    const auto b = Divisor(n, 0, gen);
    NttCrt::HeldSpectrum held, heldCyclic;
    for (SizeT m : {n, n, n / 2, n + 1, (SizeT)(2 * n), n, n})
    {
      const auto a = Divisor(m, 0, gen);
      ASSERT_TRUE(NttCrt::Multiply(a, b, Base2_64) == NttCrt::Multiply(a, b, Base2_64, &held));
      const SizeT L = std::bit_ceil((SizeT)std::max(m, n));
      ASSERT_TRUE(NttCrt::MultiplyMod2km1(a, b, L, Base2_64) ==
                  NttCrt::MultiplyMod2km1(a, b, L, Base2_64, &heldCyclic));
    }
  }
}

REGISTER_TEST(NewtonDivision, ReciprocalWithinThreeUlpsAndNeverOver)
{
  std::mt19937_64 gen(0x2EC1920CULL);
  const std::vector<DataT> three{3};
  for (SizeT n : {2, 3, 5, 16, 17, 31, 32, 33, 34, 63, 64, 65, 66, 100, 129, 130, 255, 256, 257, 258, 400, 511, 512, 513, 514,
                  639, 640, 641, 800, 1023, 1024, 1025, 1026, 1280, 1281, 1500, 2047, 2048, 2049, 3000, 4096, 5000})
  {
    for (int kind = 0; kind < 5; ++kind)
    {
      auto D = Divisor(n, kind, gen);
      // Exact floor(B^(2n) / D) by divide-and-conquer division.
      std::vector<DataT> num(2 * n + 1, 0);
      num[2 * n] = 1;
      auto exact = Trimmed(BurnikelZieglerDivision::DivideAndRemainder(num, D, Base2_64, false).first);
      auto R = Trimmed(NewtonDivision::ApproxReciprocal(D, false));
      ASSERT_TRUE(Compare(R, exact) <= 0);                          // never an overestimate
      ASSERT_TRUE(Compare(Add(R, three, Base2_64), exact) >= 0);    // within 3 ulps
    }
  }
}

REGISTER_TEST(NewtonDivision, MatchesReferenceWithoutFallback)
{
  std::mt19937_64 gen(0x9E77DEEDULL);
  const long before = NewtonDivision::FallbackCount();
  for (SizeT n : {2, 7, 33, 64, 65, 130, 257, 400, 513, 640, 641, 1000, 1024, 1025, 1281, 2048, 2049, 3001})
    for (double ratio : {1.02, 1.3, 1.99, 2.0, 2.01, 3.0, 4.5, 7.0})
      for (int kind = 0; kind < 5; ++kind)
      {
        SizeT na = (SizeT)(n * ratio + 0.5);
        if (na <= n)
          na = n + 1;
        auto b = Divisor(n, kind, gen);
        if (kind == 0)
          b.back() = gen() | 1; // un-normalized top limb as well
        std::vector<DataT> a(na);
        for (auto &x : a)
          x = kind == 1 ? ~(DataT)0 : gen();
        if (kind == 3)
        {
          // Dividend whose top limbs equal the divisor's: quotient digits B − 1.
          for (SizeT i = 0; i < n; ++i)
            a[na - n + i] = b[i];
          for (SizeT i = 0; i < na - n; ++i)
            a[i] = ~(DataT)0;
        }
        if (a.back() == 0)
          a.back() = 1;

        auto qr = NewtonDivision::DivideAndRemainder(a, b, Base2_64, true);
        auto q = Trimmed(qr.first), r = Trimmed(qr.second);
        ASSERT_TRUE(Compare(r, Trimmed(b)) < 0);
        ASSERT_TRUE(Trimmed(Add(Multiply(q, b, Base2_64), r, Base2_64)) == Trimmed(a));
        auto ref = BurnikelZieglerDivision::DivideAndRemainder(a, b, Base2_64, true);
        ASSERT_TRUE(q == Trimmed(ref.first));
        ASSERT_TRUE(r == Trimmed(ref.second));
      }
  ASSERT_EQ(NewtonDivision::FallbackCount(), before);
}

REGISTER_TEST(NewtonDivision, CachedDividerMatchesAndDoesNotFallBack)
{
  std::mt19937_64 gen(0xD171DE2ULL);
  const long before = NewtonDivision::FallbackCount();
  for (SizeT n : {64, 257, 1024, 2049})
  {
    auto b = Divisor(n, 0, gen);
    b.back() = gen() | 1;
    NewtonDivision::Divider divider(b, Base2_64);
    for (SizeT na : {n + 1, n + n / 2, 2 * n, 2 * n + 1, 3 * n + 5, 6 * n})
    {
      std::vector<DataT> a(na);
      for (auto &x : a)
        x = gen();
      if (a.back() == 0)
        a.back() = 1;
      auto qr = divider.DivideAndRemainder(a, true);
      auto ref = BurnikelZieglerDivision::DivideAndRemainder(a, b, Base2_64, true);
      ASSERT_TRUE(Trimmed(qr.first) == Trimmed(ref.first));
      ASSERT_TRUE(Trimmed(qr.second) == Trimmed(ref.second));
    }
  }
  ASSERT_EQ(NewtonDivision::FallbackCount(), before);
}

#endif

#if BIGMATH_LIMB_64

// Blockwise division with a short leading block. The normalization shift
// pushes a limb out of a dividend of exactly k*n limbs whenever the divisor's
// top limb has leading zeros and the dividend's top limb is large enough, so
// the first block then carries a single quotient limb; lengths just above a
// multiple of n give the other short heads. Those go to schoolbook up to
// BIGMATH_NEWTON_SCHOOLBOOK_HEAD limbs — both sides of that edge are covered.
REGISTER_TEST(NewtonDivision, ShortLeadingBlock)
{
  std::mt19937_64 gen(0x4EADULL);
  const long before = NewtonDivision::FallbackCount();
  const DataT M = ~(DataT)0;
  const SizeT head = BIGMATH_NEWTON_SCHOOLBOOK_HEAD;
  for (SizeT n : {70, 257, 1536})
    for (SizeT extra : {(SizeT)0, (SizeT)1, (SizeT)2, head - 1, head, head + 1, head + 2})
      for (SizeT blocks : {2, 3, 4})
      {
        if (n == 1536 && blocks == 4)
          continue;
        for (DataT bTop : {M, (DataT)1 << 63, (DataT)1 << 62, (DataT)0x1234, (DataT)1})
          for (DataT aTop : {M, (DataT)1 << 63, (DataT)0x9876543210ULL, (DataT)1})
          {
            std::vector<DataT> a(blocks * n + extra), b(n);
            for (auto &x : a) x = gen();
            for (auto &x : b) x = gen();
            a.back() = aTop;
            b.back() = bTop;
            auto qr = NewtonDivision::DivideAndRemainder(a, b, Base2_64, true);
            auto ref = BurnikelZieglerDivision::DivideAndRemainder(a, b, Base2_64, true);
            ASSERT_TRUE(Trimmed(qr.first) == Trimmed(ref.first));
            ASSERT_TRUE(Trimmed(qr.second) == Trimmed(ref.second));
            ASSERT_TRUE(Trimmed(NewtonDivision::Divide(a, b, Base2_64)) == Trimmed(ref.first));
          }
      }
  // Dividend whose leading block equals the divisor: head quotient exactly 1,
  // head remainder 0.
  for (SizeT n : {70, 300})
  {
    std::vector<DataT> b(n);
    for (auto &x : b) x = gen();
    b.back() |= (DataT)1 << 63;
    std::vector<DataT> a(3 * n, 0);
    for (SizeT i = 0; i < n; ++i) a[2 * n + i] = b[i];
    auto qr = NewtonDivision::DivideAndRemainder(a, b, Base2_64, true);
    auto ref = BurnikelZieglerDivision::DivideAndRemainder(a, b, Base2_64, true);
    ASSERT_TRUE(Trimmed(qr.first) == Trimmed(ref.first));
    ASSERT_TRUE(Trimmed(qr.second) == Trimmed(ref.second));
  }
  ASSERT_EQ(NewtonDivision::FallbackCount(), before);
}

#endif

#if BIGMATH_LIMB_64 && BIGMATH_NTT_CRT

// DivideChunk picks its quotient estimate from the predicted length, so the
// prediction must match the transform the product runs. The residue planes
// keep the length of the last product.
REGISTER_TEST(NewtonDivision, PredictedTransformLengthMatchesProduct)
{
  std::mt19937_64 gen(0x7A45F0ULL);
  auto check = [&](SizeT la, SizeT lb) {
    std::vector<DataT> a(la), b(lb);
    for (auto &x : a) x = gen() | 1;
    for (auto &x : b) x = gen() | 1;
    NttCrt::Multiply(a, b, Base2_64);
    ASSERT_EQ((ULong)NttCrt::GetProductWorkspace().fa1.size(),
              NttCrt::ProductTransformLength(la, lb, Base2_64));
  };
  // Limb sums around H, 1.25 H, 1.5 H and 2 H coefficients.
  for (SizeT h : {512, 1024, 2048, 8192, 32768})
    for (SizeT sum : {h, h + h / 4, h + h / 2, 2 * h})
      for (int d = -1; d <= 1; ++d)
      {
        check((sum + d) / 2, sum + d - (sum + d) / 2);
        check((sum + d) / 3, sum + d - (sum + d) / 3);
      }
}

// Divisor lengths whose full and top-limb estimate products round to one
// power of two while only the shorter one runs the truncated transform.
REGISTER_TEST(NewtonDivision, TruncatedEstimateNearExactMultiples)
{
  std::mt19937_64 gen(0xE57ULL);
  const long before = NewtonDivision::FallbackCount();
  const std::vector<DataT> one{1};
  for (SizeT n : {2048, 2049, 2596, 3071, 3072, 4097, 5191})
  {
    const ULong full = NttCrt::ProductTransformLength(2 * n, n + 1, Base2_64);
    const ULong top = NttCrt::ProductTransformLength(n + 1, n + 1, Base2_64);
    ASSERT_TRUE(top <= full);
    for (int kind = 0; kind < 5; ++kind)
      for (DataT bTop : {(DataT)0, (DataT)1, (DataT)1 << 62})
      {
        auto b = Divisor(n, kind, gen);
        if (bTop != 0)
          b.back() = bTop; // normalization shifts 63 and 1
        // Quotient of several blocks: random, then all ones.
        std::vector<DataT> q(2 * n + 3);
        for (auto &x : q) x = kind & 1 ? ~(DataT)0 : gen();
        q.back() |= 1;
        const auto product = Trimmed(Multiply(q, b, Base2_64));
        const auto largest = Trimmed(Subtract(b, one, Base2_64));

        auto exact = NewtonDivision::DivideAndRemainder(product, b, Base2_64, true);
        ASSERT_TRUE(Trimmed(exact.first) == q);
        ASSERT_TRUE(IsZero(exact.second));
        auto above = NewtonDivision::DivideAndRemainder(Trimmed(Add(product, largest, Base2_64)), b, Base2_64, true);
        ASSERT_TRUE(Trimmed(above.first) == q);
        ASSERT_TRUE(Trimmed(above.second) == largest);
        auto below = NewtonDivision::DivideAndRemainder(Trimmed(Subtract(product, one, Base2_64)), b, Base2_64, true);
        ASSERT_TRUE(Trimmed(below.first) == Trimmed(Subtract(q, one, Base2_64)));
        ASSERT_TRUE(Trimmed(below.second) == largest);
      }
  }
  ASSERT_EQ(NewtonDivision::FallbackCount(), before);
}

#endif

#if BIGMATH_LIMB_64

// Leading blocks on both sides of the divide-and-conquer head limits: half
// the divisor below 4096 limbs, a third below 10240, then a quarter.
REGISTER_TEST(NewtonDivision, RecursiveLeadingBlock)
{
  std::mt19937_64 gen(0x4EAD2ULL);
  const long before = NewtonDivision::FallbackCount();
  for (SizeT n : {200, 1601, 4095, 4096, 10239, 10240})
    for (SizeT part : {2, 3, 4})
      for (int kind = 0; kind < 15; ++kind)
      {
        const SizeT extra = n / part + kind / 5 - 1;
        auto b = Divisor(n, kind % 5, gen);
        std::vector<DataT> a(2 * n + extra);
        for (auto &x : a) x = kind % 5 == 1 || kind % 5 == 3 ? ~(DataT)0 : gen() | 1;
        auto qr = NewtonDivision::DivideAndRemainder(a, b, Base2_64, true);
        auto ref = BurnikelZieglerDivision::DivideAndRemainder(a, b, Base2_64, true);
        ASSERT_TRUE(Trimmed(qr.first) == Trimmed(ref.first));
        ASSERT_TRUE(Trimmed(qr.second) == Trimmed(ref.second));
      }
  ASSERT_EQ(NewtonDivision::FallbackCount(), before);
}

#endif

REGISTER_TEST(NewtonDivision, BlockwiseMatchesFullDivision)
{
  std::mt19937_64 gen(0xB10C4ULL);
  for (SizeT n : {301, 700, 1100})
    for (int kind = 0; kind < 5; ++kind)
      for (SizeT extra : {n, 2 * n + 3, 3 * n - 1})
      {
        auto b = Divisor(n, kind, gen);
        if (kind == 0)
          b.back() >>= 13; // a normalization shift
        std::vector<DataT> a(n + extra);
        for (auto &x : a) x = gen();
        const auto ref = FastDivision::DivideAndRemainder(a, b, Base2_64, true);
        const SizeT delta = (SizeT)a.size() - n;
        const SizeT widths[] = {300, delta / 3 + 1, delta / 2 + 1, delta};
        for (SizeT w : widths)
        {
          if (w < 2 || w + 1 >= n)
            continue;
          const auto got = NewtonDivision::DivideInBlocks(a, b, w);
          ASSERT_TRUE(Trimmed(got.first) == Trimmed(ref.first));
          ASSERT_TRUE(Trimmed(got.second) == Trimmed(ref.second));
        }
        const auto automatic = NewtonDivision::BlockWidthFor((SizeT)a.size(), n);
        if (automatic != 0)
        {
          const auto got = NewtonDivision::DivideInBlocks(a, b, automatic);
          ASSERT_TRUE(Trimmed(got.first) == Trimmed(ref.first));
        }
      }
}

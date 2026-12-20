// Limb kernels (common/LimbKernels.h) vs one-limb-at-a-time references.
//
// The kernels process four limbs per straight-line block with flag-chained
// carries; the references below are the plain 128-bit-accumulator loops they
// replaced. Sizes sweep every block remainder (n % 4) and the patterns hit
// the long-carry cases (all-ones limbs, maximal multiplier).

#include "unit_test_framework.h"

#include <cstdint>
#include <random>
#include <vector>

#include "biginteger/algorithms/multiplication/ToomKernels.h"
#include "biginteger/common/LimbKernels.h"

using namespace BigMath;

namespace
{
  std::vector<DataT> Pattern(SizeT n, int kind, std::mt19937_64 &gen)
  {
    std::vector<DataT> v(n);
    for (auto &x : v)
    {
      switch (kind)
      {
        case 0: x = gen(); break;
        case 1: x = ~(DataT)0; break;
        case 2: x = 0; break;
        default: x = (gen() & 1) ? ~(DataT)0 : (DataT)(gen() & 3); break; // runs of all-ones
      }
    }
    return v;
  }

  DataT RefAdd(std::vector<DataT> &r, const std::vector<DataT> &a, const std::vector<DataT> &b, DataT carry)
  {
    for (size_t i = 0; i < a.size(); ++i)
    {
      ULong128 s = (ULong128)a[i] + b[i] + carry;
      r[i] = (DataT)s;
      carry = (DataT)(s >> 64);
    }
    return carry;
  }

  DataT RefSub(std::vector<DataT> &r, const std::vector<DataT> &a, const std::vector<DataT> &b, DataT borrow)
  {
    for (size_t i = 0; i < a.size(); ++i)
    {
      ULong128 d = (ULong128)a[i] - b[i] - borrow;
      r[i] = (DataT)d;
      borrow = (DataT)((d >> 64) & 1);
    }
    return borrow;
  }

  // r += a * b, one limb at a time; returns the carry limb.
  DataT RefAddMul1(std::vector<DataT> &r, const std::vector<DataT> &a, DataT b)
  {
    DataT carry = 0;
    for (size_t j = 0; j < a.size(); ++j)
    {
      ULong128 p = (ULong128)a[j] * b + r[j] + carry;
      r[j] = (DataT)p;
      carry = (DataT)(p >> 64);
    }
    return carry;
  }

  std::vector<DataT> RefMul(const std::vector<DataT> &a, const std::vector<DataT> &b)
  {
    std::vector<DataT> r(a.size() + b.size(), 0);
    for (size_t i = 0; i < b.size(); ++i)
    {
      DataT carry = 0;
      for (size_t j = 0; j < a.size(); ++j)
      {
        ULong128 p = (ULong128)a[j] * b[i] + r[i + j] + carry;
        r[i + j] = (DataT)p;
        carry = (DataT)(p >> 64);
      }
      r[i + a.size()] = carry;
    }
    return r;
  }
}

REGISTER_TEST(LimbKernels, AddNSubNMatchReference)
{
  std::mt19937_64 gen(0xADD5B8ULL);
  for (SizeT n = 0; n <= 41; ++n)
    for (int ka = 0; ka < 4; ++ka)
      for (int kb = 0; kb < 4; ++kb)
        for (DataT cin = 0; cin <= 1; ++cin)
        {
          auto a = Pattern(n, ka, gen), b = Pattern(n, kb, gen);
          std::vector<DataT> ref(n), got(n);

          DataT rc = RefAdd(ref, a, b, cin);
          DataT gc = LimbKernel::AddN(got.data(), a.data(), b.data(), n, cin);
          ASSERT_TRUE(ref == got);
          ASSERT_EQ(rc, gc);

          DataT rb = RefSub(ref, a, b, cin);
          DataT gb = LimbKernel::SubN(got.data(), a.data(), b.data(), n, cin);
          ASSERT_TRUE(ref == got);
          ASSERT_EQ(rb, gb);

          // Exact aliasing: r == a.
          RefAdd(ref, a, b, cin);
          got = a;
          LimbKernel::AddN(got.data(), got.data(), b.data(), n, cin);
          ASSERT_TRUE(ref == got);
          RefSub(ref, a, b, cin);
          got = a;
          LimbKernel::SubN(got.data(), got.data(), b.data(), n, cin);
          ASSERT_TRUE(ref == got);
        }
}

REGISTER_TEST(LimbKernels, ExtendedAndInPlaceForms)
{
  std::mt19937_64 gen(0x1A9E57ULL);
  for (SizeT la = 0; la <= 21; ++la)
    for (SizeT lb = 0; lb <= 21; ++lb)
      for (int kind = 0; kind < 4; ++kind)
      {
        auto a = Pattern(la, kind, gen), b = Pattern(lb, (kind + 1) & 3, gen);
        SizeT mx = std::max(la, lb);

        // AddExt: r has two limbs of headroom; the first takes the carry.
        std::vector<DataT> pa = a, pb = b;
        pa.resize(mx + 2, 0);
        pb.resize(mx + 2, 0);
        std::vector<DataT> ref(mx + 2), got(mx + 2, 0xDEADBEEFULL);
        RefAdd(ref, pa, pb, 0);
        LimbKernel::AddExt(got.data(), mx + 2, a.data(), la, b.data(), lb);
        ASSERT_TRUE(ref == got);

        // AddInPlace / SubInPlace: dest is the longer operand plus headroom.
        if (la >= lb)
        {
          std::vector<DataT> dest = pa;
          DataT rc = RefAdd(ref, pa, pb, 0);
          DataT gc = LimbKernel::AddInPlace(dest.data(), mx + 2, b.data(), lb);
          ASSERT_TRUE(ref == dest);
          ASSERT_EQ(rc, gc);

          dest = pa;
          DataT rb = RefSub(ref, pa, pb, 0);
          DataT gb = LimbKernel::SubInPlace(dest.data(), mx + 2, b.data(), lb);
          ASSERT_TRUE(ref == dest);
          ASSERT_EQ(rb, gb);
        }
      }
}

REGISTER_TEST(LimbKernels, Mul1AddMul1MatchReference)
{
  std::mt19937_64 gen(0x4D554C31ULL);
  const DataT multipliers[] = {0, 1, 2, ~(DataT)0, (DataT)1 << 63, 0x9E3779B97F4A7C15ULL};
  for (SizeT n = 0; n <= 41; ++n)
    for (int ka = 0; ka < 4; ++ka)
      for (int kr = 0; kr < 4; ++kr)
        for (DataT m : multipliers)
        {
          auto a = Pattern(n, ka, gen), r0 = Pattern(n, kr, gen);

          std::vector<DataT> ref = r0, got = r0;
          DataT rc = RefAddMul1(ref, a, m);
          DataT gc = LimbKernel::AddMul1(got.data(), a.data(), n, m);
          ASSERT_TRUE(ref == got);
          ASSERT_EQ(rc, gc);

          // mul_1 == addmul_1 into zeros; also in place.
          std::vector<DataT> zero(n, 0);
          ref = zero;
          rc = RefAddMul1(ref, a, m);
          got.assign(n, 0x5555555555555555ULL);
          gc = LimbKernel::Mul1(got.data(), a.data(), n, m);
          ASSERT_TRUE(ref == got);
          ASSERT_EQ(rc, gc);
          got = a;
          gc = LimbKernel::Mul1(got.data(), got.data(), n, m);
          ASSERT_TRUE(ref == got);
          ASSERT_EQ(rc, gc);
        }
}

REGISTER_TEST(LimbKernels, BasecaseMultiplyAndSquareMatchReference)
{
  std::mt19937_64 gen(0xBA5ECA5EULL);
  for (SizeT la = 1; la <= 37; ++la)
    for (SizeT lb = 1; lb <= 37; lb += (la % 3) + 1)
      for (int kind = 0; kind < 4; ++kind)
      {
        auto a = Pattern(la, kind, gen), b = Pattern(lb, (kind * 3 + 1) & 3, gen);
        std::vector<DataT> ref = RefMul(a, b);
        std::vector<DataT> got(la + lb, 0xABABABABABABABABULL); // r need not be initialized
        LimbKernel::MulBasecase(got.data(), a.data(), la, b.data(), lb);
        ASSERT_TRUE(ref == got);
      }

  for (SizeT n = 1; n <= 70; ++n)
    for (int kind = 0; kind < 4; ++kind)
    {
      auto a = Pattern(n, kind, gen);
      std::vector<DataT> ref = RefMul(a, a);
      std::vector<DataT> got(2 * n, 0xABABABABABABABABULL);
      LimbKernel::SqrBasecase(got.data(), a.data(), n);
      ASSERT_TRUE(ref == got);
    }
}

REGISTER_TEST(LimbKernels, SubMul1MatchesReference)
{
  std::mt19937_64 gen(0x5B4D554CULL);
  const DataT multipliers[] = {0, 1, 2, ~(DataT)0, (DataT)1 << 63, 0x9E3779B97F4A7C15ULL};
  for (SizeT n = 0; n <= 41; ++n)
    for (int ka = 0; ka < 4; ++ka)
      for (int kr = 0; kr < 4; ++kr)
        for (DataT m : multipliers)
        {
          auto a = Pattern(n, ka, gen), r0 = Pattern(n, kr, gen);
          // Reference: r - a*m one limb at a time, borrow limb returned.
          std::vector<DataT> ref = r0;
          DataT borrow = 0;
          for (SizeT i = 0; i < n; ++i)
          {
            ULong128 p = (ULong128)a[i] * m + borrow;
            DataT low = (DataT)p;
            borrow = (DataT)(p >> 64);
            if (ref[i] < low)
              ++borrow;
            ref[i] -= low;
          }
          std::vector<DataT> got = r0;
          DataT gb = LimbKernel::SubMul1(got.data(), a.data(), n, m);
          ASSERT_TRUE(ref == got);
          ASSERT_EQ(borrow, gb);
        }
}

// GCC deletes an asm statement whose outputs are unused unless it is volatile,
// so a kernel called only for what it writes must still write it.
REGISTER_TEST(LimbKernels, IgnoredCarryStillWrites)
{
  std::mt19937_64 gen(0x16D0CAULL);
  for (SizeT n = 1; n <= 13; ++n)
  {
    const auto a = Pattern(n, 0, gen), b = Pattern(n, 0, gen);
    const DataT m = gen();
    std::vector<DataT> ref(n), got(n);

    RefAdd(ref, a, b, 0);
    LimbKernel::AddN(got.data(), a.data(), b.data(), n);
    ASSERT_TRUE(ref == got);

    RefSub(ref, a, b, 0);
    LimbKernel::SubN(got.data(), a.data(), b.data(), n);
    ASSERT_TRUE(ref == got);

    ref.assign(n, 0);
    RefAddMul1(ref, a, m);
    LimbKernel::Mul1(got.data(), a.data(), n, m);
    ASSERT_TRUE(ref == got);

    ref = got = b;
    RefAddMul1(ref, a, m);
    LimbKernel::AddMul1(got.data(), a.data(), n, m);
    ASSERT_TRUE(ref == got);

    LimbKernel::SubMul1(got.data(), a.data(), n, m);
    ASSERT_TRUE(b == got);
  }
}

REGISTER_TEST(LimbKernels, AddLsh1MatchesReference)
{
  std::mt19937_64 gen(0xADD15ULL);
  for (SizeT n = 1; n <= 41; ++n)
    for (int ka = 0; ka < 4; ++ka)
      for (int kb = 0; kb < 4; ++kb)
      {
        auto a = Pattern(n, ka, gen), b = Pattern(n, kb, gen);
        std::vector<DataT> ref = a;
        const DataT top = RefAddMul1(ref, b, 2);

        std::vector<DataT> got(n, 0x5555555555555555ULL);
        ASSERT_EQ(top, ToomKernel::AddLsh1N(got.data(), a.data(), b.data(), n));
        ASSERT_TRUE(ref == got);
        got = a;
        ASSERT_EQ(top, ToomKernel::AddLsh1N(got.data(), got.data(), b.data(), n));
        ASSERT_TRUE(ref == got);
        got = b;
        ASSERT_EQ(top, ToomKernel::AddLsh1N(got.data(), a.data(), got.data(), n));
        ASSERT_TRUE(ref == got);
      }
}

REGISTER_TEST(LimbKernels, DivExact3InvertsMultiplication)
{
  std::mt19937_64 gen(0xD173ULL);
  for (SizeT n = 1; n <= 41; ++n)
    for (int kind = 0; kind < 4; ++kind)
      for (int rep = 0; rep < 8; ++rep)
      {
        auto q = Pattern(n, kind, gen);
        q[n - 1] /= 4; // so that 3q fits in n limbs
        std::vector<DataT> r(n, 0);
        ASSERT_EQ((DataT)0, RefAddMul1(r, q, 3));
        ToomKernel::DivExact3(r.data(), n);
        ASSERT_TRUE(q == r);
      }
}

REGISTER_TEST(LimbKernels, ShiftsMatchReference)
{
  std::mt19937_64 gen(0x5A1F7ULL);
  for (SizeT n = 1; n <= 23; ++n)
    for (int kind = 0; kind < 4; ++kind)
      for (unsigned count : {1u, 7u, 31u, 32u, 33u, 63u})
      {
        auto a = Pattern(n, kind, gen);
        std::vector<DataT> ref(n), got(n);
        // Left: limb i takes its own bits shifted up and the limb below's top bits.
        for (SizeT i = 0; i < n; ++i)
          ref[i] = (a[i] << count) | (i > 0 ? a[i - 1] >> (64 - count) : 0);
        DataT out = LimbKernel::Lshift(got.data(), a.data(), n, count);
        ASSERT_TRUE(ref == got);
        ASSERT_EQ(out, (DataT)(a[n - 1] >> (64 - count)));
        got = a; // in place
        LimbKernel::Lshift(got.data(), got.data(), n, count);
        ASSERT_TRUE(ref == got);

        for (SizeT i = 0; i < n; ++i)
          ref[i] = (a[i] >> count) | (i + 1 < n ? a[i + 1] << (64 - count) : 0);
        out = LimbKernel::Rshift(got.data(), a.data(), n, count);
        ASSERT_TRUE(ref == got);
        ASSERT_EQ(out, (DataT)(a[0] << (64 - count)));
        got = a;
        LimbKernel::Rshift(got.data(), got.data(), n, count);
        ASSERT_TRUE(ref == got);
      }
}


#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "biginteger/BigInteger.h"
#include "biginteger/common/Parser.h"
#include "biginteger/ops/Comparison.h"
#include "biginteger/algorithms/multiplication/ClassicMultiplication.h"
#include "biginteger/algorithms/multiplication/KaratsubaMultiplication.h"
#include "biginteger/algorithms/multiplication/Toom5Multiplication.h"
#include "biginteger/algorithms/multiplication/NTTMultiplication.h"
#include "biginteger/algorithms/multiplication/ClassicSquare.h"
#include "biginteger/algorithms/multiplication/KaratsubaSquare.h"
#include "biginteger/algorithms/multiplication/NTTSquare.h"
#include "biginteger/algorithms/Squaring.h"
#include "biginteger/algorithms/Multiplication.h"
#include "biginteger/algorithms/multiplication/NTTMultiplicationAvx2.h"

using namespace BigMath;
using namespace std;

static string RandomDigits(int digits, mt19937 &gen)
{
  uniform_int_distribution<int> first(1, 9);
  uniform_int_distribution<int> rest(0, 9);
  string value;
  value.reserve(digits);
  value.push_back((char)('0' + first(gen)));
  for (int i = 1; i < digits; ++i)
    value.push_back((char)('0' + rest(gen)));
  return value;
}

static bool CheckSize(int digits)
{
  mt19937 gen(42 + digits);
  BigInteger a = Parse(RandomDigits(digits, gen).c_str());
  BigInteger b = Parse(RandomDigits(digits, gen).c_str());
  const vector<DataT> &av = a.GetInteger();
  const vector<DataT> &bv = b.GetInteger();

  vector<DataT> classic = ClassicMultiplication::Multiply(av, bv, BigInteger::Base());
  vector<DataT> kara = KaratsubaMultiplication::Multiply(av, bv, BigInteger::Base());
  vector<DataT> toom5 = Toom5Multiplication::Multiply(av, bv, BigInteger::Base());
  vector<DataT> ntt = NTTMultiplication::Multiply(av, bv, BigInteger::Base());
  bool okPrepared = true;
  if (av.size() + bv.size() >= 512)
  {
    auto prepared = NTTMultiplication::PrepareOperand(av, (SizeT)bv.size(), BigInteger::Base());
    vector<DataT> preparedProduct = NTTMultiplication::Multiply(prepared, bv);
    okPrepared = Compare(classic, preparedProduct) == 0;
  }
  bool okKara = Compare(classic, kara) == 0;
  bool okToom5 = Compare(classic, toom5) == 0;
  bool okNtt = Compare(classic, ntt) == 0;

  // Squaring vs Multiply(a,a) cross-check (uses `a` only).
  vector<DataT> aa_mul = ClassicMultiplication::Multiply(av, av, BigInteger::Base());
  vector<DataT> aa_csq = ClassicSquare::Square(av, BigInteger::Base());
  vector<DataT> aa_ksq = KaratsubaSquare::Square(av, BigInteger::Base());
  vector<DataT> aa_nsq = NTTSquare::Square(av, BigInteger::Base());
  vector<DataT> aa_dsp = Square(av, BigInteger::Base());
  bool okCsq = Compare(aa_mul, aa_csq) == 0;
  bool okKsq = Compare(aa_mul, aa_ksq) == 0;
  bool okNsq = Compare(aa_mul, aa_nsq) == 0;
  bool okDsq = Compare(aa_mul, aa_dsp) == 0;

  cout << digits
       << " digits: kara=" << okKara
       << " toom5=" << okToom5
       << " ntt=" << okNtt
       << " pntt=" << okPrepared
       << " csq=" << okCsq
       << " ksq=" << okKsq
       << " nsq=" << okNsq
       << " dsq=" << okDsq
       << " limbs=" << av.size()
       << endl;

  return okKara && okToom5 && okNtt && okPrepared && okCsq && okKsq && okNsq && okDsq;
}

static bool CheckVectors(vector<DataT> const &a, vector<DataT> const &b, const char *label)
{
  vector<DataT> classic = ClassicMultiplication::Multiply(a, b, BigInteger::Base());
  vector<DataT> kara = KaratsubaMultiplication::Multiply(a, b, BigInteger::Base());
  vector<DataT> toom5 = Toom5Multiplication::Multiply(a, b, BigInteger::Base());
  vector<DataT> ntt = NTTMultiplication::Multiply(a, b, BigInteger::Base());
  bool okPrepared = true;
  if (a.size() + b.size() >= 512)
  {
    auto prepared = NTTMultiplication::PrepareOperand(a, (SizeT)b.size(), BigInteger::Base());
    vector<DataT> preparedProduct = NTTMultiplication::Multiply(prepared, b);
    okPrepared = Compare(classic, preparedProduct) == 0;
  }
  bool okKara = Compare(classic, kara) == 0;
  bool okToom5 = Compare(classic, toom5) == 0;
  bool okNtt = Compare(classic, ntt) == 0;

  cout << label
       << ": kara=" << okKara
       << " toom5=" << okToom5
       << " ntt=" << okNtt
       << " pntt=" << okPrepared
       << " limbs=" << a.size() << "x" << b.size()
       << endl;

  return okKara && okToom5 && okNtt && okPrepared;
}

#if BIGMATH_AVX2_NTT_ACTIVE
// The AVX2/FMA floating-point transform against a reference: classic
// schoolbook up to moderate sizes, the integer NTT beyond.
static vector<DataT> Reference(vector<DataT> const &a, vector<DataT> const &b)
{
  if (a.size() * b.size() <= 4000000ULL)
    return ClassicMultiplication::Multiply(a, b, Base2_64);
  return NTTMultiplication::Multiply(a, b, Base2_64);
}

static vector<DataT> Limbs(size_t n, mt19937_64 &gen, int kind)
{
  vector<DataT> v(n);
  for (auto &x : v)
    x = kind == 1 ? ~0ULL : gen();
  if (kind == 2)
    for (size_t i = 0; i < n; i += 3) v[i] = 0;
  if (v.back() == 0) v.back() = 1;
  return v;
}

static bool CheckAvx2Pair(size_t la, size_t lb, int kind, mt19937_64 &gen)
{
  vector<DataT> a = Limbs(la, gen, kind), b = Limbs(lb, gen, kind);
  vector<DataT> want = Reference(a, b);
  bool ok = Compare(want, NTTMultiplicationAvx2::Multiply(a, b)) == 0 &&
            Compare(want, NTTMultiplicationAvx2::Multiply(b, a)) == 0;
  vector<DataT> sq = Reference(a, a);
  ok = ok && Compare(sq, NTTMultiplicationAvx2::Square(a)) == 0;
  ok = ok && Compare(sq, NTTMultiplicationAvx2::Multiply(a, a)) == 0;
  // Through the dispatcher.
  ok = ok && Compare(want, Multiply(a, b, Base2_64)) == 0;
  ok = ok && Compare(sq, Square(a, Base2_64)) == 0;
  if (!ok)
    cout << "avx2 ntt FAILED " << la << "x" << lb << " kind=" << kind << endl;
  return ok;
}

static bool CheckAvx2()
{
  mt19937_64 gen(2026);
  // Odd sizes, transform and piece boundaries (powers of two and 7/8 of them
  // in limbs), lopsided shapes.
  const size_t sizes[] = {1, 2, 3, 4, 5, 7, 15, 16, 17, 31, 33, 63, 64, 65, 79, 80, 81, 127, 128, 129,
                          199, 200, 201, 255, 256, 257, 447, 448, 449, 511, 512, 513, 895, 896, 1000,
                          1023, 1024, 1025, 1792, 2047, 2048, 2049, 3001, 4095, 4096, 4097};
  bool ok = true;
  size_t count = 0;
  for (int kind = 0; kind < 3; ++kind)
    for (size_t la : sizes)
      for (size_t lb : sizes)
      {
        if (lb > la || (kind != 0 && (la * lb) % 5 != 0 && la != lb)) continue;
        ok = CheckAvx2Pair(la, lb, kind, gen) && ok;
        ++count;
      }
  // Larger and lopsided shapes, serial and threaded.
  const size_t big[][2] = {{8192, 8192}, {8193, 4000}, {20000, 81}, {30000, 200}, {65536, 65536},
                           {70001, 35000}, {131072, 131071}, {300000, 1000}};
  for (int threaded = 0; threaded < 2; ++threaded)
  {
    NTTMultiplicationAvx2::SetThreadedFrom(threaded ? 64 : ~size_t(0));
    for (auto &s : big)
      for (int kind = 0; kind < 2; ++kind, ++count)
        ok = CheckAvx2Pair(s[0], s[1], kind, gen) && ok;
    if (threaded)
      for (size_t la : {64, 100, 257, 1000, 1025, 4096, 5000})
        for (size_t lb : {17, 64, 100, 999, 4096})
          if (lb <= la) { ok = CheckAvx2Pair(la, lb, 1, gen) && CheckAvx2Pair(la, lb, 0, gen) && ok; count += 2; }
  }
  NTTMultiplicationAvx2::SetThreadedFrom(0);
  cout << "avx2 ntt: " << count << " shapes " << (ok ? "ok" : "FAILED") << endl;
  return ok;
}
#endif

int main()
{
  int sizes[] = {1, 2, 9, 10, 50, 100, 1000, 10000, 100000};
  bool ok = true;
  for (int digits : sizes)
    ok = CheckSize(digits) && ok;
  ok = CheckVectors(vector<DataT>(257, 0xFFFFFFFFULL),
                    vector<DataT>(257, 0xFFFFFFFFULL),
                    "max-carry-257") &&
       ok;
  ok = CheckVectors(vector<DataT>(513, 0xFFFFFFFFULL),
                    vector<DataT>(17, 0xFFFFFFFFULL),
                    "unbalanced-max-carry") &&
       ok;
#if BIGMATH_AVX2_NTT_ACTIVE
  ok = CheckAvx2() && ok;
#endif
  return ok ? 0 : 1;
}

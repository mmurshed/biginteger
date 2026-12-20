// Parsing + formatting. Round-trips across linear and divide-conquer thresholds
// (DecimalDcThreshold = 8192 for parse, ToStringDcThreshold = 2048 for format).

#include "unit_test_framework.h"

#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "biginteger/BigInteger.h"
#include "biginteger/common/Builder.h"
#include "biginteger/common/DecimalConversionScope.h"
#include "biginteger/common/Parser.h"
#include "biginteger/ops/Comparison.h"
#include "biginteger/ops/IO.h"

using namespace BigMath;

static std::string RandomDigits(int digits, std::mt19937 &gen)
{
  std::uniform_int_distribution<int> first(1, 9);
  std::uniform_int_distribution<int> rest(0, 9);
  std::string v;
  v.reserve(digits);
  v.push_back((char)('0' + first(gen)));
  for (int i = 1; i < digits; ++i)
    v.push_back((char)('0' + rest(gen)));
  return v;
}

// ─── parallel ToString fan-out band (≥ BIGMATH_TOSTR_PARALLEL_THRESHOLD) ────

// Byte equality of the round trip is the oracle — any offset-math error in
// the parallel subtree fan-out corrupts the string. All-9s exercises the
// carry boundary in every subtree; a power of 10 exercises the IsZero/padTo
// zero-fill paths.
static void CheckRoundTrip(std::string const &s)
{
  BigInteger v = Parse(s.c_str());
  ASSERT_EQ(ToString(v), s);
}

REGISTER_TEST(ToStringParallel, RandomLarge)
{
  std::mt19937 gen(0x7051);
  CheckRoundTrip(RandomDigits(250000, gen));
}

REGISTER_TEST(ToStringParallel, AllNines)
{
  CheckRoundTrip(std::string(150000, '9'));
}

REGISTER_TEST(ToStringParallel, PowerOfTen)
{
  CheckRoundTrip("1" + std::string(150000, '0'));
}

REGISTER_TEST(DecimalConversion, ScratchScopeIsLocalAndRestoresNestedCalls)
{
  using detail::DecimalConversionScope;
  ASSERT_FALSE(DecimalConversionScope::Active());
  {
    DecimalConversionScope outer;
    CheckRoundTrip(std::string(150000, '9'));
    ASSERT_TRUE(DecimalConversionScope::Active());
#if BIGMATH_USE_THREADS
    bool otherActive = true;
    std::thread other([&] { otherActive = DecimalConversionScope::Active(); });
    other.join();
    ASSERT_FALSE(otherActive);
#endif
  }
  ASSERT_FALSE(DecimalConversionScope::Active());
}

// ─── parse basics ────────────────────────────────────────────────────────────

REGISTER_TEST(Parse, EmptyAndNullSafe)
{
  BigInteger e = Parse("");
  ASSERT_TRUE(e.Zero());
  BigInteger n = Parse(nullptr);
  ASSERT_TRUE(n.Zero());
}

REGISTER_TEST(Parse, JustZero)
{
  BigInteger x = Parse("0");
  ASSERT_TRUE(x.Zero());
  ASSERT_FALSE(x.IsNegative());
}

REGISTER_TEST(Parse, LeadingPlus)
{
  BigInteger x = Parse("+12345");
  ASSERT_FALSE(x.IsNegative());
  ASSERT_EQ(ToString(x), "12345");
}

REGISTER_TEST(Parse, LeadingMinus)
{
  BigInteger x = Parse("-12345");
  ASSERT_TRUE(x.IsNegative());
  ASSERT_EQ(ToString(x), "-12345");
}

REGISTER_TEST(Parse, LeadingZeros)
{
  BigInteger x = Parse("000000000042");
  ASSERT_EQ(ToString(x), "42");
}

REGISTER_TEST(Parse, AllZeros)
{
  BigInteger x = Parse("0000000");
  ASSERT_TRUE(x.Zero());
  ASSERT_FALSE(x.IsNegative());
}

REGISTER_TEST(Parse, NegativeZeroNormalized)
{
  BigInteger x = Parse("-0");
  ASSERT_TRUE(x.Zero());
  ASSERT_FALSE(x.IsNegative());
}

REGISTER_TEST(Parse, StopsAtNonDigit)
{
  Int processed = 0;
  BigInteger x = Parse("123abc", &processed);
  ASSERT_EQ(ToString(x), "123");
  ASSERT_EQ(processed, 3);
}

REGISTER_TEST(Parse, StopsAtNonDigitWithSign)
{
  Int processed = 0;
  BigInteger x = Parse("-7xyz", &processed);
  ASSERT_EQ(ToString(x), "-7");
  ASSERT_EQ(processed, 2);
}

REGISTER_TEST(Parse, EighteenDigitChunkBoundary)
{
  // ParseUnsignedLinear groups by 10^18. Exercise lengths around 18.
  for (int digits : {17, 18, 19, 36, 37}) {
    std::string s(digits, '9');
    BigInteger x = Parse(s.c_str());
    ASSERT_EQ(ToString(x), s);
  }
}

// ─── ToString basics ─────────────────────────────────────────────────────────

REGISTER_TEST(ToString, ZeroIsZero)
{
  BigInteger z;
  ASSERT_EQ(ToString(z), "0");
}

REGISTER_TEST(ToString, PadDoesNotApplyOnPublicApi)
{
  BigInteger x = BigIntegerBuilder::From("42");
  ASSERT_EQ(ToString(x), "42");
}

REGISTER_TEST(ToString, NegativeFormatted)
{
  BigInteger x = BigIntegerBuilder::From("-99");
  ASSERT_EQ(ToString(x), "-99");
}

REGISTER_TEST(ToString, ScalarAndPaddedLimbRange)
{
  const BigInteger scalar = Parse("-18446744073709551615");
  ASSERT_EQ(ToString(scalar), "-18446744073709551615");

  const std::vector<DataT> limbs{91, 42, 0, 0, 93};
  ASSERT_EQ(ToString(limbs, 1, 3, true), "-42");
  ASSERT_EQ(ToString(limbs, 2, 3, true), "0");
  ASSERT_EQ(ToString(std::vector<DataT>{}, true), "0");
}

REGISTER_TEST(ToString, ScaledRemainderBoundaries)
{
  // Include chunk boundaries in both limb layouts as well as the
  // transitions between standalone formatting and recursive leaves.
  for (const auto digits : {224, 225, 227, 228, 229, 455, 456, 457, 950, 969,
                            1000, 1023, 1024, 1025, 1220, 1232, 1233, 2048, 10000})
  {
    const std::string nines(digits, '9');
    const std::string power = "1" + std::string(digits, '0');
    const std::string after = "1" + std::string(digits - 1, '0') + "1";
    CheckRoundTrip(nines);
    CheckRoundTrip(power);
    CheckRoundTrip("-" + after);
  }

  // A nonzero low chunk can sit after an entire padded field of zeros.
  CheckRoundTrip("123456789" + std::string(2499, '0') + "42");
}

// ─── round-trip across thresholds ────────────────────────────────────────────

static void RoundTripDigits(int digits, uint32_t seed)
{
  std::mt19937 gen(seed);
  std::string s = RandomDigits(digits, gen);
  BigInteger a = Parse(s.c_str());
  ASSERT_EQ(ToString(a), s);
}

REGISTER_TEST(RoundTrip, Small_1)         { RoundTripDigits(1,     0x1); }
REGISTER_TEST(RoundTrip, Small_18)        { RoundTripDigits(18,    0x2); }
REGISTER_TEST(RoundTrip, Small_100)       { RoundTripDigits(100,   0x3); }

// Below format DC threshold (2048).
REGISTER_TEST(RoundTrip, Mid_1000)        { RoundTripDigits(1000,  0x4); }
// Crosses format DC threshold (2048) but below parse DC threshold (8192).
REGISTER_TEST(RoundTrip, AboveFormatDc_3000)  { RoundTripDigits(3000,  0x5); }
// Just below parse DC threshold.
REGISTER_TEST(RoundTrip, NearParseDc_8000)    { RoundTripDigits(8000,  0x6); }
// Above parse DC threshold (8192).
REGISTER_TEST(RoundTrip, AboveParseDc_12000)  { RoundTripDigits(12000, 0x7); }
// Substantially above both.
REGISTER_TEST(RoundTrip, Large_25000)         { RoundTripDigits(25000, 0x8); }

// ─── ostream / istream ───────────────────────────────────────────────────────

REGISTER_TEST(IO, OstreamMatchesToString)
{
  BigInteger x = BigIntegerBuilder::From("-12345678901234567890");
  std::ostringstream os;
  os << x;
  ASSERT_EQ(os.str(), ToString(x));
}

REGISTER_TEST(IO, IstreamRoundTrip)
{
  BigInteger original = BigIntegerBuilder::From("99887766554433221100");
  std::ostringstream os;
  os << original;
  std::istringstream is(os.str());
  BigInteger parsed;
  is >> parsed;
  ASSERT_EQ(parsed, original);
}

// ─── Pow10 sanity ────────────────────────────────────────────────────────────

REGISTER_TEST(Pow10, SmallPowers)
{
  // Pow10 returns a base-2^32 limb vector; round-trip via ToString.
  ASSERT_EQ(ToString(Pow10(0)),  "1");
  ASSERT_EQ(ToString(Pow10(1)),  "10");
  ASSERT_EQ(ToString(Pow10(18)), "1000000000000000000");
  ASSERT_EQ(ToString(Pow10(19)), "10000000000000000000");
}

REGISTER_TEST(Pow10, LargePowerMatchesString)
{
  // 10^100 has 101 chars: '1' followed by 100 zeros.
  std::string expected = "1" + std::string(100, '0');
  ASSERT_EQ(ToString(Pow10(100)), expected);

  std::string expected1000 = "1" + std::string(1000, '0');
  ASSERT_EQ(ToString(Pow10(1000)), expected1000);
}

// ─── linear leaf against a digit-at-a-time reference ─────────────────────────

static void CheckLinearParse(std::string const &digits)
{
  std::vector<DataT> expected{0};
  for (char c : digits)
  {
    ULong128 carry = (ULong128)(c - '0');
    for (auto &limb : expected)
    {
      carry += (ULong128)limb * 10;
      limb = (DataT)(carry & LimbMask);
      carry >>= LimbBits;
    }
    if (carry != 0)
      expected.push_back((DataT)carry);
  }
  // The range may start anywhere in the buffer and is followed by other text.
  const std::string buffer = "xyz" + digits + "/:";
  auto actual = ParseUnsignedLinear(buffer.c_str(), 3, (Int)digits.size() + 2);
  while (actual.size() > 1 && actual.back() == 0)
    actual.pop_back();
  ASSERT_TRUE(actual == expected);
}

REGISTER_TEST(ParseLinear, MatchesReference)
{
  std::mt19937 gen(20261220);
  std::vector<int> lengths;
  for (int n = 1; n <= 120; ++n)
    lengths.push_back(n);
  for (int n : {379, 380, 381, 1000, 2047, 2048, 2049})
    lengths.push_back(n);
  for (int n : lengths)
  {
    CheckLinearParse(RandomDigits(n, gen));
    CheckLinearParse(std::string(n, '9'));
    CheckLinearParse(std::string(n, '0'));
    CheckLinearParse("1" + std::string(n - 1, '0'));
    CheckLinearParse(std::string(n - 1, '0') + "7");
  }
}

// B^k - 1 and B^k sit on either side of a change in limb count.
REGISTER_TEST(ParseLinear, LimbBoundaryNeighbors)
{
  for (int k = 1; k <= 12; ++k)
  {
    std::vector<DataT> ones((SizeT)k, LimbMask), power((SizeT)k + 1, 0);
    power.back() = 1;
    CheckLinearParse(ToString(ones));
    CheckLinearParse(ToString(power));
  }
}

// Parse combines halves as high * (10^d / B^k) at limb offset k = d/64, which
// relies on 10^d having at least 64k trailing zero bits. Split points on and
// beside the 64-digit and divide-and-conquer boundaries, with carries running
// into the low half and zero-filled low halves.
REGISTER_TEST(ParseCombine, LowZeroBoundaries)
{
  std::mt19937 gen(0x10C0);
  for (int low : {63, 64, 65, 127, 128, 129, 8191, 8192, 8193, 8256, 9000})
    for (int high : {1, 2, 64, 1000})
    {
      const int digits = low + high;
      CheckRoundTrip(RandomDigits(digits, gen));
      CheckRoundTrip(std::string(digits, '9'));
      CheckRoundTrip("1" + std::string(digits - 1, '0'));
      std::string tail = RandomDigits(digits, gen);
      tail.replace(digits - std::min(digits, low), std::min(digits, low), std::string(std::min(digits, low), '0'));
      tail[0] = '7'; // keep the canonical leading digit
      CheckRoundTrip(tail);
    }
}

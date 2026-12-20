// BigMath against GMP on selected shapes, one process per sample set.
//
//   single_thread_bench [--seed N] [--budget MS] [--no-gmp] [--no-check]
//                       [--order-prefix CASE]... CASE...
//
// CASE is op:SIZE[xSIZE]. Sizes are decimal digits, or limbs with a trailing
// `l` (mul:520lx520l). Ops: add sub mul sqr divq divqr divexact parse tostr.
//
// GMP generates the operands, so a case starts without BigMath having cached
// any table or work buffer. The first call is timed separately from the warm
// ones. Every result is compared with GMP's outside the timed region.
// --order-prefix runs a case first without reporting it, to measure how
// earlier work in the process changes later cases.
//
// One CSV row per case on stdout. tests/performance/paired_bench.py alternates
// two builds of this program and summarizes the paired ratios.
#include <gmp.h>
#include "biginteger/algorithms/multiplication/NTTMultiplicationCrt.h"
#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
// windows.h must come before psapi.h.
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include "biginteger/BigInteger.h"
#include "biginteger/common/Parser.h"
#include "biginteger/ops/Operations.h"

using namespace BigMath;

namespace
{
  using Clock = std::chrono::steady_clock;

  struct Size
  {
    unsigned long value = 0;
    bool limbs = false;
  };

  struct Case
  {
    std::string text, op;
    Size a, b;
  };

  Size ParseSize(const std::string &s)
  {
    Size r;
    char *end = nullptr;
    r.value = std::strtoul(s.c_str(), &end, 10);
    r.limbs = *end == 'l';
    if (r.value == 0 || (*end != 0 && !(r.limbs && end[1] == 0)))
      throw std::invalid_argument("bad size: " + s);
    return r;
  }

  Case ParseCase(const std::string &s)
  {
    Case c;
    c.text = s;
    const auto colon = s.find(':');
    if (colon == std::string::npos)
      throw std::invalid_argument("bad case: " + s);
    c.op = s.substr(0, colon);
    const std::string sizes = s.substr(colon + 1);
    const auto x = sizes.find('x');
    c.a = ParseSize(sizes.substr(0, x));
    c.b = x == std::string::npos ? c.a : ParseSize(sizes.substr(x + 1));
    return c;
  }

  // FNV-1a, so operands do not depend on the standard library.
  unsigned long CaseSeed(const std::string &text, unsigned long seed)
  {
    unsigned long h = 1469598103934665603UL ^ seed;
    for (unsigned char ch : text)
      h = (h ^ ch) * 1099511628211UL;
    return h;
  }

  // Uniform with exactly the requested decimal or limb length.
  void Generate(mpz_t out, gmp_randstate_t state, Size size)
  {
    mpz_t low, span;
    mpz_inits(low, span, nullptr);
    if (size.limbs)
    {
      mpz_setbit(low, 64 * (size.value - 1));
      mpz_setbit(span, 64 * size.value);
    }
    else
    {
      mpz_ui_pow_ui(low, 10, size.value - 1);
      mpz_mul_ui(span, low, 10);
    }
    mpz_sub(span, span, low);
    mpz_urandomm(out, state, span);
    mpz_add(out, out, low);
    mpz_clears(low, span, nullptr);
  }

  BigInteger FromGmp(const mpz_t z)
  {
    constexpr size_t bytes = sizeof(DataT) * LimbBits / 64;
    std::vector<DataT> limbs((mpz_sizeinbase(z, 2) + LimbBits - 1) / LimbBits, 0);
    if constexpr (LimbBits == 64)
      mpz_export(limbs.data(), nullptr, -1, bytes, 0, 0, z);
    else
    {
      std::vector<unsigned> narrow(limbs.size(), 0);
      mpz_export(narrow.data(), nullptr, -1, 4, 0, 0, z);
      std::copy(narrow.begin(), narrow.end(), limbs.begin());
    }
    return BigInteger(std::move(limbs), false);
  }

  void Verify(const BigInteger &got, const mpz_t want, const std::string &what)
  {
    const BigInteger expected = FromGmp(want);
    const auto x = got.Limbs(), y = expected.Limbs();
    const bool zero = x.empty() || (x.size() == 1 && x[0] == 0);
    const bool negative = !zero && got.IsNegative();
    if (x.size() != y.size() || !std::equal(x.begin(), x.end(), y.begin()) || negative != (mpz_sgn(want) < 0))
    {
      std::fprintf(stderr, "MISMATCH against GMP: %s\n", what.c_str());
      std::exit(1);
    }
  }

  struct Timing
  {
    double first = 0, best = 0, median = 0;
    int samples = 0;
  };

  double Elapsed(Clock::time_point t0)
  {
    return std::chrono::duration<double, std::nano>(Clock::now() - t0).count();
  }

  // Nanoseconds per call. Short operations are batched to 50 us per sample so
  // the clock's resolution does not matter.
  template <class F>
  Timing Measure(F &&f, double budgetNs)
  {
    Timing t;
    auto t0 = Clock::now();
    f();
    t.first = Elapsed(t0);
    long batch = 1;
    for (;;)
    {
      t0 = Clock::now();
      for (long i = 0; i < batch; ++i)
        f();
      if (Elapsed(t0) >= 50e3 || batch >= (1L << 24))
        break;
      batch *= 2;
    }
    std::vector<double> samples;
    const auto start = Clock::now();
    while (samples.size() < 5 || (Elapsed(start) < budgetNs && samples.size() < 2000))
    {
      t0 = Clock::now();
      for (long i = 0; i < batch; ++i)
        f();
      samples.push_back(Elapsed(t0) / (double)batch);
    }
    std::sort(samples.begin(), samples.end());
    t.best = samples.front();
    t.median = samples[samples.size() / 2];
    t.samples = (int)samples.size();
    return t;
  }

  double PeakRssMiB()
  {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS counters{};
    if (!GetProcessMemoryInfo(GetCurrentProcess(), &counters, sizeof counters))
      return 0;
    return (double)counters.PeakWorkingSetSize / (1024.0 * 1024.0);
#else
    rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
    return (double)usage.ru_maxrss / (1024.0 * 1024.0);
#else
    return (double)usage.ru_maxrss / 1024.0;
#endif
#endif
  }

  volatile unsigned long long sink;

  struct Options
  {
    unsigned long seed = 1;
    double budget = 60e6;
    bool gmp = true, check = true;
  };

  void Run(const Case &c, const Options &opt, bool report)
  {
    gmp_randstate_t state;
    gmp_randinit_mt(state);
    gmp_randseed_ui(state, CaseSeed(c.text, opt.seed));
    mpz_t a, b, r, s;
    mpz_inits(a, b, r, s, nullptr);
    Generate(a, state, c.a);
    Generate(b, state, c.b);
    Timing bm, gm;
    double rss = 0;
    const double budget = report ? opt.budget : 0;

    const auto binary = [&](auto &&ours, auto &&theirs) {
      const BigInteger x = FromGmp(a), y = FromGmp(b);
      BigInteger z;
      bm = Measure([&] { z = ours(x, y); sink = z.Limbs()[0]; }, budget);
      rss = PeakRssMiB();
      if (opt.gmp && report)
        gm = Measure([&] { theirs(); sink = mpz_getlimbn(r, 0); }, budget);
      if (opt.check)
      {
        theirs();
        Verify(z, r, c.text);
      }
    };

    if (c.op == "add")
      binary([](auto &x, auto &y) { return x + y; }, [&] { mpz_add(r, a, b); });
    else if (c.op == "sub")
      binary([](auto &x, auto &y) { return x - y; }, [&] { mpz_sub(r, a, b); });
    else if (c.op == "mul")
      binary([](auto &x, auto &y) { return x * y; }, [&] { mpz_mul(r, a, b); });
    else if (c.op == "sqr")
      binary([](auto &x, auto &) { return x * x; }, [&] { mpz_mul(r, a, a); });
    else if (c.op == "divq")
      binary([](auto &x, auto &y) { return x / y; }, [&] { mpz_tdiv_q(r, a, b); });
    else if (c.op == "divqr")
    {
      const BigInteger x = FromGmp(a), y = FromGmp(b);
      std::pair<BigInteger, BigInteger> z;
      bm = Measure([&] { z = DivideAndRemainder(x, y); sink = z.first.Limbs()[0]; }, budget);
      rss = PeakRssMiB();
      if (opt.gmp && report)
        gm = Measure([&] { mpz_tdiv_qr(r, s, a, b); sink = mpz_getlimbn(r, 0); }, budget);
      if (opt.check)
      {
        mpz_tdiv_qr(r, s, a, b);
        Verify(z.first, r, c.text);
        Verify(z.second, s, c.text);
      }
    }
    else if (c.op == "divexact")
    {
      // divexact:QxD divides a·b by b: Q is the quotient's length, D the divisor's.
      mpz_mul(s, a, b);
      const BigInteger x = FromGmp(s), y = FromGmp(b);
      BigInteger z;
      bm = Measure([&] { z = DivideExact(x, y); sink = z.Limbs()[0]; }, budget);
      rss = PeakRssMiB();
      if (opt.gmp && report)
        gm = Measure([&] { mpz_divexact(r, s, b); sink = mpz_getlimbn(r, 0); }, budget);
      if (opt.check)
        Verify(z, a, c.text);
    }
    else if (c.op == "parse")
    {
      char *raw = mpz_get_str(nullptr, 10, a);
      const std::string text(raw);
      std::free(raw);
      BigInteger z;
      bm = Measure([&] { BigInteger v = Parse(text.c_str()); sink = v.Limbs()[0]; }, budget);
      rss = PeakRssMiB();
      if (opt.gmp && report)
        gm = Measure([&] { mpz_t v; mpz_init_set_str(v, text.c_str(), 10); sink = mpz_getlimbn(v, 0); mpz_clear(v); },
                     budget);
      if (opt.check)
        Verify(Parse(text.c_str()), a, c.text);
    }
    else if (c.op == "tostr")
    {
      const BigInteger x = FromGmp(a);
      std::string z;
      bm = Measure([&] { z = ToString(x); sink = (unsigned char)z[0]; }, budget);
      rss = PeakRssMiB();
      if (opt.gmp && report)
        gm = Measure([&] { char *v = mpz_get_str(nullptr, 10, a); sink = (unsigned char)v[0]; std::free(v); }, budget);
      if (opt.check)
      {
        char *raw = mpz_get_str(nullptr, 10, a);
        if (z != raw)
        {
          std::fprintf(stderr, "MISMATCH against GMP: %s\n", c.text.c_str());
          std::exit(1);
        }
        std::free(raw);
      }
    }
    else
      throw std::invalid_argument("unknown op: " + c.op);

    if (report)
    {
      std::printf("%s,%lu,%.1f,%.2f,%.2f,%.1f,%.2f,%.2f,%d,%.1f\n", c.text.c_str(), opt.seed, bm.first, bm.best,
                  bm.median, gm.first, gm.best, gm.median, bm.samples, rss);
      std::fflush(stdout);
    }
    mpz_clears(a, b, r, s, nullptr);
    gmp_randclear(state);
  }
}

int main(int argc, char **argv)
{
  try
  {
    Options opt;
    std::vector<Case> prefix, cases;
    for (int i = 1; i < argc; ++i)
    {
      const std::string arg = argv[i];
      const auto value = [&] {
        if (++i == argc)
          throw std::invalid_argument(arg + " needs a value");
        return std::string(argv[i]);
      };
      if (arg == "--seed")
        opt.seed = std::stoul(value());
      else if (arg == "--budget")
        opt.budget = std::stod(value()) * 1e6;
      else if (arg == "--no-gmp")
        opt.gmp = false;
      else if (arg == "--no-check")
        opt.check = false;
      else if (arg == "--order-prefix")
        prefix.push_back(ParseCase(value()));
      else
        cases.push_back(ParseCase(arg));
    }
    std::printf("case,seed,first_ns,best_ns,median_ns,gmp_first_ns,gmp_best_ns,gmp_median_ns,samples,peak_rss_mib\n");
    for (const auto &c : prefix)
      Run(c, opt, false);
    for (const auto &c : cases)
    {
#if BIGMATH_NTT_DIAGNOSTICS
      BigMath::NttCrt::Diag() = {};
#endif
      Run(c, opt, true);
#if BIGMATH_NTT_DIAGNOSTICS
      const auto &d = BigMath::NttCrt::Diag();
      std::fprintf(stderr, "diag,%s,planeAllocations=%ld,planeBytes=%llu,full=%ld,truncated=%ld,serialTruncated=%ld",
                   c.text.c_str(), d.planeAllocations, d.planeBytes, d.fullTransforms,
                   d.truncatedTransforms, d.serialTruncated);
      for (int k = 0; k < 40; ++k)
        if (d.lengthLog2[k])
          std::fprintf(stderr, ",2^%d=%ld", k - 1, d.lengthLog2[k]);
      std::fprintf(stderr, "\n");
#endif
    }
  }
  catch (const std::exception &e)
  {
    std::fprintf(stderr, "%s\n", e.what());
    return 2;
  }
}

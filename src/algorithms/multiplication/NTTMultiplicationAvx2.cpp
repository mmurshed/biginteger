/**
 * BigMath: number-theoretic-transform product on AVX2/FMA vectors of doubles.
 * See the header for the method.
 *
 * Sizes in the comments are in units of p. A double holds every whole number
 * up to 8p. Lanes::Mul takes a product of sizes of at most 2 and gives at
 * most 1/2 + s/4 for a product of sizes s; with a root of unity (size 1/2)
 * that is 1/2 + s/8 for a number of size s, which is at most 4.
 *
 * This file must be compiled without floating-point contraction
 * (-ffp-contract=off): the exact error of a rounded product depends on the
 * product being rounded on its own. CMake sets the flag for it.
 *
 * S. M. Mahbub Murshed (murshed@gmail.com)
 */

#include "biginteger/algorithms/multiplication/NTTMultiplicationAvx2.h"

#if BIGMATH_AVX2_NTT_ACTIVE

#include <immintrin.h>

#include <algorithm>
#include <atomic>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <cstring>

#include "biginteger/common/Parallel.h"

#if defined(__clang__)
#pragma clang fp contract(off)
#endif
// std::vector<__m256d> drops only the may_alias attribute; alignment is kept.
#pragma GCC diagnostic ignored "-Wignored-attributes"

namespace BigMath
{
  namespace NTTMultiplicationAvx2
  {
    namespace
    {
      using V = __m256d;
      using U128 = unsigned __int128;

      // Primes 1 more than a multiple of 2^26, each with a generator of its group.
      constexpr uint64_t Primes[3][2] = {
          {1050501621743617ULL, 5}, {1050500883546113ULL, 3}, {1050497595211777ULL, 13}};
      // The inverse of the first prime modulo the second, and those of the
      // first two modulo the third, near zero.
      constexpr double Inverse12 = -95500081745436.0;
      constexpr double Inverse13 = -315149278824427.0;
      constexpr double Inverse23 = -214387264648396.0;
      // Added to a small number and taken off again, this rounds it to a whole one: 3 · 2^51.
      constexpr double Rounder = 6755399441055744.0;
      // 2^52: added to a whole number below it, this puts that number in the lowest bits.
      constexpr double Whole = 4503599627370496.0;
      // Vectors in a block that fits the nearest cache, where a transform goes level by level.
      constexpr std::size_t Block = 256;
      // The shortest transform, in vectors.
      constexpr std::size_t Shortest = 4;
      // A product is taken modulo at most this many polynomials.
      constexpr std::size_t PiecesMost = 4;

      std::atomic<std::size_t> threadedFrom{BIGMATH_AVX2_NTT_THREADED_MIN};

      inline V Splat(double d) { return _mm256_set1_pd(d); }
      inline V Fma(V a, V b, V c) { return _mm256_fmadd_pd(a, b, c); }

      using Vec = std::vector<V>;

      // ─── plain modular arithmetic on 64-bit residues (roots only) ─────────
      struct Field
      {
        uint64_t p, g;
        uint64_t Mul(uint64_t a, uint64_t b) const { return (uint64_t)((U128)a * b % p); }
        uint64_t Power(uint64_t b, uint64_t e) const
        {
          uint64_t r = 1;
          while (e) { if (e & 1) r = Mul(r, b); b = Mul(b, b); e >>= 1; }
          return r;
        }
        uint64_t Inverse(uint64_t a) const { return Power(a, p - 2); }
        uint64_t Root(std::size_t n) const
        {
          uint64_t r = Power(g, (p - 1) / n);
          if (Power(r, n / 2) != p - 1) std::abort();
          return r;
        }
      };

      // What arithmetic modulo one prime needs, in every lane.
      struct Lanes
      {
        V prime, minusPrime, inverse, rounder;

        // a · b modulo the prime.
        inline V Mul(V a, V b) const
        {
          V high = _mm256_mul_pd(a, b);
          V low = _mm256_fmsub_pd(a, b, high);
          V q = _mm256_sub_pd(Fma(high, inverse, rounder), rounder);
          return _mm256_add_pd(Fma(q, minusPrime, high), low);
        }
        // The same residue, of size 1/2 at most but for a rounding.
        inline V Reduce(V a) const
        {
          V q = _mm256_sub_pd(Fma(a, inverse, rounder), rounder);
          return Fma(q, minusPrime, a);
        }
        // The same residue, from 0 to below the prime.
        inline V Plain(V a) const
        {
          V n = Reduce(a);
          V neg = _mm256_cmp_pd(n, _mm256_setzero_pd(), _CMP_LT_OQ);
          return _mm256_add_pd(n, _mm256_and_pd(neg, prime));
        }
        // Two levels: a0 + a1·y + a2·y^2 + a3·y^3 modulo y - r for the four
        // fourth roots r of s^2 (t, -t, it, -it with t^2 = s). Sizes up to 2.2.
        inline void Split(V &a0, V &a1, V &a2, V &a3, V s, V t, V it) const
        {
          V nr = Reduce(a0);
          V y2 = Mul(a2, s), y3 = Mul(a3, s);
          V b0 = nr + y2, b2 = nr - y2;
          V b1 = Mul(a1 + y3, t);
          V b3 = Mul(a1 - y3, it);
          a0 = b0 + b1; a1 = b0 - b1; a2 = b2 + b3; a3 = b2 - b3;
        }
        // Four times what Split undoes, with the inverse roots. Sizes up to 1.
        inline void Join(V &c0, V &c1, V &c2, V &c3, V s, V t, V it) const
        {
          V b0 = c0 + c1;
          V b1 = Mul(c0 - c1, t);
          V b2 = c2 + c3;
          V b3 = Mul(c2 - c3, it);
          c0 = Reduce(b0 + b2); c1 = Reduce(b1 + b3); c2 = Mul(b0 - b2, s); c3 = Mul(b1 - b3, s);
        }
      };

      // Rows to columns of a 4x4 block.
      inline void Turned(V &a0, V &a1, V &a2, V &a3)
      {
        V p = _mm256_unpacklo_pd(a0, a1), q = _mm256_unpackhi_pd(a0, a1);
        V r = _mm256_unpacklo_pd(a2, a3), s = _mm256_unpackhi_pd(a2, a3);
        a0 = _mm256_permute2f128_pd(p, r, 0x20);
        a2 = _mm256_permute2f128_pd(p, r, 0x31);
        a1 = _mm256_permute2f128_pd(q, s, 0x20);
        a3 = _mm256_permute2f128_pd(q, s, 0x31);
      }
      // The even lanes of both, and the odd ones.
      inline void EvensOdds(V a, V b, V &e, V &o)
      {
        e = _mm256_permute4x64_pd(_mm256_unpacklo_pd(a, b), 0xD8);
        o = _mm256_permute4x64_pd(_mm256_unpackhi_pd(a, b), 0xD8);
      }

      inline double Lane(V v, std::size_t i) { return v[i]; }

      // A residue as a double near zero.
      double Near(const Field &f, uint64_t r)
      {
        return r > f.p / 2 ? -(double)(f.p - r) : (double)r;
      }

      // Root j splits node j: node j holds a polynomial modulo x^(2m) - root(j)^2;
      // nodes 2j and 2j+1 hold it modulo x^m - root(j) and x^m + root(j). One
      // table serves every level. The first 4·count roots, or their inverses.
      Vec MakeRoots(const Field &f, const Lanes &l, std::size_t count, bool inverted)
      {
        uint64_t turns[40] = {};
        std::size_t k = 3;
        while ((std::size_t(1) << (k - 1)) < 8 * count)
          ++k;
        uint64_t root = f.Root(std::size_t(1) << k);
        turns[k] = inverted ? f.Inverse(root) : root;
        while (k > 2)
        {
          --k;
          turns[k] = f.Mul(turns[k + 1], turns[k + 1]);
        }
        const uint64_t quarter = turns[2], eighth = turns[3];
        Vec table;
        table.reserve(count);
        table.push_back(_mm256_setr_pd(1.0, Near(f, quarter), Near(f, eighth), Near(f, f.Mul(eighth, quarter))));
        while (table.size() < count)
        {
          const std::size_t size = table.size();
          V factor = Splat(Near(f, turns[std::countr_zero(size) + 4]));
          for (std::size_t i = 0; i < size; ++i)
            table.push_back(l.Reduce(l.Mul(table[i], factor)));
        }
        return table;
      }

      inline double Root(const Vec &t, std::size_t j) { return Lane(t[j / 4], j % 4); }

      void SplitNode(const Lanes &l, V *x, std::size_t n, double s, double t, double it)
      {
        V vs = Splat(s), vt = Splat(t), vit = Splat(it);
        const std::size_t q = n / 4;
        V *x0 = x, *x1 = x + q, *x2 = x + 2 * q, *x3 = x + 3 * q;
        for (std::size_t i = 0; i < q; ++i)
          l.Split(x0[i], x1[i], x2[i], x3[i], vs, vt, vit);
      }
      void JoinNode(const Lanes &l, V *x, std::size_t n, double s, double t, double it)
      {
        V vs = Splat(s), vt = Splat(t), vit = Splat(it);
        const std::size_t q = n / 4;
        V *x0 = x, *x1 = x + q, *x2 = x + 2 * q, *x3 = x + 3 * q;
        for (std::size_t i = 0; i < q; ++i)
          l.Join(x0[i], x1[i], x2[i], x3[i], vs, vt, vit);
      }

      // The last four levels of one node of four vectors. The values stay
      // turned, which the pointwise products don't mind and JoinLeaf expects.
      inline void SplitLeaf(const Lanes &l, V *leaf, std::size_t node, const Vec &roots)
      {
        const double one = Lane(roots[node / 4], node % 4);
        const V two = roots[node / 2];
        const std::size_t k = 2 * (node % 2);
        V a0 = leaf[0], a1 = leaf[1], a2 = leaf[2], a3 = leaf[3];
        l.Split(a0, a1, a2, a3, Splat(one), Splat(Lane(two, k)), Splat(Lane(two, k + 1)));
        V t, it;
        EvensOdds(roots[2 * node], roots[2 * node + 1], t, it);
        Turned(a0, a1, a2, a3);
        l.Split(a0, a1, a2, a3, roots[node], t, it);
        leaf[0] = a0; leaf[1] = a1; leaf[2] = a2; leaf[3] = a3;
      }
      inline void JoinLeaf(const Lanes &l, V *leaf, std::size_t node, const Vec &roots)
      {
        V t, it;
        EvensOdds(roots[2 * node], roots[2 * node + 1], t, it);
        V a0 = leaf[0], a1 = leaf[1], a2 = leaf[2], a3 = leaf[3];
        l.Join(a0, a1, a2, a3, roots[node], t, it);
        Turned(a0, a1, a2, a3);
        const double one = Lane(roots[node / 4], node % 4);
        const V two = roots[node / 2];
        const std::size_t k = 2 * (node % 2);
        l.Join(a0, a1, a2, a3, Splat(one), Splat(Lane(two, k)), Splat(Lane(two, k + 1)));
        leaf[0] = a0; leaf[1] = a1; leaf[2] = a2; leaf[3] = a3;
      }

      __attribute__((noinline)) void SplitLeaves(const Lanes &l, V *x, std::size_t n, std::size_t first, const Vec &roots)
      {
        for (std::size_t at = 0, node = first; at + 4 <= n; at += 4, ++node)
          SplitLeaf(l, x + at, node, roots);
      }
      __attribute__((noinline)) void JoinLeaves(const Lanes &l, V *x, std::size_t n, std::size_t first, const Vec &roots)
      {
        for (std::size_t at = 0, node = first; at + 4 <= n; at += 4, ++node)
          JoinLeaf(l, x + at, node, roots);
      }

      // Two levels of every node of `size` vectors, from this node on.
      __attribute__((noinline)) void SplitLevel(const Lanes &l, V *x, std::size_t n, std::size_t size, std::size_t first, const Vec &roots)
      {
        for (std::size_t at = 0, node = first; at < n; at += size, ++node)
          SplitNode(l, x + at, size, Root(roots, node), Root(roots, 2 * node), Root(roots, 2 * node + 1));
      }
      __attribute__((noinline)) void JoinLevel(const Lanes &l, V *x, std::size_t n, std::size_t size, std::size_t first, const Vec &roots)
      {
        for (std::size_t at = 0, node = first; at < n; at += size, ++node)
          JoinNode(l, x + at, size, Root(roots, node), Root(roots, 2 * node), Root(roots, 2 * node + 1));
      }

      // One level of a node, for a length that is not a power of four times the shortest.
      __attribute__((noinline)) void SplitOnce(const Lanes &l, V *x, std::size_t n, double s)
      {
        V vs = Splat(s);
        const std::size_t h = n / 2;
        for (std::size_t i = 0; i < h; ++i)
        {
          V nr = l.Reduce(x[i]);
          V y = l.Mul(x[h + i], vs);
          x[i] = nr + y;
          x[h + i] = nr - y;
        }
      }
      __attribute__((noinline)) void JoinOnce(const Lanes &l, V *x, std::size_t n, double s)
      {
        V vs = Splat(s);
        const std::size_t h = n / 2;
        for (std::size_t i = 0; i < h; ++i)
        {
          V u = x[i], v = x[h + i];
          x[i] = l.Reduce(u + v);
          x[h + i] = l.Mul(u - v, vs);
        }
      }
      void SplitPairs(const Lanes &l, V *x, std::size_t n, std::size_t size, std::size_t first, const Vec &roots)
      {
        for (std::size_t at = 0, node = first; at < n; at += size, ++node)
          SplitOnce(l, x + at, size, Root(roots, node));
      }
      void JoinPairs(const Lanes &l, V *x, std::size_t n, std::size_t size, std::size_t first, const Vec &roots)
      {
        for (std::size_t at = 0, node = first; at < n; at += size, ++node)
          JoinOnce(l, x + at, size, Root(roots, node));
      }

      // Whether a length is twice a power of four times the shortest.
      inline bool OddLevel(std::size_t length) { return std::countr_zero(length / Shortest) % 2 == 1; }

      // x^n - 1 for node 0, x^n + 1 for node 1, with n = 4·length.
      struct Piece { std::size_t length, node; };

      std::size_t Total(const std::vector<Piece> &pieces)
      {
        std::size_t s = 0;
        for (auto &p : pieces) s += p.length;
        return s;
      }

      // Adds a to x, modulo x^n - 1 or x^n + 1.
      void Fold(const Lanes &l, V *x, std::size_t n, const V *a, std::size_t an, bool negative)
      {
        bool turned = false;
        for (std::size_t start = 0; start < an; start += n)
        {
          const std::size_t len = std::min(an - start, n);
          V sign = Splat(turned ? -1.0 : 1.0);
          for (std::size_t i = 0; i < len; ++i)
            x[i] = l.Reduce(Fma(a[start + i], sign, x[i]));
          turned = negative && !turned;
        }
      }
      // Takes a from x, modulo x^n - 1 or x^n + 1.
      void Unfold(const Lanes &l, V *x, std::size_t n, const V *a, std::size_t an, bool negative)
      {
        bool turned = true;
        for (std::size_t start = 0; start < an; start += n)
        {
          const std::size_t len = std::min(an - start, n);
          V sign = Splat(turned ? -1.0 : 1.0);
          for (std::size_t i = 0; i < len; ++i)
            x[i] = l.Reduce(Fma(a[start + i], sign, x[i]));
          turned = !(negative && turned);
        }
      }

      // Polynomials whose product has at least this many terms, and not many
      // more. Each but the last is x^h + 1, and every later one divides
      // x^h - 1, so that Recover can put the pieces together. Each length is
      // at least `least`, a power of two.
      std::vector<Piece> Plan(std::size_t terms, std::size_t least)
      {
        std::size_t left = (terms + 3) / 4;
        std::vector<Piece> pieces;
        for (;;)
        {
          std::size_t length = least;
          while (length < left) length *= 2;
          if (length < 2 * least || pieces.size() + 1 == PiecesMost || left > length / 8 * 7)
          {
            pieces.push_back({length, 0});
            return pieces;
          }
          pieces.push_back({length / 2, 1});
          left -= length / 2;
        }
      }

      struct Transform
      {
        Field field;
        Lanes lanes;
        Vec roots, rootsBack;

        Transform(uint64_t p, uint64_t g, std::size_t count) : field{p, g}
        {
          const double d = (double)p;
          lanes = Lanes{Splat(d), Splat(-d), Splat(1.0 / d), Splat(Rounder)};
          roots = MakeRoots(field, lanes, count, false);
          rootsBack = MakeRoots(field, lanes, count, true);
        }

        void Forward(V *x, std::size_t length, std::size_t node) const
        {
          if (OddLevel(length))
          {
            SplitOnce(lanes, x, length, Root(roots, node));
            Forward(x, length / 2, 2 * node);
            Forward(x + length / 2, length / 2, 2 * node + 1);
            return;
          }
          if (length > Block)
          {
            SplitLevel(lanes, x, length, length, node, roots);
            const std::size_t q = length / 4;
            for (std::size_t i = 0; i < 4; ++i)
              Forward(x + i * q, q, 4 * node + i);
            return;
          }
          std::size_t size = length, first = node;
          while (size > Shortest)
          {
            SplitLevel(lanes, x, length, size, first, roots);
            size /= 4;
            first *= 4;
          }
          SplitLeaves(lanes, x, length, first, roots);
        }

        // What undoes Forward, but for a division by the number of entries.
        void Backward(V *x, std::size_t length, std::size_t node) const
        {
          if (OddLevel(length))
          {
            Backward(x, length / 2, 2 * node);
            Backward(x + length / 2, length / 2, 2 * node + 1);
            JoinOnce(lanes, x, length, Root(rootsBack, node));
            return;
          }
          if (length > Block)
          {
            const std::size_t q = length / 4;
            for (std::size_t i = 0; i < 4; ++i)
              Backward(x + i * q, q, 4 * node + i);
            JoinLevel(lanes, x, length, length, node, rootsBack);
            return;
          }
          JoinLeaves(lanes, x, length, node * (length / Shortest), rootsBack);
          for (std::size_t size = 4 * Shortest; size <= length; size *= 4)
            JoinLevel(lanes, x, length, size, node * (length / size), rootsBack);
        }

        // The first levels of Forward, down to nodes of `stop` vectors.
        void ForwardTo(V *x, std::size_t n, std::size_t node, std::size_t stop) const
        {
          std::size_t size = n, first = node;
          while (size / stop >= 4)
          {
            SplitLevel(lanes, x, n, size, first, roots);
            size /= 4;
            first *= 4;
          }
          if (size > stop)
            SplitPairs(lanes, x, n, size, first, roots);
        }

        // What undoes ForwardTo, but for a division by the number of nodes.
        void BackwardFrom(V *x, std::size_t n, std::size_t node, std::size_t stop) const
        {
          const std::size_t nodes = n / stop;
          std::size_t size = stop;
          if (std::countr_zero(nodes) % 2 == 1)
          {
            size *= 2;
            JoinPairs(lanes, x, n, size, node * (nodes / 2), rootsBack);
          }
          while (size < n)
          {
            size *= 4;
            JoinLevel(lanes, x, n, size, node * (n / size), rootsBack);
          }
        }

        // x = x·y/n (or x·x/n), for n entries, a power of two dividing p - 1. Sizes up to 1.
        void Products(V *x, std::size_t len, const V *y, std::size_t n) const
        {
          // Times n, this is 1 - p.
          const V scale = Splat(-(double)(field.p / n));
          if (y)
            for (std::size_t i = 0; i < len; ++i)
              x[i] = lanes.Mul(lanes.Mul(x[i], scale), y[i]);
          else
            for (std::size_t i = 0; i < len; ++i)
              x[i] = lanes.Mul(lanes.Mul(x[i], scale), x[i]);
        }

        // The product's coefficients, piece after piece, each modulo its polynomial.
        Vec Pieces(const Vec &a, const Vec *b, const std::vector<Piece> &pieces) const
        {
          Vec x(Total(pieces), _mm256_setzero_pd());
          Vec y(b ? pieces[0].length : 0, _mm256_setzero_pd());
          std::size_t at = 0;
          for (const Piece &pc : pieces)
          {
            V *part = x.data() + at;
            Fold(lanes, part, pc.length, a.data(), a.size(), pc.node == 1);
            Forward(part, pc.length, pc.node);
            if (b)
            {
              std::fill(y.begin(), y.begin() + pc.length, _mm256_setzero_pd());
              Fold(lanes, y.data(), pc.length, b->data(), b->size(), pc.node == 1);
              Forward(y.data(), pc.length, pc.node);
              Products(part, pc.length, y.data(), 4 * pc.length);
            }
            else
              Products(part, pc.length, nullptr, 4 * pc.length);
            Backward(part, pc.length, pc.node);
            at += pc.length;
          }
          return x;
        }

        // Some columns of every piece of an operand, with the levels above one row done.
        Vec Strand(const Vec &a, const std::vector<Piece> &pieces, std::size_t width) const
        {
          Vec x(Total(pieces), _mm256_setzero_pd());
          std::size_t at = 0;
          for (const Piece &pc : pieces)
          {
            Fold(lanes, x.data() + at, pc.length, a.data(), a.size(), pc.node == 1);
            ForwardTo(x.data() + at, pc.length, pc.node, width);
            at += pc.length;
          }
          return x;
        }

        // What is left of some columns of a product whose rows are done.
        void Undo(Vec &x, const std::vector<Piece> &pieces, std::size_t width) const
        {
          std::size_t at = 0;
          for (const Piece &pc : pieces)
          {
            BackwardFrom(x.data() + at, pc.length, pc.node, width);
            at += pc.length;
          }
          Recover(x, pieces);
        }

        // Puts the pieces together so that x has the coefficients themselves.
        // Let x^h + 1 be a piece's polynomial and low + high·x^h the number it
        // and the later pieces are for; the piece is low - high. Each later
        // polynomial divides x^h - 1, modulo which the number is low + high,
        // so a later piece less the folded low - high is twice high.
        void Recover(Vec &x, const std::vector<Piece> &pieces) const
        {
          const V half = Splat(-(double)(field.p / 2));
          std::size_t at = 0, i = 0;
          for (; i + 1 < pieces.size(); ++i)
          {
            const V *known = x.data() + at;
            const std::size_t knownLen = pieces[i].length;
            V *rest = x.data() + at + knownLen;
            std::size_t start = 0;
            for (std::size_t j = i + 1; j < pieces.size(); ++j)
            {
              V *part = rest + start;
              const std::size_t len = pieces[j].length;
              Unfold(lanes, part, len, known, knownLen, pieces[j].node == 1);
              for (std::size_t k = 0; k < len; ++k)
                part[k] = lanes.Mul(part[k], half);
              start += len;
            }
            at += knownLen;
          }
          while (i > 0)
          {
            --i;
            at -= pieces[i].length;
            V *low = x.data() + at;
            V *high = low + pieces[i].length;
            const std::size_t m = std::min(pieces[i].length, x.size() - at - pieces[i].length);
            for (std::size_t k = 0; k < m; ++k)
              low[k] = lanes.Reduce(low[k] + high[k]);
          }
        }
      };

      // 32 bits of each limb as doubles.
      inline V Halves(const uint64_t f[4], unsigned shift)
      {
        return _mm256_setr_pd((double)(uint32_t)(f[0] >> shift), (double)(uint32_t)(f[1] >> shift),
                              (double)(uint32_t)(f[2] >> shift), (double)(uint32_t)(f[3] >> shift));
      }

      // The residues of some limbs for each prime, of a size a little above 1/2 at most.
      void Residues(const uint64_t *a, std::size_t n, const Lanes *l, Vec out[3])
      {
        const std::size_t count = (n + 3) / 4;
        for (int k = 0; k < 3; ++k) { out[k].clear(); out[k].reserve(count); }
        const V up = Splat(4294967296.0);
        for (std::size_t i = 0; i < n; i += 4)
        {
          uint64_t four[4] = {0, 0, 0, 0};
          for (std::size_t j = 0; j < 4 && i + j < n; ++j) four[j] = a[i + j];
          // The upper half times 2^32 is a double without rounding.
          V high = _mm256_mul_pd(Halves(four, 32), up);
          V low = Halves(four, 0);
          for (int k = 0; k < 3; ++k)
            out[k].push_back(_mm256_add_pd(l[k].Reduce(high), low));
        }
      }

      // Plain residues as limbs.
      inline void LimbsOf(V plain, uint64_t out[4])
      {
        V shifted = _mm256_add_pd(plain, Splat(Whole));
        _mm256_storeu_si256((__m256i *)out, _mm256_castpd_si256(shifted));
        const uint64_t mask = (uint64_t(1) << 52) - 1;
        for (int j = 0; j < 4; ++j) out[j] &= mask;
      }

      struct Carry3 { uint64_t c[3]; };

      // The limbs of the number whose coefficients have these residues, as
      // many as r has (rn). Returns what is above them. A coefficient is
      // v1 + p1·v2 + p1·p2·v3, each v from 0 to below its prime.
      Carry3 Combine(uint64_t *r, std::size_t rn, const V *x1, const V *x2, const V *x3, const Transform *t)
      {
        const uint64_t p1 = t[0].field.p, p2 = t[1].field.p;
        const V i12 = Splat(Inverse12), i13 = Splat(Inverse13), i23 = Splat(Inverse23);
        const U128 p12 = (U128)p1 * p2;
        const uint64_t low12 = (uint64_t)p12, high12 = (uint64_t)(p12 >> 64);
        const Lanes &l1 = t[0].lanes, &l2 = t[1].lanes, &l3 = t[2].lanes;
        uint64_t c0 = 0, c1 = 0, c2 = 0;
        for (std::size_t i = 0; 4 * i < rn; ++i)
        {
          V v1 = l1.Plain(x1[i]);
          V v2 = l2.Plain(l2.Mul(x2[i] - v1, i12));
          V v3 = l3.Plain(l3.Mul(l3.Mul(x3[i] - v1, i13) - v2, i23));
          uint64_t w1[4], w2[4], w3[4];
          LimbsOf(v1, w1); LimbsOf(v2, w2); LimbsOf(v3, w3);
          for (std::size_t j = 0; j < 4 && 4 * i + j < rn; ++j)
          {
            const U128 t01 = (U128)p1 * w2[j] + w1[j];
            const uint64_t t0 = (uint64_t)t01, t1 = (uint64_t)(t01 >> 64);
            const U128 um = (U128)low12 * w3[j] + t0;
            const uint64_t u0 = (uint64_t)um, middle = (uint64_t)(um >> 64);
            const U128 u12 = (U128)high12 * w3[j] + t1 + middle;
            const uint64_t u1 = (uint64_t)u12, u2 = (uint64_t)(u12 >> 64);
            U128 s = (U128)c0 + u0;
            r[4 * i + j] = (uint64_t)s;
            s = (s >> 64) + c1 + u1;
            const uint64_t s1 = (uint64_t)s;
            s = (s >> 64) + c2 + u2;
            c0 = s1;
            c1 = (uint64_t)s;
            c2 = (uint64_t)(s >> 64);
          }
        }
        return {{c0, c1, c2}};
      }

      // The roots needed by these pieces: node j of n vectors uses those below 2n·(j + 1).
      std::size_t RootCount(const std::vector<Piece> &pieces)
      {
        std::size_t count = 2;
        for (auto &p : pieces) count = std::max(count, p.length * (p.node + 1) / 2);
        return count;
      }

      struct Transforms
      {
        Transform t[3];
        explicit Transforms(std::size_t count)
            : t{Transform(Primes[0][0], Primes[0][1], count), Transform(Primes[1][0], Primes[1][1], count),
                Transform(Primes[2][0], Primes[2][1], count)} {}
        Lanes lanes[3] = {};
        void Fill() { for (int k = 0; k < 3; ++k) lanes[k] = t[k].lanes; }
      };

      // Adds pending to r, as far as it goes. Returns what is left.
      Carry3 Absorb(uint64_t *r, std::size_t n, Carry3 left)
      {
        for (std::size_t i = 0; i < n && (left.c[0] | left.c[1] | left.c[2]); ++i)
        {
          U128 s = (U128)r[i] + left.c[0];
          r[i] = (uint64_t)s;
          s = (s >> 64) + left.c[1];
          const uint64_t lo = (uint64_t)s;
          s = (s >> 64) + left.c[2];
          left = {{lo, (uint64_t)s, (uint64_t)(s >> 64)}};
        }
        return left;
      }
      Carry3 AddThree(Carry3 a, Carry3 b)
      {
        U128 s = (U128)a.c[0] + b.c[0];
        const uint64_t l = (uint64_t)s;
        s = (s >> 64) + a.c[1] + b.c[1];
        const uint64_t m = (uint64_t)s;
        s = (s >> 64) + a.c[2] + b.c[2];
        if (s >> 64) std::abort();
        return {{l, m, (uint64_t)s}};
      }

      // ─── threaded product ────────────────────────────────────────────────
      // Every piece is a number of rows of `row` vectors, and its first
      // levels, down to nodes of one row, never mix columns. So columns are
      // cut into ranges and the steps are: those levels for a range of
      // columns of both operands; the rest of the transforms, the products
      // and the way back for one row; and the first levels undone, the
      // pieces and primes put together and the carries done, per range.
      struct Shared
      {
        std::size_t terms, row, count;
        std::vector<Piece> pieces;
        std::vector<std::size_t> bounds;
        Transforms tr;

        Shared(std::size_t terms_, std::size_t row_, std::size_t ranges, const std::vector<Piece> &pcs)
            : terms(terms_), row(row_), count(Total(pcs) / row_), pieces(pcs), tr(RootCount(pcs))
        {
          tr.Fill();
          if (count * row != Total(pieces)) std::abort();
          bounds.push_back(0);
          std::size_t last = 0;
          for (std::size_t i = 1; i <= ranges; ++i)
          {
            const std::size_t next = row * i / ranges;
            if (next <= last) std::abort();
            bounds.push_back(next);
            last = next;
          }
        }

        std::size_t Ranges() const { return bounds.size() - 1; }

        std::vector<Piece> Narrow(std::size_t width) const
        {
          std::vector<Piece> out;
          for (auto &p : pieces) out.push_back({p.length / row * width, p.node});
          return out;
        }

        // One range of columns of an operand, row after row, first levels done, per prime.
        void ColumnsForward(const uint64_t *a, std::size_t n, std::size_t range, Vec out[3]) const
        {
          const std::size_t from = bounds[range], to = bounds[range + 1], width = to - from;
          std::vector<uint64_t> g;
          g.reserve(n / (4 * row) * 4 * width + 4 * width);
          for (std::size_t start = 0; start < n; start += 4 * row)
          {
            const std::size_t length = g.size();
            const std::size_t lo = std::min(n, start + 4 * from), hi = std::min(n, start + 4 * to);
            g.insert(g.end(), a + lo, a + hi);
            g.resize(length + 4 * width, 0);
          }
          Vec res[3];
          Residues(g.data(), g.size(), tr.lanes, res);
          const auto narrow = Narrow(width);
          for (int k = 0; k < 3; ++k)
            out[k] = tr.t[k].Strand(res[k], narrow, width);
        }

        // Row `index` of the pieces, from the ranges of an operand.
        Vec Gather(const std::vector<Vec> &ranges, int prime, std::size_t index) const
        {
          Vec e;
          e.reserve(row);
          for (std::size_t i = 0; i < Ranges(); ++i)
          {
            const std::size_t w = bounds[i + 1] - bounds[i];
            const Vec &src = ranges[3 * i + prime];
            e.insert(e.end(), src.begin() + index * w, src.begin() + (index + 1) * w);
          }
          return e;
        }

        Vec RowProduct(const std::vector<Vec> &x, const std::vector<Vec> *y, int prime, std::size_t index) const
        {
          const Transform &t = tr.t[prime];
          std::size_t i = 0, first = 0;
          while (index >= first + pieces[i].length / row)
          {
            first += pieces[i].length / row;
            ++i;
          }
          const Piece pc = pieces[i];
          const std::size_t node = pc.node * (pc.length / row) + (index - first);
          Vec e = Gather(x, prime, index);
          t.Forward(e.data(), e.size(), node);
          if (y)
          {
            Vec o = Gather(*y, prime, index);
            t.Forward(o.data(), o.size(), node);
            t.Products(e.data(), e.size(), o.data(), 4 * pc.length);
          }
          else
            t.Products(e.data(), e.size(), nullptr, 4 * pc.length);
          t.Backward(e.data(), e.size(), node);
          return e;
        }

        // The product's limbs at one range of columns, row after row, with each row's carry-out.
        void ColumnsBack(const std::vector<Vec> &rows, std::size_t range,
                         std::vector<uint64_t> &limbs, std::vector<Carry3> &carries) const
        {
          const std::size_t from = bounds[range], to = bounds[range + 1], width = to - from;
          const auto narrow = Narrow(width);
          Vec x[3];
          for (int k = 0; k < 3; ++k)
          {
            x[k].reserve(count * width);
            for (std::size_t i = 0; i < count; ++i)
            {
              const Vec &r = rows[k * count + i];
              x[k].insert(x[k].end(), r.begin() + from, r.begin() + to);
            }
            tr.t[k].Undo(x[k], narrow, width);
          }
          limbs.assign(4 * count * width, 0);
          carries.clear();
          for (std::size_t i = 0; i < count; ++i)
          {
            const std::size_t s = i * width;
            carries.push_back(Combine(limbs.data() + 4 * s, 4 * width, x[0].data() + s, x[1].data() + s,
                                      x[2].data() + s, tr.t));
          }
        }
      };

      // Puts a line at `start`, as far as r goes, with the one before's carry.
      // The coefficients past r's top limb are zero, so what doesn't fit is zero.
      Carry3 Put(uint64_t *r, std::size_t rn, std::size_t start, const uint64_t *line, std::size_t ln,
                 Carry3 pending, Carry3 carry)
      {
        if (start >= rn) return pending;
        const std::size_t size = std::min(ln, rn - start);
        std::memcpy(r + start, line, size * sizeof(uint64_t));
        Carry3 left = Absorb(r + start, size, pending);
        if (size < ln)
        {
          for (std::size_t i = size; i < ln; ++i) if (line[i]) std::abort();
          if (carry.c[0] | carry.c[1] | carry.c[2]) std::abort();
          return left;
        }
        return AddThree(left, carry);
      }

      template <typename F>
      void RunJobs(std::size_t n, F &&f)
      {
        ParallelDo((Int)n, [&](Int s, Int e) {
          for (Int i = s; i < e; ++i) f((std::size_t)i);
        });
      }

      void Threaded(uint64_t *r, std::size_t rn, const uint64_t *a, std::size_t la, const uint64_t *b,
                    std::size_t lb, std::size_t terms, std::size_t threads)
      {
        // A row is a part of a power of two, so that there are a few jobs per thread.
        std::size_t length = Shortest;
        while (4 * length < terms) length *= 2;
        std::size_t row = std::max(length / 16, Shortest);
        while (row > 1024 && 6 * length / row < 4 * threads) row /= 2;
        const std::size_t ranges = std::max<std::size_t>(std::min(2 * threads, row / Shortest), 1);
        if (terms > LengthMost || !std::has_single_bit(row) || row > (std::size_t(1) << 24)) std::abort();
        const Shared sh(terms, row, ranges, Plan(terms, row));
        const bool square = b == nullptr;

        // Step 1: first levels per range of columns, per operand. Entry 3·range + prime.
        std::vector<Vec> xs(3 * ranges), ys(square ? 0 : 3 * ranges);
        RunJobs(square ? ranges : 2 * ranges, [&](std::size_t j) {
          const bool second = j >= ranges;
          const std::size_t range = second ? j - ranges : j;
          std::vector<Vec> &dst = second ? ys : xs;
          sh.ColumnsForward(second ? b : a, second ? lb : la, range, &dst[3 * range]);
        });

        // Step 2: rows, the rows of the first prime first.
        const std::size_t count = sh.count;
        std::vector<Vec> rows(3 * count);
        RunJobs(3 * count, [&](std::size_t i) {
          rows[i] = sh.RowProduct(xs, square ? nullptr : &ys, (int)(i / count), i % count);
        });
        xs.clear(); ys.clear();

        // Step 3: limbs per range of columns.
        std::vector<std::vector<uint64_t>> limbs(ranges);
        std::vector<std::vector<Carry3>> carries(ranges);
        RunJobs(ranges, [&](std::size_t j) { sh.ColumnsBack(rows, j, limbs[j], carries[j]); });

        // Lay the ranges of every row end to end.
        Carry3 pending{{0, 0, 0}};
        for (std::size_t i = 0; i < count; ++i)
          for (std::size_t j = 0; j < ranges; ++j)
          {
            const std::size_t from = sh.bounds[j], to = sh.bounds[j + 1], size = 4 * (to - from);
            pending = Put(r, rn, 4 * (row * i + from), limbs[j].data() + i * size, size, pending, carries[j][i]);
          }
        // The rows may end just before the top limb.
        const std::size_t done = 4 * row * count;
        if (done < rn)
        {
          r[done] = pending.c[0];
          pending.c[0] = 0;
        }
        if (pending.c[0] | pending.c[1] | pending.c[2]) std::abort();
      }

      void Product(uint64_t *r, const uint64_t *a, std::size_t la, const uint64_t *b, std::size_t lb)
      {
        const std::size_t terms = la + lb - 1;
        const std::size_t rn = la + lb;
        if (terms >= threadedFrom.load(std::memory_order_relaxed))
        {
          const std::size_t threads = ParallelAvailableThreads(true);
          if (threads > 1)
          {
            Threaded(r, rn, a, la, b, lb, terms, threads);
            return;
          }
        }
        const auto pieces = Plan(terms, Shortest);
        Transforms tr(RootCount(pieces));
        tr.Fill();
        Vec ofA[3], ofB[3];
        Residues(a, la, tr.lanes, ofA);
        if (b) Residues(b, lb, tr.lanes, ofB);
        Vec x[3];
        for (int k = 0; k < 3; ++k)
        {
          x[k] = tr.t[k].Pieces(ofA[k], b ? &ofB[k] : nullptr, pieces);
          tr.t[k].Recover(x[k], pieces);
        }
        Carry3 c = Combine(r, terms, x[0].data(), x[1].data(), x[2].data(), tr.t);
        r[terms] = c.c[0];
        if (c.c[1] | c.c[2]) std::abort();
      }

      void Trim(std::vector<DataT> &v)
      {
        while (v.size() > 1 && v.back() == 0) v.pop_back();
      }
    }

    void MultiplyInto(const DataT *a, std::size_t la, const DataT *b, std::size_t lb, DataT *r)
    {
      if (!Takes(la, b ? lb : la)) std::abort();
      if (b)
        Product(r, a, la, b, lb);
      else
        Product(r, a, la, nullptr, la);
    }

    std::vector<DataT> Multiply(std::span<const DataT> a, std::span<const DataT> b)
    {
      const bool same = a.data() == b.data() && a.size() == b.size();
      std::vector<DataT> r(a.size() + b.size());
      MultiplyInto(a.data(), a.size(), same ? nullptr : b.data(), b.size(), r.data());
      Trim(r);
      return r;
    }

    std::vector<DataT> Square(std::span<const DataT> a)
    {
      std::vector<DataT> r(2 * a.size());
      MultiplyInto(a.data(), a.size(), nullptr, a.size(), r.data());
      Trim(r);
      return r;
    }

    void SetThreadedFrom(std::size_t terms)
    {
      threadedFrom.store(terms == 0 ? BIGMATH_AVX2_NTT_THREADED_MIN : terms, std::memory_order_relaxed);
    }
  }
}

#endif

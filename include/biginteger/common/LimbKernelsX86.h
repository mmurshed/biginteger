/**
 * BigMath: x86-64 inline assembly for the limb kernels of LimbKernels.h.
 *
 * A compiler cannot be told to keep a carry in the flag across the loop's own
 * arithmetic, so it saves and restores the carry around each block, and GCC
 * often around each limb. Here the loops count with lea and dec, which leave
 * the carry flag alone.
 *
 * AddN and SubN run on any x86-64. Mul1, AddMul1 and SubMul1 need mulx (BMI2).
 * A build that targets BMI2 (-march=x86-64-v3, haswell or native on such a CPU)
 * calls them directly; any other build asks the CPU once, at startup, and
 * falls back to the portable loops. HasMulx() answers for both.
 *
 * -DBIGMATH_X86_ASM=0 turns all five off. They are off under AddressSanitizer, MemorySanitizer and ThreadSanitizer too, which
 * cannot see the memory that assembly reads and writes.
 *
 * Every block is volatile: callers may ignore the returned carry, and GCC
 * deletes an asm whose outputs are unused even when it writes memory.
 *
 * Contracts and aliasing rules are those of the kernels in LimbKernels.h.
 */

#ifndef BIGMATH_LIMB_KERNELS_X86
#define BIGMATH_LIMB_KERNELS_X86

#include <cstddef>

#include "Constants.h"

#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
#define BIGMATH_SANITIZED 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(memory_sanitizer) || __has_feature(thread_sanitizer)
#define BIGMATH_SANITIZED 1
#endif
#endif

#if !defined(__x86_64__) || defined(__ILP32__) || !defined(__GNUC__) || defined(BIGMATH_SANITIZED)
#undef BIGMATH_X86_ASM
#define BIGMATH_X86_ASM 0
#elif !defined(BIGMATH_X86_ASM)
#define BIGMATH_X86_ASM 1
#endif

#if BIGMATH_X86_ASM && !defined(__BMI2__)
#include <cpuid.h>
#endif

#if BIGMATH_X86_ASM
namespace BigMath
{
  namespace LimbKernel
  {
    namespace X86
    {
#if defined(__BMI2__)
      static constexpr bool HasMulx() { return true; }
#else
      inline bool DetectMulx()
      {
        unsigned a = 0, b = 0, c = 0, d = 0;
        return __get_cpuid_count(7, 0, &a, &b, &c, &d) && (b & (1u << 8));
      }

      // False until its initializer has run, so a product formed during static
      // initialization may take the loops, which give the same result.
      inline const bool MulxSupported = DetectMulx();

      static inline bool HasMulx() { return MulxSupported; }
#endif

      // r[0..n) = a[0..n) + b[0..n) + carry, carry 0 or 1. Returns the carry out.
      static inline DataT AddN(DataT *r, const DataT *a, const DataT *b, SizeT n, DataT carry)
      {
        std::size_t i = 0, blocks = n / 4, singles = n % 4;
        DataT t;
        __asm__ __volatile__(
          "addq $-1, %[c]\n\t" // CF = carry; inc, dec, lea and mov keep it
          "incq %[blocks]\n\t"
          "decq %[blocks]\n\t"
          "jz 2f\n\t"
          ".p2align 4\n"
          "1:\n\t"
          "movq 0(%[a],%[i],8), %[t]\n\t"
          "adcq 0(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 0(%[r],%[i],8)\n\t"
          "movq 8(%[a],%[i],8), %[t]\n\t"
          "adcq 8(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 8(%[r],%[i],8)\n\t"
          "movq 16(%[a],%[i],8), %[t]\n\t"
          "adcq 16(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 16(%[r],%[i],8)\n\t"
          "movq 24(%[a],%[i],8), %[t]\n\t"
          "adcq 24(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 24(%[r],%[i],8)\n\t"
          "leaq 4(%[i]), %[i]\n\t"
          "decq %[blocks]\n\t"
          "jnz 1b\n"
          "2:\n\t"
          "incq %[singles]\n\t"
          "decq %[singles]\n\t"
          "jz 4f\n"
          "3:\n\t"
          "movq (%[a],%[i],8), %[t]\n\t"
          "adcq (%[b],%[i],8), %[t]\n\t"
          "movq %[t], (%[r],%[i],8)\n\t"
          "leaq 1(%[i]), %[i]\n\t"
          "decq %[singles]\n\t"
          "jnz 3b\n"
          "4:\n\t"
          "sbbq %[c], %[c]\n\t" // -CF
          "negq %[c]"
          : [c] "+&r"(carry), [i] "+&r"(i), [blocks] "+&r"(blocks), [singles] "+&r"(singles), [t] "=&r"(t)
          : [r] "r"(r), [a] "r"(a), [b] "r"(b)
          : "cc", "memory");
        return carry;
      }

      // r[0..n) = a[0..n) - b[0..n) - borrow, borrow 0 or 1. Returns the borrow out.
      static inline DataT SubN(DataT *r, const DataT *a, const DataT *b, SizeT n, DataT borrow)
      {
        std::size_t i = 0, blocks = n / 4, singles = n % 4;
        DataT t;
        __asm__ __volatile__(
          "addq $-1, %[c]\n\t" // CF = borrow; inc, dec, lea and mov keep it
          "incq %[blocks]\n\t"
          "decq %[blocks]\n\t"
          "jz 2f\n\t"
          ".p2align 4\n"
          "1:\n\t"
          "movq 0(%[a],%[i],8), %[t]\n\t"
          "sbbq 0(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 0(%[r],%[i],8)\n\t"
          "movq 8(%[a],%[i],8), %[t]\n\t"
          "sbbq 8(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 8(%[r],%[i],8)\n\t"
          "movq 16(%[a],%[i],8), %[t]\n\t"
          "sbbq 16(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 16(%[r],%[i],8)\n\t"
          "movq 24(%[a],%[i],8), %[t]\n\t"
          "sbbq 24(%[b],%[i],8), %[t]\n\t"
          "movq %[t], 24(%[r],%[i],8)\n\t"
          "leaq 4(%[i]), %[i]\n\t"
          "decq %[blocks]\n\t"
          "jnz 1b\n"
          "2:\n\t"
          "incq %[singles]\n\t"
          "decq %[singles]\n\t"
          "jz 4f\n"
          "3:\n\t"
          "movq (%[a],%[i],8), %[t]\n\t"
          "sbbq (%[b],%[i],8), %[t]\n\t"
          "movq %[t], (%[r],%[i],8)\n\t"
          "leaq 1(%[i]), %[i]\n\t"
          "decq %[singles]\n\t"
          "jnz 3b\n"
          "4:\n\t"
          "sbbq %[c], %[c]\n\t" // -CF
          "negq %[c]"
          : [c] "+&r"(borrow), [i] "+&r"(i), [blocks] "+&r"(blocks), [singles] "+&r"(singles), [t] "=&r"(t)
          : [r] "r"(r), [a] "r"(a), [b] "r"(b)
          : "cc", "memory");
        return borrow;
      }

      // Mul1, AddMul1 and SubMul1 may run only where HasMulx() holds.

      // r[0..n) = a[0..n) * b. Returns the high limb. The high half of each
      // product is added to the low half of the next in one chain.
      static inline DataT Mul1(DataT *r, const DataT *a, SizeT n, DataT b)
      {
        std::size_t i = 0, blocks = n / 4, singles = n % 4;
        DataT high = 0, p, t;
        __asm__ __volatile__(
          "testq %[blocks], %[blocks]\n\t" // clears CF, which then lives to the end
          "jz 2f\n\t"
          ".p2align 4\n"
          "1:\n\t"
          "mulxq 0(%[a],%[i],8), %[t], %[p]\n\t"
          "adcq %[high], %[t]\n\t"
          "movq %[t], 0(%[r],%[i],8)\n\t"
          "mulxq 8(%[a],%[i],8), %[t], %[high]\n\t"
          "adcq %[p], %[t]\n\t"
          "movq %[t], 8(%[r],%[i],8)\n\t"
          "mulxq 16(%[a],%[i],8), %[t], %[p]\n\t"
          "adcq %[high], %[t]\n\t"
          "movq %[t], 16(%[r],%[i],8)\n\t"
          "mulxq 24(%[a],%[i],8), %[t], %[high]\n\t"
          "adcq %[p], %[t]\n\t"
          "movq %[t], 24(%[r],%[i],8)\n\t"
          "leaq 4(%[i]), %[i]\n\t"
          "decq %[blocks]\n\t"
          "jnz 1b\n"
          "2:\n\t"
          "incq %[singles]\n\t"
          "decq %[singles]\n\t"
          "jz 4f\n"
          "3:\n\t"
          "mulxq (%[a],%[i],8), %[t], %[p]\n\t"
          "adcq %[high], %[t]\n\t"
          "movq %[t], (%[r],%[i],8)\n\t"
          "movq %[p], %[high]\n\t"
          "leaq 1(%[i]), %[i]\n\t"
          "decq %[singles]\n\t"
          "jnz 3b\n"
          "4:\n\t"
          "adcq $0, %[high]" // cannot overflow: a high half is <= 2^64 - 2
          : [high] "+&r"(high), [i] "+&r"(i), [blocks] "+&r"(blocks), [singles] "+&r"(singles), [p] "=&r"(p), [t] "=&r"(t)
          : [r] "r"(r), [a] "r"(a), "d"(b)
          : "cc", "memory");
        return high;
      }

      // r[0..n) += a[0..n) * b. Returns the carry limb. Each block forms its four
      // limbs of the product along one chain, then works them into r along another.
      static inline DataT AddMul1(DataT *r, const DataT *a, SizeT n, DataT b)
      {
        std::size_t i = 0, blocks = n / 4, singles = n % 4;
        DataT high = 0, p, t0, t1, t2, t3;
        __asm__ __volatile__(
          "testq %[blocks], %[blocks]\n\t"
          "jz 2f\n\t"
          ".p2align 4\n"
          "1:\n\t"
          "mulxq 0(%[a],%[i],8), %[t0], %[p]\n\t"
          "addq %[high], %[t0]\n\t"
          "mulxq 8(%[a],%[i],8), %[t1], %[high]\n\t"
          "adcq %[p], %[t1]\n\t"
          "mulxq 16(%[a],%[i],8), %[t2], %[p]\n\t"
          "adcq %[high], %[t2]\n\t"
          "mulxq 24(%[a],%[i],8), %[t3], %[high]\n\t"
          "adcq %[p], %[t3]\n\t"
          "adcq $0, %[high]\n\t"
          "addq 0(%[r],%[i],8), %[t0]\n\t"
          "movq %[t0], 0(%[r],%[i],8)\n\t"
          "adcq 8(%[r],%[i],8), %[t1]\n\t"
          "movq %[t1], 8(%[r],%[i],8)\n\t"
          "adcq 16(%[r],%[i],8), %[t2]\n\t"
          "movq %[t2], 16(%[r],%[i],8)\n\t"
          "adcq 24(%[r],%[i],8), %[t3]\n\t"
          "movq %[t3], 24(%[r],%[i],8)\n\t"
          "adcq $0, %[high]\n\t"
          "leaq 4(%[i]), %[i]\n\t"
          "decq %[blocks]\n\t"
          "jnz 1b\n"
          "2:\n\t"
          "incq %[singles]\n\t"
          "decq %[singles]\n\t"
          "jz 4f\n"
          "3:\n\t"
          "mulxq (%[a],%[i],8), %[t0], %[p]\n\t"
          "addq %[high], %[t0]\n\t"
          "adcq $0, %[p]\n\t"
          "addq (%[r],%[i],8), %[t0]\n\t"
          "movq %[t0], (%[r],%[i],8)\n\t"
          "adcq $0, %[p]\n\t"
          "movq %[p], %[high]\n\t"
          "leaq 1(%[i]), %[i]\n\t"
          "decq %[singles]\n\t"
          "jnz 3b\n"
          "4:"
          : [high] "+&r"(high), [i] "+&r"(i), [blocks] "+&r"(blocks), [singles] "+&r"(singles), [p] "=&r"(p),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3)
          : [r] "r"(r), [a] "r"(a), "d"(b)
          : "cc", "memory");
        return high;
      }

      // r[0..n) -= a[0..n) * b. Returns the borrow limb. Each block forms its four
      // limbs of the product along one chain, then works them into r along another.
      static inline DataT SubMul1(DataT *r, const DataT *a, SizeT n, DataT b)
      {
        std::size_t i = 0, blocks = n / 4, singles = n % 4;
        DataT high = 0, p, t0, t1, t2, t3;
        __asm__ __volatile__(
          "testq %[blocks], %[blocks]\n\t"
          "jz 2f\n\t"
          ".p2align 4\n"
          "1:\n\t"
          "mulxq 0(%[a],%[i],8), %[t0], %[p]\n\t"
          "addq %[high], %[t0]\n\t"
          "mulxq 8(%[a],%[i],8), %[t1], %[high]\n\t"
          "adcq %[p], %[t1]\n\t"
          "mulxq 16(%[a],%[i],8), %[t2], %[p]\n\t"
          "adcq %[high], %[t2]\n\t"
          "mulxq 24(%[a],%[i],8), %[t3], %[high]\n\t"
          "adcq %[p], %[t3]\n\t"
          "adcq $0, %[high]\n\t"
          "movq 0(%[r],%[i],8), %[p]\n\t"
          "subq %[t0], %[p]\n\t"
          "movq %[p], 0(%[r],%[i],8)\n\t"
          "movq 8(%[r],%[i],8), %[p]\n\t"
          "sbbq %[t1], %[p]\n\t"
          "movq %[p], 8(%[r],%[i],8)\n\t"
          "movq 16(%[r],%[i],8), %[p]\n\t"
          "sbbq %[t2], %[p]\n\t"
          "movq %[p], 16(%[r],%[i],8)\n\t"
          "movq 24(%[r],%[i],8), %[p]\n\t"
          "sbbq %[t3], %[p]\n\t"
          "movq %[p], 24(%[r],%[i],8)\n\t"
          "adcq $0, %[high]\n\t"
          "leaq 4(%[i]), %[i]\n\t"
          "decq %[blocks]\n\t"
          "jnz 1b\n"
          "2:\n\t"
          "incq %[singles]\n\t"
          "decq %[singles]\n\t"
          "jz 4f\n"
          "3:\n\t"
          "mulxq (%[a],%[i],8), %[t0], %[p]\n\t"
          "addq %[high], %[t0]\n\t"
          "adcq $0, %[p]\n\t"
          "subq %[t0], (%[r],%[i],8)\n\t"
          "adcq $0, %[p]\n\t"
          "movq %[p], %[high]\n\t"
          "leaq 1(%[i]), %[i]\n\t"
          "decq %[singles]\n\t"
          "jnz 3b\n"
          "4:"
          : [high] "+&r"(high), [i] "+&r"(i), [blocks] "+&r"(blocks), [singles] "+&r"(singles), [p] "=&r"(p),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3)
          : [r] "r"(r), [a] "r"(a), "d"(b)
          : "cc", "memory");
        return high;
      }
    }
  }
}
#endif

#endif

/**
 * BigMath: AArch64 inline assembly for the limb kernels of LimbKernels.h.
 *
 * The counterpart of LimbKernelsX86.h: the loops count with sub and cbnz,
 * which leave the carry flag alone, so AddN, SubN and Mul1 keep one carry
 * chain in it from the first limb to the last. After a subtraction the flag
 * is the borrow inverted.
 *
 * BIGMATH_ARM64_ASM is on for little-endian AArch64 with GCC or Clang.
 * -DBIGMATH_ARM64_ASM=0 turns it off, and so do AddressSanitizer,
 * MemorySanitizer and ThreadSanitizer, which cannot see the memory that
 * assembly reads and writes.
 *
 * Every block is volatile: callers may ignore the returned carry, and GCC
 * deletes an asm whose outputs are unused even when it writes memory.
 *
 * Contracts and aliasing rules are those of the kernels in LimbKernels.h.
 */

#ifndef BIGMATH_LIMB_KERNELS_ARM64
#define BIGMATH_LIMB_KERNELS_ARM64

#include <cstddef>

#include "Constants.h"

#if defined(__SANITIZE_ADDRESS__) || defined(__SANITIZE_THREAD__)
#define BIGMATH_ARM64_SANITIZED 1
#elif defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(memory_sanitizer) || __has_feature(thread_sanitizer)
#define BIGMATH_ARM64_SANITIZED 1
#endif
#endif

#if !defined(__aarch64__) || defined(__ILP32__) || defined(__AARCH64EB__) || !defined(__GNUC__) || defined(BIGMATH_ARM64_SANITIZED)
#undef BIGMATH_ARM64_ASM
#define BIGMATH_ARM64_ASM 0
#elif !defined(BIGMATH_ARM64_ASM)
#define BIGMATH_ARM64_ASM 1
#endif

#if BIGMATH_ARM64_ASM
namespace BigMath
{
  namespace LimbKernel
  {
    namespace Arm64
    {
      // r[0..n) = a[0..n) + b[0..n) + carry, carry 0 or 1. Returns the carry out.
      static inline DataT AddN(DataT *r, const DataT *a, const DataT *b, SizeT n, DataT carry)
      {
        std::size_t blocks = n / 4, singles = n % 4;
        DataT t0, t1, t2, t3;
        __asm__ __volatile__(
          "cmp %[c], #1\n\t" // C = carry
          "cbz %[blocks], 2f\n"
          "1:\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[b]], #16\n\t"
          "adcs %[t0], %[t0], %[t2]\n\t"
          "adcs %[t1], %[t1], %[t3]\n\t"
          "stp %[t0], %[t1], [%[r]], #16\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[b]], #16\n\t"
          "adcs %[t0], %[t0], %[t2]\n\t"
          "adcs %[t1], %[t1], %[t3]\n\t"
          "stp %[t0], %[t1], [%[r]], #16\n\t"
          "sub %[blocks], %[blocks], #1\n\t" // sub and cbnz keep the flag
          "cbnz %[blocks], 1b\n"
          "2:\n\t"
          "cbz %[singles], 4f\n"
          "3:\n\t"
          "ldr %[t0], [%[a]], #8\n\t"
          "ldr %[t2], [%[b]], #8\n\t"
          "adcs %[t0], %[t0], %[t2]\n\t"
          "str %[t0], [%[r]], #8\n\t"
          "sub %[singles], %[singles], #1\n\t"
          "cbnz %[singles], 3b\n"
          "4:\n\t"
          "cset %[c], cs"
          : [c] "+&r"(carry), [r] "+&r"(r), [a] "+&r"(a), [b] "+&r"(b), [blocks] "+&r"(blocks), [singles] "+&r"(singles),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3)
          :
          : "cc", "memory");
        return carry;
      }

      // r[0..n) = a[0..n) - b[0..n) - borrow, borrow 0 or 1. Returns the borrow out.
      static inline DataT SubN(DataT *r, const DataT *a, const DataT *b, SizeT n, DataT borrow)
      {
        std::size_t blocks = n / 4, singles = n % 4;
        DataT t0, t1, t2, t3;
        __asm__ __volatile__(
          "cmp xzr, %[c]\n\t" // C = no borrow
          "cbz %[blocks], 2f\n"
          "1:\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[b]], #16\n\t"
          "sbcs %[t0], %[t0], %[t2]\n\t"
          "sbcs %[t1], %[t1], %[t3]\n\t"
          "stp %[t0], %[t1], [%[r]], #16\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[b]], #16\n\t"
          "sbcs %[t0], %[t0], %[t2]\n\t"
          "sbcs %[t1], %[t1], %[t3]\n\t"
          "stp %[t0], %[t1], [%[r]], #16\n\t"
          "sub %[blocks], %[blocks], #1\n\t" // sub and cbnz keep the flag
          "cbnz %[blocks], 1b\n"
          "2:\n\t"
          "cbz %[singles], 4f\n"
          "3:\n\t"
          "ldr %[t0], [%[a]], #8\n\t"
          "ldr %[t2], [%[b]], #8\n\t"
          "sbcs %[t0], %[t0], %[t2]\n\t"
          "str %[t0], [%[r]], #8\n\t"
          "sub %[singles], %[singles], #1\n\t"
          "cbnz %[singles], 3b\n"
          "4:\n\t"
          "cset %[c], cc"
          : [c] "+&r"(borrow), [r] "+&r"(r), [a] "+&r"(a), [b] "+&r"(b), [blocks] "+&r"(blocks), [singles] "+&r"(singles),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3)
          :
          : "cc", "memory");
        return borrow;
      }

      // r[0..n) = a[0..n) * b. Returns the high limb. The high half of each
      // product is added to the low half of the next in one chain.
      static inline DataT Mul1(DataT *r, const DataT *a, SizeT n, DataT b)
      {
        std::size_t blocks = n / 4, singles = n % 4;
        DataT high = 0, t0, t1, t2, t3, h0, h1, h2, h3;
        __asm__ __volatile__(
          "cmn xzr, xzr\n\t" // clears the carry, which then lives to the end
          "cbz %[blocks], 2f\n"
          "1:\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[a]], #16\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "umulh %[h1], %[t1], %[m]\n\t"
          "mul %[t1], %[t1], %[m]\n\t"
          "umulh %[h2], %[t2], %[m]\n\t"
          "mul %[t2], %[t2], %[m]\n\t"
          "umulh %[h3], %[t3], %[m]\n\t"
          "mul %[t3], %[t3], %[m]\n\t"
          "adcs %[t0], %[t0], %[high]\n\t"
          "adcs %[t1], %[t1], %[h0]\n\t"
          "adcs %[t2], %[t2], %[h1]\n\t"
          "adcs %[t3], %[t3], %[h2]\n\t"
          "mov %[high], %[h3]\n\t"
          "stp %[t0], %[t1], [%[r]], #16\n\t"
          "stp %[t2], %[t3], [%[r]], #16\n\t"
          "sub %[blocks], %[blocks], #1\n\t"
          "cbnz %[blocks], 1b\n"
          "2:\n\t"
          "cbz %[singles], 4f\n"
          "3:\n\t"
          "ldr %[t0], [%[a]], #8\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "adcs %[t0], %[t0], %[high]\n\t"
          "mov %[high], %[h0]\n\t"
          "str %[t0], [%[r]], #8\n\t"
          "sub %[singles], %[singles], #1\n\t"
          "cbnz %[singles], 3b\n"
          "4:\n\t"
          "adc %[high], %[high], xzr" // cannot overflow: a high half is <= 2^64 - 2
          : [high] "+&r"(high), [r] "+&r"(r), [a] "+&r"(a), [blocks] "+&r"(blocks), [singles] "+&r"(singles),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3),
            [h0] "=&r"(h0), [h1] "=&r"(h1), [h2] "=&r"(h2), [h3] "=&r"(h3)
          : [m] "r"(b)
          : "cc", "memory");
        return high;
      }

      // r[0..n) += a[0..n) * b. Returns the carry limb. Each block forms its eight
      // limbs of the product along one chain, then works them into r along another.
      // The carry of the second stays out of the first, so that the next block's
      // product need not wait for it.
      static inline DataT AddMul1(DataT *r, const DataT *a, SizeT n, DataT b)
      {
        std::size_t blocks = n / 8, singles = n % 4;
        DataT high = 0, c = 0, t0, t1, t2, t3, t4, t5, t6, t7, h0, h1, h2, h3;
        __asm__ __volatile__(
          "cbz %[blocks], 2f\n"
          "1:\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[a]], #16\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "umulh %[h1], %[t1], %[m]\n\t"
          "mul %[t1], %[t1], %[m]\n\t"
          "umulh %[h2], %[t2], %[m]\n\t"
          "mul %[t2], %[t2], %[m]\n\t"
          "umulh %[h3], %[t3], %[m]\n\t"
          "mul %[t3], %[t3], %[m]\n\t"
          "adds %[t0], %[t0], %[high]\n\t"
          "adcs %[t1], %[t1], %[h0]\n\t"
          "adcs %[t2], %[t2], %[h1]\n\t"
          "adcs %[t3], %[t3], %[h2]\n\t"
          "mov %[high], %[h3]\n\t"
          "ldp %[t4], %[t5], [%[a]], #16\n\t"
          "ldp %[t6], %[t7], [%[a]], #16\n\t"
          "umulh %[h0], %[t4], %[m]\n\t"
          "mul %[t4], %[t4], %[m]\n\t"
          "umulh %[h1], %[t5], %[m]\n\t"
          "mul %[t5], %[t5], %[m]\n\t"
          "umulh %[h2], %[t6], %[m]\n\t"
          "mul %[t6], %[t6], %[m]\n\t"
          "umulh %[h3], %[t7], %[m]\n\t"
          "mul %[t7], %[t7], %[m]\n\t"
          "adcs %[t4], %[t4], %[high]\n\t"
          "adcs %[t5], %[t5], %[h0]\n\t"
          "adcs %[t6], %[t6], %[h1]\n\t"
          "adcs %[t7], %[t7], %[h2]\n\t"
          "adc %[high], %[h3], xzr\n\t"
          "cmp %[c], #1\n\t"
          "ldp %[h0], %[h1], [%[r]]\n\t"
          "adcs %[h0], %[h0], %[t0]\n\t"
          "adcs %[h1], %[h1], %[t1]\n\t"
          "stp %[h0], %[h1], [%[r]], #16\n\t"
          "ldp %[h2], %[h3], [%[r]]\n\t"
          "adcs %[h2], %[h2], %[t2]\n\t"
          "adcs %[h3], %[h3], %[t3]\n\t"
          "stp %[h2], %[h3], [%[r]], #16\n\t"
          "ldp %[h0], %[h1], [%[r]]\n\t"
          "adcs %[h0], %[h0], %[t4]\n\t"
          "adcs %[h1], %[h1], %[t5]\n\t"
          "stp %[h0], %[h1], [%[r]], #16\n\t"
          "ldp %[h2], %[h3], [%[r]]\n\t"
          "adcs %[h2], %[h2], %[t6]\n\t"
          "adcs %[h3], %[h3], %[t7]\n\t"
          "stp %[h2], %[h3], [%[r]], #16\n\t"
          "cset %[c], cs\n\t"
          "sub %[blocks], %[blocks], #1\n\t"
          "cbnz %[blocks], 1b\n\t"
          "add %[high], %[high], %[c]\n" // cannot overflow: the limb is below 2^64
          "2:\n\t"
          "tbz %[n], #2, 5f\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[a]], #16\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "umulh %[h1], %[t1], %[m]\n\t"
          "mul %[t1], %[t1], %[m]\n\t"
          "umulh %[h2], %[t2], %[m]\n\t"
          "mul %[t2], %[t2], %[m]\n\t"
          "umulh %[h3], %[t3], %[m]\n\t"
          "mul %[t3], %[t3], %[m]\n\t"
          "adds %[t0], %[t0], %[high]\n\t"
          "adcs %[t1], %[t1], %[h0]\n\t"
          "adcs %[t2], %[t2], %[h1]\n\t"
          "adcs %[t3], %[t3], %[h2]\n\t"
          "adc %[high], %[h3], xzr\n\t"
          "ldp %[h0], %[h1], [%[r]]\n\t"
          "adds %[h0], %[h0], %[t0]\n\t"
          "adcs %[h1], %[h1], %[t1]\n\t"
          "stp %[h0], %[h1], [%[r]], #16\n\t"
          "ldp %[h2], %[h3], [%[r]]\n\t"
          "adcs %[h2], %[h2], %[t2]\n\t"
          "adcs %[h3], %[h3], %[t3]\n\t"
          "stp %[h2], %[h3], [%[r]], #16\n\t"
          "adc %[high], %[high], xzr\n\t"
          "5:\n\t"
          "cbz %[singles], 4f\n"
          "3:\n\t"
          "ldr %[t0], [%[a]], #8\n\t"
          "ldr %[t1], [%[r]]\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "adds %[t0], %[t0], %[high]\n\t"
          "adc %[high], %[h0], xzr\n\t"
          "adds %[t1], %[t1], %[t0]\n\t"
          "str %[t1], [%[r]], #8\n\t"
          "adc %[high], %[high], xzr\n\t"
          "sub %[singles], %[singles], #1\n\t"
          "cbnz %[singles], 3b\n"
          "4:"
          : [high] "+&r"(high), [c] "+&r"(c), [r] "+&r"(r), [a] "+&r"(a), [blocks] "+&r"(blocks), [singles] "+&r"(singles),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3),
            [t4] "=&r"(t4), [t5] "=&r"(t5), [t6] "=&r"(t6), [t7] "=&r"(t7),
            [h0] "=&r"(h0), [h1] "=&r"(h1), [h2] "=&r"(h2), [h3] "=&r"(h3)
          : [m] "r"(b), [n] "r"((std::size_t)n)
          : "cc", "memory");
        return high;
      }

      // r[0..n) -= a[0..n) * b. Returns the borrow limb. Each block forms its eight
      // limbs of the product along one chain, then works them into r along another.
      // The borrow of the second stays out of the first, so that the next block's
      // product need not wait for it.
      static inline DataT SubMul1(DataT *r, const DataT *a, SizeT n, DataT b)
      {
        std::size_t blocks = n / 8, singles = n % 4;
        DataT high = 0, c = 0, t0, t1, t2, t3, t4, t5, t6, t7, h0, h1, h2, h3;
        __asm__ __volatile__(
          "cbz %[blocks], 2f\n"
          "1:\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[a]], #16\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "umulh %[h1], %[t1], %[m]\n\t"
          "mul %[t1], %[t1], %[m]\n\t"
          "umulh %[h2], %[t2], %[m]\n\t"
          "mul %[t2], %[t2], %[m]\n\t"
          "umulh %[h3], %[t3], %[m]\n\t"
          "mul %[t3], %[t3], %[m]\n\t"
          "adds %[t0], %[t0], %[high]\n\t"
          "adcs %[t1], %[t1], %[h0]\n\t"
          "adcs %[t2], %[t2], %[h1]\n\t"
          "adcs %[t3], %[t3], %[h2]\n\t"
          "mov %[high], %[h3]\n\t"
          "ldp %[t4], %[t5], [%[a]], #16\n\t"
          "ldp %[t6], %[t7], [%[a]], #16\n\t"
          "umulh %[h0], %[t4], %[m]\n\t"
          "mul %[t4], %[t4], %[m]\n\t"
          "umulh %[h1], %[t5], %[m]\n\t"
          "mul %[t5], %[t5], %[m]\n\t"
          "umulh %[h2], %[t6], %[m]\n\t"
          "mul %[t6], %[t6], %[m]\n\t"
          "umulh %[h3], %[t7], %[m]\n\t"
          "mul %[t7], %[t7], %[m]\n\t"
          "adcs %[t4], %[t4], %[high]\n\t"
          "adcs %[t5], %[t5], %[h0]\n\t"
          "adcs %[t6], %[t6], %[h1]\n\t"
          "adcs %[t7], %[t7], %[h2]\n\t"
          "adc %[high], %[h3], xzr\n\t"
          "cmp xzr, %[c]\n\t"
          "ldp %[h0], %[h1], [%[r]]\n\t"
          "sbcs %[h0], %[h0], %[t0]\n\t"
          "sbcs %[h1], %[h1], %[t1]\n\t"
          "stp %[h0], %[h1], [%[r]], #16\n\t"
          "ldp %[h2], %[h3], [%[r]]\n\t"
          "sbcs %[h2], %[h2], %[t2]\n\t"
          "sbcs %[h3], %[h3], %[t3]\n\t"
          "stp %[h2], %[h3], [%[r]], #16\n\t"
          "ldp %[h0], %[h1], [%[r]]\n\t"
          "sbcs %[h0], %[h0], %[t4]\n\t"
          "sbcs %[h1], %[h1], %[t5]\n\t"
          "stp %[h0], %[h1], [%[r]], #16\n\t"
          "ldp %[h2], %[h3], [%[r]]\n\t"
          "sbcs %[h2], %[h2], %[t6]\n\t"
          "sbcs %[h3], %[h3], %[t7]\n\t"
          "stp %[h2], %[h3], [%[r]], #16\n\t"
          "cset %[c], cc\n\t"
          "sub %[blocks], %[blocks], #1\n\t"
          "cbnz %[blocks], 1b\n\t"
          "add %[high], %[high], %[c]\n" // cannot overflow: the limb is below 2^64
          "2:\n\t"
          "tbz %[n], #2, 5f\n\t"
          "ldp %[t0], %[t1], [%[a]], #16\n\t"
          "ldp %[t2], %[t3], [%[a]], #16\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "umulh %[h1], %[t1], %[m]\n\t"
          "mul %[t1], %[t1], %[m]\n\t"
          "umulh %[h2], %[t2], %[m]\n\t"
          "mul %[t2], %[t2], %[m]\n\t"
          "umulh %[h3], %[t3], %[m]\n\t"
          "mul %[t3], %[t3], %[m]\n\t"
          "adds %[t0], %[t0], %[high]\n\t"
          "adcs %[t1], %[t1], %[h0]\n\t"
          "adcs %[t2], %[t2], %[h1]\n\t"
          "adcs %[t3], %[t3], %[h2]\n\t"
          "adc %[high], %[h3], xzr\n\t"
          "ldp %[h0], %[h1], [%[r]]\n\t"
          "subs %[h0], %[h0], %[t0]\n\t"
          "sbcs %[h1], %[h1], %[t1]\n\t"
          "stp %[h0], %[h1], [%[r]], #16\n\t"
          "ldp %[h2], %[h3], [%[r]]\n\t"
          "sbcs %[h2], %[h2], %[t2]\n\t"
          "sbcs %[h3], %[h3], %[t3]\n\t"
          "stp %[h2], %[h3], [%[r]], #16\n\t"
          "cinc %[high], %[high], cc\n\t"
          "5:\n\t"
          "cbz %[singles], 4f\n"
          "3:\n\t"
          "ldr %[t0], [%[a]], #8\n\t"
          "ldr %[t1], [%[r]]\n\t"
          "umulh %[h0], %[t0], %[m]\n\t"
          "mul %[t0], %[t0], %[m]\n\t"
          "adds %[t0], %[t0], %[high]\n\t"
          "adc %[high], %[h0], xzr\n\t"
          "subs %[t1], %[t1], %[t0]\n\t"
          "str %[t1], [%[r]], #8\n\t"
          "cinc %[high], %[high], cc\n\t"
          "sub %[singles], %[singles], #1\n\t"
          "cbnz %[singles], 3b\n"
          "4:"
          : [high] "+&r"(high), [c] "+&r"(c), [r] "+&r"(r), [a] "+&r"(a), [blocks] "+&r"(blocks), [singles] "+&r"(singles),
            [t0] "=&r"(t0), [t1] "=&r"(t1), [t2] "=&r"(t2), [t3] "=&r"(t3),
            [t4] "=&r"(t4), [t5] "=&r"(t5), [t6] "=&r"(t6), [t7] "=&r"(t7),
            [h0] "=&r"(h0), [h1] "=&r"(h1), [h2] "=&r"(h2), [h3] "=&r"(h3)
          : [m] "r"(b), [n] "r"((std::size_t)n)
          : "cc", "memory");
        return high;
      }
    }
  }
}
#endif

#endif

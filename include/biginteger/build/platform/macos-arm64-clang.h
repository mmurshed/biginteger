#pragma once
// Apple M1 Max, swept 2026-12-19 with the AArch64 limb kernels in place, then
// checked through the dispatcher against the previous profile. Builds without
// threads have their own floors, because the NTT has no parallel speedup there.
#if BIGMATH_LIMB_64 == 1
// Karatsuba beats schoolbook by 7 to 17% from 25 x 25.
#ifndef BIGMATH_CLASSIC_MULTIPLICATION_THRESHOLD
#define BIGMATH_CLASSIC_MULTIPLICATION_THRESHOLD 48
#endif
// Divide and conquer beats schoolbook division by 4 to 10% from 64 limbs.
#ifndef BIGMATH_DIV_BZ_MIN_B
#define BIGMATH_DIV_BZ_MIN_B 64
#endif
#ifndef BIGMATH_DC_DIV_THRESHOLD
#define BIGMATH_DC_DIV_THRESHOLD 48
#endif
// Swept 2026-12-20 with the assembly Toom-3 passes and squaring leaf: from
// these sizes the next split wins by 4 to 13%.
#ifndef BIGMATH_KARATSUBA_SQUARE_THRESHOLD
#define BIGMATH_KARATSUBA_SQUARE_THRESHOLD 40
#endif
#ifndef BIGMATH_SQR_TOOM3_THRESHOLD
#define BIGMATH_SQR_TOOM3_THRESHOLD 128
#endif
#ifndef BIGMATH_MUL_TOOM33_THRESHOLD
#define BIGMATH_MUL_TOOM33_THRESHOLD 140
#endif
#if BIGMATH_USE_THREADS
#ifndef BIGMATH_NTT_MULTIPLICATION_THRESHOLD
#define BIGMATH_NTT_MULTIPLICATION_THRESHOLD 704
#endif
#ifndef BIGMATH_NTT_SQUARE_THRESHOLD
#define BIGMATH_NTT_SQUARE_THRESHOLD 416
#endif
#ifndef BIGMATH_NTT_SQUARE_COLD_THRESHOLD
#define BIGMATH_NTT_SQUARE_COLD_THRESHOLD 704
#endif
#ifndef BIGMATH_DIV_NEWTON_MIN_B
#define BIGMATH_DIV_NEWTON_MIN_B 1408
#endif
#ifndef BIGMATH_DIV_NEWTON_NEAR2_MIN_B
#define BIGMATH_DIV_NEWTON_NEAR2_MIN_B 2816
#endif
#else
// Newton division is uneven in size: it slows down just past each power of
// two. The two Newton floors below were swept again on 2026-12-20, after its
// estimate products and leading block got cheaper. Newton wins from there on
// except for a few percent just past 2048 limbs (skewed) and 8192 limbs.
//
// From 769 limbs each, a product no longer fits the truncated transform and
// pays for the full one of 4096 points, which recursion beats by 7 to 34% up
// to 900 limbs.
#ifndef BIGMATH_NTT_SERIAL_BALANCED_MIN_LIMBS
#define BIGMATH_NTT_SERIAL_BALANCED_MIN_LIMBS 928
#endif
#ifndef BIGMATH_NTT_COLD_AREA_THRESHOLD
#define BIGMATH_NTT_COLD_AREA_THRESHOLD 589824
#endif
#ifndef BIGMATH_NTT_SQUARE_COLD_THRESHOLD
#define BIGMATH_NTT_SQUARE_COLD_THRESHOLD 976
#endif
// So that x * x reaches the square dispatcher up to the same size.
#ifndef BIGMATH_SMALL_SELF_SQUARE_MAX
#define BIGMATH_SMALL_SELF_SQUARE_MAX 975
#endif
#ifndef BIGMATH_NTT_HELD_MIN_LIMBS
#define BIGMATH_NTT_HELD_MIN_LIMBS 400
#endif
#ifndef BIGMATH_DIV_BLOCK_MIN_B
#define BIGMATH_DIV_BLOCK_MIN_B 2000
#endif
#ifndef BIGMATH_DIV_BLOCK_MAX_RATIO
#define BIGMATH_DIV_BLOCK_MAX_RATIO 3
#endif
#ifndef BIGMATH_DIV_NEWTON_MIN_B
#define BIGMATH_DIV_NEWTON_MIN_B 5000
#endif
#ifndef BIGMATH_DIV_NEWTON_SKEW_MIN_B
#define BIGMATH_DIV_NEWTON_SKEW_MIN_B 640
#endif
#ifndef BIGMATH_DIV_NEWTON_SKEW_MIN_QUOTIENT
#define BIGMATH_DIV_NEWTON_SKEW_MIN_QUOTIENT 3000
#endif
#ifndef BIGMATH_NEWTON_DC_HEAD
#define BIGMATH_NEWTON_DC_HEAD 1
#endif
#ifndef BIGMATH_DIV_NEWTON_NEAR2_MIN_B
#define BIGMATH_DIV_NEWTON_NEAR2_MIN_B 9000
#endif
#ifndef BIGMATH_DIV_QSIZED_MIN_QUOTIENT
#define BIGMATH_DIV_QSIZED_MIN_QUOTIENT 6400
#endif
#endif
#endif

/*
 * arm64: SSE2 on NEON, for minimap2's and abPOA's SSE2 code (as minimap2's
 * own arm64 build): minimap2's sse2neon, and what it lacks that abPOA uses.
 */
#ifndef ICACTUS_ARM_EMMINTRIN_H
#define ICACTUS_ARM_EMMINTRIN_H
#include "../../../vendor/minimap2/sse2neon/emmintrin.h"

static inline __attribute__((always_inline)) __m128i _mm_cmpeq_epi32(__m128i a, __m128i b) {
    return vreinterpretq_m128i_u32(vceqq_s32(vreinterpretq_s32_m128i(a), vreinterpretq_s32_m128i(b)));
}
#endif

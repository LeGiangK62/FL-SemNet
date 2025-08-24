#ifndef __SIMD_HELPER_H__
#define __SIMD_HELPER_H__

#include <complex.h>
#include "PHY/TOOLS/tools_defs.h"
#include <immintrin.h>

void m256i_16x16_monitor(__m256i vec);
void m256i_8x32_monitor(__m256i vec);

__m256i _mm256_switch_epi16(
    __m256i a, 
    __m256i b, 
    __m256i mask
);

__m256i multiplier_16x16_fixed(
    __m256i a, 
    __m256i b, 
    int frac_a, 
    int frac_b, 
    int frac_out
);

__m256i _mm256_mux4_16x16_epi16(
    __m256i a, 
    __m256i b, 
    __m256i c, 
    __m256i d, 
    __m256i sel
);

void float_complex_to_c16(
    const float complex *input,
    c16_t *output,
    int N,
    uint8_t fraction_size
);

void c16_to_float_complex(
    const c16_t *input,
    float complex *output,
    int N,
    uint8_t fraction_size
);

#endif

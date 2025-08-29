/*
* Licensed to the OpenAirInterface (OAI) Software Alliance under one or more
* contributor license agreements.  See the NOTICE file distributed with
* this work for additional information regarding copyright ownership.
* The OpenAirInterface Software Alliance licenses this file to You under
* the OAI Public License, Version 1.1  (the "License"); you may not use this file
* except in compliance with the License.
* You may obtain a copy of the License at
*
*      http://www.openairinterface.org/?page_id=698
*
* Unless required by applicable law or agreed to in writing, software
* distributed under the License is distributed on an "AS IS" BASIS,
* WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
* See the License for the specific language governing permissions and
* limitations under the License.
*-------------------------------------------------------------------------------
* For more information about the OpenAirInterface (OAI) Software Alliance:
*      contact@openairinterface.org
*/

#include "PHY/TOOLS/simd_helper.h"

/**
 * Debug the contents of a 256-bit vector of 16-bit integers in a readable format.
 *
 * The 16 elements are stored in the array 'values' and then printed to stdout
 * with their index 'i' and value 'values[i]'.
 *
 * The output is newline-separated.
 *
 * @param vec: the 256-bit vector to be printed
 */
inline void m256i_16x16_monitor(__m256i vec) {
    int16_t values[16];

    // Store the 256-bit vector into the array
    _mm256_storeu_si256((__m256i*)values, vec);

    for (int i = 0; i < 16; i++) {
        printf("x[%d] = %6d \n", i, (int)values[i]);
    }
    printf("\n");
}

/**
 * Debug the contents of a 256-bit vector of 32-bit unsigned integers in a readable format.
 *
 * The 8 elements are stored in the array 'values' and then printed to stdout
 * as hexadecimal with their index 'i' and value 'values[i]'.
 *
 * The output is newline-separated.
 *
 * @param vec: the 256-bit vector to be printed
 */

inline void m256i_8x32_monitor(__m256i vec) {
    uint32_t values[8];

    // Store the 256-bit vector into the array
    _mm256_storeu_si256((__m256i*)values, vec);

    printf("x = ");
    for (int i = 0; i < 8; i++) {
        printf("%8x ", values[i]);
    }
    printf("\n");
}

/**
 * Selects elements from two __m256i vectors 'a' and 'b' based on the corresponding element of the selector 'mask'.
 * If the sign bit (MSB) of the selector is 1, the element from 'b' is chosen, otherwise the element from 'a' is chosen.
 * The resulting elements are combined into a single __m256i vector and returned.
 *
 * @param a: first input vector
 * @param b: second input vector
 * @param mask: selector vector
 * @return: resulting vector with selected elements
 */
// __m256i _mm256_switch_epi16(__m256i a, __m256i b, __m256i mask) {
//     // Extract sign bits (MSB) -> all bits = 1 if negative, else 0
//     __m256i select_b = _mm256_srai_epi16(mask, 15);  // Arithmetic right shift by 15 bits

//     // Invert the selector to get elements to keep from 'a'
//     __m256i select_a = _mm256_xor_si256(select_b, _mm256_set1_epi16(0xFFFF));

//     // Selectively zero out elements not chosen
//     __m256i a_selected = _mm256_and_si256(a, select_a);
//     __m256i b_selected = _mm256_and_si256(b, select_b);

//     // Combine
//     return _mm256_or_si256(a_selected, b_selected);
// }

__m256i _mm256_switch_epi16(__m256i a, __m256i b, __m256i mask) {
    // Generate blend mask (no need for separate XOR)
    __m256i blend_mask = _mm256_srai_epi16(mask, 15);  // 0xFFFF if mask < 0, else 0x0000

    // Blend using mask (equivalent to (a & ~mask) | (b & mask))
    return _mm256_blendv_epi8(a, b, blend_mask);
}

__m256i multiplier_16x16_fixed(
    __m256i a, 
    __m256i b, 
    int frac_a, 
    int frac_b, 
    int frac_out
) {
    // Unpack low and high 8 elements to 32-bit integers
    __m256i a_lo = _mm256_cvtepi16_epi32(_mm256_extracti128_si256(a, 0));
    __m256i a_hi = _mm256_cvtepi16_epi32(_mm256_extracti128_si256(a, 1));
    __m256i b_lo = _mm256_cvtepi16_epi32(_mm256_extracti128_si256(b, 0));
    __m256i b_hi = _mm256_cvtepi16_epi32(_mm256_extracti128_si256(b, 1));

    // Multiply to get 32-bit products
    __m256i prod_lo = _mm256_mullo_epi32(a_lo, b_lo);
    __m256i prod_hi = _mm256_mullo_epi32(a_hi, b_hi);

    // Compute total fractional bits and required shift
    const int shift = (frac_a + frac_b) - frac_out;

    if (shift > 0) {
        // Add rounding before right shift
        __m256i round_const = _mm256_set1_epi32(1 << (shift - 1));
        prod_lo = _mm256_add_epi32(prod_lo, round_const);
        prod_hi = _mm256_add_epi32(prod_hi, round_const);

        // Right shift to target fixed-point precision
        prod_lo = _mm256_srai_epi32(prod_lo, shift);
        prod_hi = _mm256_srai_epi32(prod_hi, shift);
    } else if (shift < 0) {
        // Left shift if output has more fractional bits than product
        prod_lo = _mm256_slli_epi32(prod_lo, -shift);
        prod_hi = _mm256_slli_epi32(prod_hi, -shift);
    }
    // If shift == 0, no shift needed

    // Pack back to 16-bit signed integers with saturation
    __m256i packed = _mm256_packs_epi32(prod_lo, prod_hi);

    return _mm256_permute4x64_epi64(packed, _MM_SHUFFLE(3, 1, 2, 0));;
}

/**
 * Selects 16-bit signed integer elements from four __m256i vectors 'a', 'b', 'c', and 'd'
 * based on the 2-bit selector 'sel'. The selector is interpreted as follows:
 *      sel&1 == 0: select from 'a' and 'b'
 *      sel&1 == 1: select from 'c' and 'd'
 *      sel&2 == 0: select from the first half (even indices)
 *      sel&2 == 2: select from the second half (odd indices)
 *
 * @param a: first input vector
 * @param b: second input vector
 * @param c: third input vector
 * @param d: fourth input vector
 * @param sel: 2-bit selector vector
 * @return: resulting vector with selected elements
 */
__m256i _mm256_mux4_16x16_epi16(
    __m256i a, 
    __m256i b, 
    __m256i c, 
    __m256i d, 
    __m256i sel
) {
    __m256i bit0 = _mm256_and_si256(sel, _mm256_set1_epi16(0x0001));
    __m256i bit1 = _mm256_and_si256(sel, _mm256_set1_epi16(0x0002));

    __m256i mask0 = _mm256_cmpeq_epi16(bit0, _mm256_setzero_si256());
    __m256i mask1 = _mm256_cmpeq_epi16(bit1, _mm256_setzero_si256());

    __m256i low = _mm256_switch_epi16(b, a, mask0);
    __m256i high = _mm256_switch_epi16(d, c, mask0);

    return _mm256_switch_epi16(high, low, mask1);
}

void float_complex_to_c16(
    const float complex *input,
    c16_t *output,
    int N,
    uint8_t fraction_size
) {
    // Inverse scaling factor: multiply by (1 << fraction_size)
    const float scale = (float)(1 << fraction_size);
    const __m256 scale_vec = _mm256_set1_ps(scale);
    const __m256 min_vec = _mm256_set1_ps(-32768.0f);
    const __m256 max_vec = _mm256_set1_ps(32767.0f);
	__m256i perm_packed_idx =_mm256_setr_epi32(0, 1, 4, 5, 2, 3, 6, 7);
	
    // Vectorized loop: process 8 complex numbers (16 floats) at a time
    int i = 0;
    for (; i <= N - 8; i += 8) {
        // Load 8 complex numbers (16 floats: real0, imag0, real1, imag1, ...)
        __m256 vec_f32_1 = _mm256_loadu_ps((const float*)&input[i]);     // First 8 floats
        __m256 vec_f32_2 = _mm256_loadu_ps((const float*)&input[i + 4]); // Next 8 floats

        // Apply scaling
        vec_f32_1 = _mm256_mul_ps(vec_f32_1, scale_vec);
        vec_f32_2 = _mm256_mul_ps(vec_f32_2, scale_vec);

        // Clamp to prevent overflow
        vec_f32_1 = _mm256_min_ps(_mm256_max_ps(vec_f32_1, min_vec), max_vec);
        vec_f32_2 = _mm256_min_ps(_mm256_max_ps(vec_f32_2, min_vec), max_vec);

        // Convert to int32_t with rounding
        __m256i vec_i32_1 = _mm256_cvtps_epi32(_mm256_round_ps(vec_f32_1, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC));
        __m256i vec_i32_2 = _mm256_cvtps_epi32(_mm256_round_ps(vec_f32_2, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC));

        // Pack to int16_t
        __m256i packed = _mm256_packs_epi32(vec_i32_1, vec_i32_2);

        // Shuffle to correct order
        packed = _mm256_permutevar8x32_epi32(packed, perm_packed_idx);

        // Store to output
        _mm256_store_si256((__m256i*)&output[i], packed);
    }

    // Handle remaining elements
    for (; i < N; i++) {
        float r_part = crealf(input[i]) * scale;
        float i_part = cimagf(input[i]) * scale;
        output[i].r = (int16_t)fminf(fmaxf(roundf(r_part), -32768.0f), 32767.0f);
        output[i].i = (int16_t)fminf(fmaxf(roundf(i_part), -32768.0f), 32767.0f);
    }
}

void c16_to_float_complex(
    const c16_t *input,
    float complex *output,
    int N,
    uint8_t fraction_size
) {
    const float scale = 1.0f / (1 << fraction_size);
    const __m256 scale_vec = _mm256_set1_ps(scale);

    // Vectorized loop: process 4 complex numbers (8 int16_t) at a time
    int i;
    for (i = 0; i <= N - 4; i += 4) {
        // Load 8 int16_t (4 complex numbers)
        __m128i vec = _mm_load_si128((const __m128i*)&input[i]);

        // Sign-extend 8 int16_t to 8 int32_t
        __m256i vec_i32 = _mm256_cvtepi16_epi32(vec);

        // Convert to float (single-precision)
        __m256 vec_f32 = _mm256_cvtepi32_ps(vec_i32);

        // Apply scaling
        vec_f32 = _mm256_mul_ps(vec_f32, scale_vec);

        // Store to output in float complex format (interleaved real, imag)
        _mm256_storeu_ps((float*)&output[i], vec_f32);
    }

    // Scalar loop for remaining elements
    for (; i != N; i++) {
        output[i] = (input[i].r * scale) + (input[i].i * scale) * I;
	}
}
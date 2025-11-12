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

#include "PHY/NR_UE_TRANSPORT/nr_soft_bit_demapper.h"

#define LLR_FRACTION 4

extern const int EQUALIZER_FRACTION;
// #define DEBUG_LLR 1

void qpsk_llr_demapper(
	int32_t *input_symbol, 
	uint32_t N_RE,
	int16_t output_llr[N_RE << 1] // order is 2
) {
	for (uint32_t i = 0; i < N_RE; i += 8) {
		__m256i in_vector = _mm256_loadu_si256((__m256i *)&input_symbol[i]);
		in_vector = _mm256_srai_epi16(in_vector, (EQUALIZER_FRACTION - 1 - LLR_FRACTION)); // each I and Q
		_mm256_store_si256((__m256i *)&output_llr[i << 1], in_vector);
	}
}

void qam16_llr_demapper(
	int32_t *input_symbol, 
	uint32_t N_RE,
	int16_t gain,
	int16_t output_llr[N_RE << 2] // order is 4
) {
	// 648 = 2/sqrt(10) with fraction is EQUALIZER_FRACTION
	const __m256i threshold = _mm256_set1_epi16(648); 
	const __m256i scale = _mm256_set1_epi16(324); // 1/sqrt(10) * 2^EQUALIZER_FRACTION
	__m256i normalize_factor = _mm256_set1_epi16(gain);
	normalize_factor = multiplier_16x16_fixed(
		normalize_factor, 
		scale, 
		0, 
		EQUALIZER_FRACTION, 
		0
	);

	const __m256i swap_llr_indices = _mm256_setr_epi32(0, 1, 4, 5, 2, 3, 6, 7);

	for (uint32_t i = 0; i < N_RE; i += 8) {
		__m256i in_vector = _mm256_loadu_si256((__m256i *)&input_symbol[i]);
		#ifdef DEBUG_LLR
			m256i_16x16_monitor(in_vector);
		#endif

		// get sign and absolute value
		__m256i sym_sign = _mm256_sign_epi16(scale, in_vector);
		__m256i sym_abs = _mm256_abs_epi16(in_vector);

		__m256i region_bitmap = _mm256_cmpgt_epi16(sym_abs, threshold);

		// LLR1: sym - sign(sym)/sqrt(10) or 0.5*sym
		__m256i term_1 = _mm256_sub_epi16(in_vector, sym_sign);
		__m256i term_2 = _mm256_srai_epi16(in_vector, 1);
		__m256i llr_1 = _mm256_switch_epi16(term_2, term_1, region_bitmap);

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(term_1);
			m256i_16x16_monitor(term_2);
			m256i_16x16_monitor(llr_1);
		#endif

		// LLR2: -0.5*abs(sym) + 1/sqrt(10)
		__m256i term_3 = _mm256_srai_epi16(sym_abs, 1);
		__m256i llr_2 = _mm256_sub_epi16(scale, term_3);

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(llr_2);
		#endif

        // Normalize LLR1 and LLR2 by 1/sqrt(10) using fixed-point multiply
		llr_1 = multiplier_16x16_fixed(
			llr_1, 
			normalize_factor, 
			EQUALIZER_FRACTION, 
			0, 
			LLR_FRACTION
		); // [a0,a1,a2,a3, ..., a14,a15]
		
		llr_2 = multiplier_16x16_fixed(
			llr_2, 
			normalize_factor, 
			EQUALIZER_FRACTION, 
			0, 
			LLR_FRACTION
		); // [b0,b1,b2,b3, ..., b14,b15]

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(llr_1);
			m256i_16x16_monitor(llr_2);
		#endif	

		llr_1 = _mm256_permutevar8x32_epi32(llr_1, swap_llr_indices); // a0 a1 a4 a5 || a2 a3 a6 a7
		llr_2 = _mm256_permutevar8x32_epi32(llr_2, swap_llr_indices); // b0 b1 b4 b5 || b2 b3 b6 b7

        // Interleave llr_1 and llr_2
        __m256i interleaved_lo = _mm256_unpacklo_epi32(llr_1, llr_2); // a0 b0 a1 b1 a2 b2 a3 b3
        __m256i interleaved_hi = _mm256_unpackhi_epi32(llr_1, llr_2); // a4 b4 a5 b5 a6 b6 a7 b7
		
        // Store to output
        _mm256_store_si256((__m256i*)&output_llr[(i << 2)], interleaved_lo);
        _mm256_store_si256((__m256i*)&output_llr[(i << 2) + 16], interleaved_hi);
	}
}

void qam64_llr_demapper(
	int32_t *input_symbol, 
	uint32_t N_RE,
	int16_t gain,
	int16_t output_llr[N_RE*6] // order is 6
) {
	const __m256i zeros = _mm256_set1_epi32(0);

	const __m256i scale = _mm256_set1_epi16(158); // 1/sqrt(42) * 2^EQUALIZER_FRACTION

	__m256i normalize_factor = _mm256_set1_epi16((int32_t)gain);
	normalize_factor = multiplier_16x16_fixed(
		normalize_factor, 
		scale, 
		0, 
		EQUALIZER_FRACTION, 
		0
	);

	// (2, 4, 6)/sqrt(10) with fraction is EQUALIZER_FRACTION
	const __m256i threshold_2 = _mm256_set1_epi16(316); 
	const __m256i threshold_4 = _mm256_set1_epi16(632);
	const __m256i threshold_6 = _mm256_set1_epi16(948);

	const __m256i factor_1p5 = _mm256_set1_epi16(1536); // 1.5 * 2^EQUALIZER_FRACTION

	const __m256i linear_factor_3 = _mm256_set1_epi16(474); // 3/sqrt(42)
	const __m256i linear_factor_5 = _mm256_set1_epi16(790); // 5/sqrt(42)

	const __m256i indices = _mm256_setr_epi32(0, 1, 2, 4, 5, 6, 3, 7);

	const __m256i swap_in_index = _mm256_setr_epi32(0, 1, 4, 5, 2, 3, 6, 7);
	
	uint32_t i;
	for (i = 0; i+8 < N_RE; i += 8) {
		__m256i in_vector = _mm256_loadu_si256((__m256i *)&input_symbol[i]);
		#ifdef DEBUG_LLR
			m256i_16x16_monitor(in_vector);
		#endif

		// get sign and absolute value
		__m256i sym_abs = _mm256_abs_epi16(in_vector);

		// --------------------------------------------------------------------------------
		// --- LLR 1 formular
		// ---
		__m256i signed_factor_3 = _mm256_sign_epi16(linear_factor_3, in_vector);
		__m256i signed_factor_2 = _mm256_sign_epi16(threshold_2, in_vector);
		__m256i signed_factor_1 = _mm256_sign_epi16(scale, in_vector);

		// 2*(x - sign(x)*3/sqrt(42));
		__m256i term_1 = _mm256_sub_epi16(in_vector, signed_factor_3);
		term_1 = _mm256_slli_epi16(term_1, 1);

		// 1.5*(x - sign(x)*2/sqrt(42));
		__m256i term_2 = _mm256_sub_epi16(in_vector, signed_factor_2);
		term_2 = multiplier_16x16_fixed(
			term_2, 
			factor_1p5, 
			EQUALIZER_FRACTION, 
			EQUALIZER_FRACTION, 
			EQUALIZER_FRACTION
		);

		// (x - sign(x)*1/sqrt(42));
		__m256i term_3 = _mm256_sub_epi16(in_vector, signed_factor_1);

		// 0.5*x
		__m256i term_4 = _mm256_srai_epi16(in_vector, 1);

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(term_1);
			m256i_16x16_monitor(term_2);
			m256i_16x16_monitor(term_3);
			m256i_16x16_monitor(term_4);
		#endif
		
		// LLR 1 selector: 0 (<=2), 1 (>2 <=4), 2 (>4 <=6), 3 (>6)
		__m256i greater_2 = _mm256_cmpgt_epi16(sym_abs, threshold_2);
		__m256i greater_4 = _mm256_cmpgt_epi16(sym_abs, threshold_4);
		__m256i greater_6 = _mm256_cmpgt_epi16(sym_abs, threshold_6);

		// overwrite to center terms
		term_2 = _mm256_switch_epi16(term_2, term_1, greater_6);
		term_3 = _mm256_switch_epi16(term_4, term_3, greater_2);

		__m256i llr_1 = _mm256_switch_epi16(term_3, term_2, greater_4);

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(term_2);
			m256i_16x16_monitor(term_3);
			m256i_16x16_monitor(llr_1);
		#endif		

		// --------------------------------------------------------------------------------
		// --- LLR 2 formular
		// ---
		// -abs(x) + 5/sqrt(42)
		term_1 = _mm256_sub_epi16(linear_factor_5, sym_abs);

		// -0.5*abs(x) + 2/sqrt(42)
		term_2 = _mm256_srai_epi16(sym_abs, 1);
		term_2 = _mm256_sub_epi16(threshold_2, term_2);
		
		// -abs(x) + 3/sqrt(42)
		term_3 = _mm256_sub_epi16(linear_factor_3, sym_abs);

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(term_1);
			m256i_16x16_monitor(term_2);
			m256i_16x16_monitor(term_3);
		#endif	

		// overwrite to center terms
		term_2 = _mm256_switch_epi16(term_3, term_2, greater_2);
		__m256i llr_2 = _mm256_switch_epi16(term_2, term_1, greater_6);

		#ifdef DEBUG_LLR
			m256i_16x16_monitor(term_2);
			m256i_16x16_monitor(llr_2);
		#endif			

		// --------------------------------------------------------------------------------
		// --- LLR 3 formular
		// ---
		// -0.5*abs(x) + 3/sqrt(42)
		sym_abs = _mm256_srai_epi16(sym_abs, 1);
		term_1 = _mm256_sub_epi16(linear_factor_3, sym_abs);

		// 0.5*abs(x) - 1/sqrt(42)
		term_2 = _mm256_sub_epi16(sym_abs, scale);
		__m256i llr_3 = _mm256_switch_epi16(term_2, term_1, greater_4);
		#ifdef DEBUG_LLR
			m256i_16x16_monitor(term_1);
			m256i_16x16_monitor(term_2);

			m256i_16x16_monitor(llr_1);
			m256i_16x16_monitor(llr_2);
			m256i_16x16_monitor(llr_3);
		#endif

		// Normalize output LLRs
		llr_1 = multiplier_16x16_fixed(
			llr_1, 
			normalize_factor, 
			EQUALIZER_FRACTION, 
			0, 
			LLR_FRACTION
		);

		llr_2 = multiplier_16x16_fixed(
			llr_2, 
			normalize_factor, 
			EQUALIZER_FRACTION, 
			0, 
			LLR_FRACTION
		);

		llr_3 = multiplier_16x16_fixed(
			llr_3, 
			normalize_factor, 
			EQUALIZER_FRACTION, 
			0, 
			LLR_FRACTION
		);

		// --------------------------------------------------------------------------------
        // --- Round robin output
		// ---
		// --- a0 a1 ... a7 |
		// --- b0 b1 ... b7 |-> a0 b0 c0 a1 b1 c1, ... a7 b7 c7
		// --- c0 c1 ... c7 |
		// --

		#ifdef DEBUG_LLR
			m256i_8x32_monitor(llr_1);
			m256i_8x32_monitor(llr_2);
			m256i_8x32_monitor(llr_3);
		#endif

		// x0 x1 x4 x5 || x2 x3 x6 x7
		llr_1 = _mm256_permutevar8x32_epi32(llr_1, swap_in_index); 
		llr_2 = _mm256_permutevar8x32_epi32(llr_2, swap_in_index);
		llr_3 = _mm256_permutevar8x32_epi32(llr_3, swap_in_index);

		// [a0,a1],[b0,b1], ..., [a6,a7],[b6,b7] -> a0 b0, a1 b1, a2 b2, a3 b3
        __m256i interleaved_ab_lo = _mm256_unpacklo_epi32(llr_1, llr_2); 
		// [a8,a9],[b8,b9], ..., [a14,a15],[b14,b15] -> a4 b4, a5 b5, a6 b6, a7 b7
        __m256i interleaved_ab_hi = _mm256_unpackhi_epi32(llr_1, llr_2);

		#ifdef DEBUG_LLR
			m256i_8x32_monitor(interleaved_ab_lo);
			m256i_8x32_monitor(interleaved_ab_hi);
		#endif

		// expand lower 4 lanes llr 3 into a 64-bit vector
		__m256i c_lo = _mm256_unpacklo_epi32(llr_3, zeros); // c0, 0, c1, 0, c2, 0, c3, 0
		__m256i c_hi = _mm256_unpackhi_epi32(llr_3, zeros); // c4, 0, c5, 0, c6, 0, c7, 0
		#ifdef DEBUG_LLR
			m256i_8x32_monitor(c_lo);
			m256i_8x32_monitor(c_hi);
		#endif

		// ---
		// output part 1
		// ---
		interleaved_ab_lo = _mm256_permutevar8x32_epi32(interleaved_ab_lo, swap_in_index); // a0 b0, a2 b2, a1 b1, a3 b3
		c_lo = _mm256_permutevar8x32_epi32(c_lo, swap_in_index); // c0, 0, c2, 0, c1, 0, c3, 0

		term_1 = _mm256_unpacklo_epi64(interleaved_ab_lo, c_lo); // a0 b0 c0 0, a1 b1 c1 0
		term_2 = _mm256_unpackhi_epi64(interleaved_ab_lo, c_lo); // a2 b2 c2 0, a3 b3 c3 0

		// overwrite
		term_1 = _mm256_permutevar8x32_epi32(term_1, indices); // a0 b0 c0 a1 b1 c1 0, 0
		term_2 = _mm256_permutevar8x32_epi32(term_2, indices); // a2 b2 c2 a3 b3 c3 0, 0

		#ifdef DEBUG_LLR
			m256i_8x32_monitor(term_1);
			m256i_8x32_monitor(term_2);
		#endif

		_mm256_storeu_si256((__m256i*)&output_llr[6*i], term_1);
		_mm256_storeu_si256((__m256i*)&output_llr[6*i + 6*2], term_2);

		// ---
		// output part 2
		// ---
		interleaved_ab_hi = _mm256_permutevar8x32_epi32(interleaved_ab_hi, swap_in_index); // a4 b4, a6 b6, a5 b5, a7 b7	
		c_hi = _mm256_permutevar8x32_epi32(c_hi, swap_in_index); // c4, 0, c6, 0, c5, 0, c7, 0			

		term_3 = _mm256_unpacklo_epi64(interleaved_ab_hi, c_hi); // a4 b4 c4 0, a5 b5 c5 0
		term_4 = _mm256_unpackhi_epi64(interleaved_ab_hi, c_hi); // a6 b6 c6 0, a7 b7 c7 0

		term_3 = _mm256_permutevar8x32_epi32(term_3, indices); // a4 b4 c4 a5 b5 c5 0, 0
		term_4 = _mm256_permutevar8x32_epi32(term_4, indices); // a6 b6 c6 a7 b7 c7 0, 0

		#ifdef DEBUG_LLR
			m256i_8x32_monitor(term_3);
			m256i_8x32_monitor(term_4);
		#endif		

		_mm256_storeu_si256((__m256i*)&output_llr[6*i + 6*4], term_3);
		_mm256_storeu_si256((__m256i*)&output_llr[6*i + 6*6], term_4);
	}
}

void nr_soft_bit_demapper(
	int32_t *source_data,
    uint8_t  Qm,
	uint32_t N_RE,
	int16_t gain,
    int16_t sink_llr[Qm*N_RE]
) {
  	switch(Qm) {
		case 2:
			qpsk_llr_demapper(
				source_data, 
				N_RE, 
				sink_llr
			);
			break;
		case 4:
			qam16_llr_demapper(
				source_data,
				N_RE,
				gain,
				sink_llr
			);
			break;
		case 6:
			qam64_llr_demapper(
				source_data, 
				N_RE, 
				gain,
				sink_llr
			);
			break;
		// case 8:
		// 	nr_256qam_llr(source_data, ul_ch_mag, ul_ch_magb, ul_ch_magc, sink_llr, N_RE);
		// 	break;
		default:
			AssertFatal(false, "nr_slsch_compute_llr: invalid Qm value, Qm = %d\n", Qm);
			break;
  	}
}
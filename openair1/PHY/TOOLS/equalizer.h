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

/*! \file PHY/TOOLS/equalizer.h
 * \brief Top-level routines for equalizer functions
 * \author
 * \date 2025
 * \note
 * \warning
 */

#ifndef __EQUALIZER_H__
#define __EQUALIZER_H__

#include "PHY/TOOLS/tools_defs.h"
#include "PHY/sse_intrin.h"
#include "T.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include <linux/version.h>
#if defined RHEL_RELEASE_CODE
#include <cblas/cblas.h>
#else
#include <cblas.h>
#endif
#include <lapacke_utils.h>
#include <lapacke.h>
#include "PHY/TOOLS/simd_helper.h"

void matrix_multiplier_unit(
    float complex* A, 
    float complex* B, 
    int rows_A, 
    int col_A, 
    int rows_B, 
    int col_B, 
    float complex* output
);

void matrix_conjugate_transpose(
	const float complex *A, 
	float complex *B,
	int row, 
	int colmn
);

void setup_mmse_core(
	int num_of_anten, 
	int num_of_layer, 
	float complex *A, 
	float noise_var, 
	float complex *output
);

void matrix_linear_eq_solver(
	int N, 
	int M, 
	float complex* A, 
	float complex* B, 
	float complex* X
);

void compute_weight(
	float complex* H, 
	int num_of_anten, 
	int num_of_layer, 
	float noise_var, 
	float complex* W_MMSE
);

void symbol_detector(
    int number_of_layer,
    int number_of_anten,
    int total_re_count,
    int output_fraction,
	float complex **W,
    float complex **rx_data,
	c16_t output[][total_re_count]
);

void equalizer_mmse(
	int total_re_count,
	int num_of_layer,
	int num_of_anten,
	int noise_var,

	int input_fraction,
	int output_fraction,
	
	c16_t rx_data[][total_re_count],
	c16_t channel_data[][total_re_count],
	c16_t output[][total_re_count]
);

#endif /* __EQUALIZER_H__ */
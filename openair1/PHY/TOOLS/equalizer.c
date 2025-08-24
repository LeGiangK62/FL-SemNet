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

/*! \file PHY/TOOLS/equalizer.c
 * \brief Top-level routines for equalizer functions
 * \author
 * \date 2025
 * \version 0.1
 * \note
 * \warning
 */

#include "PHY/TOOLS/equalizer.h"

void matrix_multiplier_unit(
    float complex* A, 
    float complex* B, 
    int rows_A, 
    int col_A, 
    int rows_B, 
    int col_B, 
    float complex* output
) {
    CBLAS_TRANSPOSE transa = CblasNoTrans;
    CBLAS_TRANSPOSE transb = CblasNoTrans;
    int rows_opA = rows_A; // Number of rows in op(A) and in C
    int col_opB = col_B;   // Number of columns of op(B) and in C
    int col_opA = col_A;   // Number of columns in op(A) and rows in op(B)
    float complex alpha = 1.0;
    float complex beta = 0.0;
    int lda = rows_A;
    int ldb = rows_B;
    int ldc = rows_A;

    cblas_cgemm(
		CblasColMajor, transa, transb, rows_opA, col_opB, col_opA, &alpha, 
        A, lda, B, ldb, &beta, output, ldc
	);
}

void matrix_conjugate_transpose(
	const float complex *A, 
	float complex *B,
	int row, 
	int colmn
) {
	// Input validation
	if (!A || !B || row == 0 || colmn == 0) {
		return;
	}

	// Conjugate transpose: B = A^H
	for (int i = 0; i != row; i++) {
		for (int j = 0; j != colmn; j++) {
			B[j * row + i] = conj(A[i * colmn + j]);
		}
	}
}

void setup_mmse_core(
    int num_of_anten, 
    int num_of_layer, 
    float complex *A, 
    float noise_var, 
    float complex *output
) {
    // Compute C = A^H * A + noise_var * I
    // A is num_of_anten x num_of_layer (row-major)
    // C and output are num_of_layer x num_of_layer (row-major)

    // CBLAS parameters
    CBLAS_ORDER order = CblasRowMajor;
    CBLAS_TRANSPOSE transa = CblasConjTrans; // Conjugate transpose of A
    CBLAS_TRANSPOSE transb = CblasNoTrans;   // No transpose for A
    int rows_opA = num_of_layer;             // Rows of op(A) = A^H (num_of_layer)
    int col_opB = num_of_layer;             // Columns of op(B) = A (num_of_layer)
    int col_opA = num_of_anten;             // Columns of op(A) = A^H, rows of op(B) = A
    float complex alpha = 1.0;				// Scaling factor for A^H * A
    float complex beta = 1.0;      			// Scaling factor for C

    // Leading dimensions (row-major)
    int lda = num_of_layer;                  // Leading dimension of A (num_of_anten x num_of_layer)
    int ldb = num_of_layer;                  // Leading dimension of B = A
    int ldc = num_of_layer;                  // Leading dimension of C (num_of_layer x num_of_layer)

    // Allocate temporary matrix C (num_of_layer x num_of_layer)
    float complex *C = calloc(ldc * ldc, sizeof(float complex));
    if (!C) {
        // Handle allocation failure
        return;
    }

    // Initialize C with noise_var on the diagonal (noise_var * I)
    for (int i = 0; i != ldc; i++) {
        C[i * ldc + i] = noise_var * (1.0 + 0.0 * I);
    }

    // Compute C = alpha * A^H * A + beta * C
    cblas_cgemm(
        order, transa, transb, rows_opA, col_opB, col_opA, &alpha, 
        A, lda, A, ldb, &beta, C, ldc
    );

    // Copy result to output
    memcpy(output, C, num_of_layer * num_of_layer * sizeof(float complex));

    // Free temporary matrix
    free(C);
}

 // Solves AX = B, where A is N x N, B is N x M, and X is N x M
void matrix_linear_eq_solver(
	int N, 
	int M, 
	float complex* A, 
	float complex* B, 
	float complex* X
) {
    int n = N;       // Size of A (rows and columns)
    int lda = N;     // Leading dimension of A (row-major)
    int ldb = M;     // Leading dimension of B (row-major, number of columns)
    int nrhs = M;    // Number of right-hand side vectors (columns of B)
    char transa = 'N'; // No transpose
    int* IPIV = malloc(N * sizeof(int));
    if (!IPIV) {
        fprintf(stderr, "Memory allocation failed for IPIV\n");
        return;
    }

    // Compute LU factorization of A
    int info = LAPACKE_cgetrf(LAPACK_ROW_MAJOR, n, n, A, lda, IPIV);
    if (info != 0) {
        fprintf(stderr, "LAPACKE_cgetrf failed with info = %d\n", info);
        free(IPIV);
        return;
    }

    // Solve AX = B, overwriting B with X
    info = LAPACKE_cgetrs(LAPACK_ROW_MAJOR, transa, n, nrhs, A, lda, IPIV, B, ldb);
    if (info != 0) {
        fprintf(stderr, "LAPACKE_cgetrs failed with info = %d\n", info);
        free(IPIV);
        return;
    }

    // Copy solution to output
    memcpy(X, B, N * M * sizeof(float complex));

    free(IPIV);
}

void compute_weight(
	float complex* H, 
	int num_of_anten, 
	int num_of_layer, 
	float noise_var, 
	float complex* W_MMSE
) {
	float complex* H_hermH_sigmaI = malloc(num_of_layer*num_of_layer*sizeof(float complex));
	float complex* H_hermitian =  malloc(num_of_layer*num_of_anten*sizeof(float complex));

	setup_mmse_core(num_of_anten, num_of_layer, H, noise_var, H_hermH_sigmaI);

	matrix_conjugate_transpose(
		H, 
		H_hermitian, 
		num_of_anten, 
		num_of_layer
	);

	matrix_linear_eq_solver(
		num_of_layer, 
		num_of_anten,
		H_hermH_sigmaI, 
		H_hermitian, 
		W_MMSE
	);

	free(H_hermH_sigmaI);
	free(H_hermitian);
}

void symbol_detector(
    int number_of_layer,
    int number_of_anten,
    int total_re_count,
    int output_fraction,
	float complex **W, // layer x anten x re
    float complex **rx_data, // anten x 1 x re
	c16_t output[][total_re_count] // layer x re
) {
	uint16_t re_idx, ant_idx, layer_idx;

	float complex *data_buffer = malloc(number_of_anten*sizeof(float complex)); // anten x 1
	float complex *W_buffer = malloc(number_of_layer*number_of_anten*sizeof(float complex)); // layer x anten
	
	float complex *out_buffer = malloc(number_of_layer*sizeof(float complex));
	float complex **out_float = malloc(number_of_layer*sizeof(float complex));

	for (int i = 0; i != number_of_layer; i++) {
		out_float[i] = malloc(sizeof(float complex)*total_re_count);
	}

	for (re_idx = 0; re_idx != total_re_count; re_idx++) {
		for (ant_idx = 0; ant_idx != number_of_anten; ant_idx++) {
			data_buffer[ant_idx] = rx_data[ant_idx][re_idx];
		}

		for (ant_idx = 0; ant_idx != number_of_anten; ant_idx++) { // column
			for (layer_idx = 0; layer_idx != number_of_layer; layer_idx++) { // row
				W_buffer[ant_idx*number_of_layer + layer_idx] = W[ant_idx*number_of_layer + layer_idx][re_idx];
			}
		}

		// colmn major
		matrix_multiplier_unit(
			W_buffer, 
			data_buffer, 
			number_of_layer,
			number_of_anten,
			number_of_anten,
			1,
			out_buffer
		);

		for (layer_idx = 0; layer_idx != number_of_layer; layer_idx++) {
			out_float[layer_idx][re_idx] = out_buffer[layer_idx];
		}
	}

	for (layer_idx = 0; layer_idx != number_of_layer; layer_idx++) {
		float_complex_to_c16(
			out_float[layer_idx],
			(c16_t *)&output[layer_idx],
			total_re_count,
			output_fraction
		);
	}

	free(data_buffer);
	free(W_buffer);
	free(out_buffer);

	for (int i = 0; i != number_of_layer; i++) {
		free(out_float[i]);
	}
	free(out_float);
}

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
) {
	int flatten_size = num_of_layer*num_of_anten;
	float imag;
	float real;

	float complex **W = malloc(flatten_size*sizeof(float complex*));
	float complex **channel_data_float = malloc(flatten_size*sizeof(float complex*));

	float complex **rx_data_float = malloc(num_of_anten*sizeof(float complex*));

	for (int i = 0; i != flatten_size; i++) {
		W[i] = malloc(sizeof(float complex)*total_re_count);
		channel_data_float[i] = malloc(sizeof(float complex)*total_re_count);
	}

	for (int i = 0; i != num_of_anten; i++) {
		rx_data_float[i] = malloc(sizeof(float complex)*total_re_count);
	}

	float complex *H = malloc(flatten_size*sizeof(float complex)); //  anten x layer
	float complex *W_buffer = malloc(flatten_size*sizeof(float complex)); // layer x anten

	// start_meas_nr_ue_phy(UE, NR_SL_CHANNEL_EQUALIZER);
	
	uint16_t re_idx, ant_idx, layer_idx;
	for (ant_idx = 0; ant_idx != num_of_anten; ant_idx++) {
		for (layer_idx = 0; layer_idx != num_of_layer; layer_idx++) {
			c16_to_float_complex(
				(c16_t *)&channel_data[layer_idx*num_of_anten + ant_idx],
				channel_data_float[layer_idx*num_of_anten + ant_idx],
				total_re_count,
				input_fraction
			);
		}

		c16_to_float_complex(
			(c16_t *)&rx_data[ant_idx],
			rx_data_float[ant_idx],
			total_re_count,
			input_fraction
		);

		// for(int i = 0; i != 120; i++) {
		// 	printf("debug_equalzier: data[%i] = (%f, %f)\n", i, 
		// 		creal(rx_data_float[ant_idx][i]), 
		// 		cimag(rx_data_float[ant_idx][i]));
		// }

		// for(int i = 0; i != 120; i++) {
		// 	printf("debug_equalzier: H[%i] = (%f, %f)\n", i, 
		// 		creal(channel_data_float[0][i]), 
		// 		cimag(channel_data_float[0][i]));
		// }		
	}

	// uint64_t start = rdtsc_oai();	

	for (re_idx = 0; re_idx != total_re_count; re_idx++) {

		for (layer_idx = 0; layer_idx != num_of_layer; layer_idx++) { // colum
			for (ant_idx = 0; ant_idx != num_of_anten; ant_idx++) { // row
				imag = cimag(channel_data_float[layer_idx*num_of_anten + ant_idx][re_idx]);
				real = creal(channel_data_float[layer_idx*num_of_anten + ant_idx][re_idx]);

				H[layer_idx*num_of_anten + ant_idx] = real + I*imag;
			}
		}

		compute_weight(
			H, 
			num_of_anten,
			num_of_layer, 
			noise_var, 
			W_buffer
		);

		// for (int i = 0; i != num_of_anten; i++) {
		// 	printf("debug_equalzier: W[%i] = (%f, %f)\n", re_idx, 
		// 		creal(W_buffer[i]), 
		// 		cimag(W_buffer[i])
		// 	);
		// }

		// colmn major
		for (ant_idx = 0; ant_idx != num_of_anten; ant_idx++) { // colum
			for (layer_idx = 0; layer_idx != num_of_layer; layer_idx++) { // row
				W[layer_idx*num_of_anten + ant_idx][re_idx] = W_buffer[ant_idx*num_of_layer + layer_idx];
			}
		}
	}

	// uint64_t end = rdtsc_oai();
	// printf("Time elapsed: %f seconds\n", (double)(end - start) / (2.59e9));
	
	symbol_detector(
		num_of_layer,
		num_of_anten,
		total_re_count,
		output_fraction,
		W,
		rx_data_float,
		output
	);

	// stop_meas_nr_ue_phy(UE, NR_SL_CHANNEL_EQUALIZER);

	free(H);
	free(W_buffer);
	
	for (int i = 0; i != flatten_size; i++) {
		free(W[i]);
		free(channel_data_float[i]);
	}
	free(W);
	free(channel_data_float);

	for (int i = 0; i != num_of_anten; i++) {
		free(rx_data_float[i]);
	}
	free(rx_data_float);
}
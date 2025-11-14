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

#include "PHY/NR_UE_ESTIMATION/nr_sl_channel_estimation.h"

// #define PSSCH_CHANNEL_EST_DEBUG 1

#define SCALE_FRAC_BIT 14
#define NR_MAX_SCALE_SIZE 256
uint16_t LUT_INV_SCALE_TABLE[NR_MAX_SCALE_SIZE];

void create_lut_inv_scale(void) {
    for (uint16_t i = 1; i != NR_MAX_SCALE_SIZE; i++) {
        LUT_INV_SCALE_TABLE[i] = (uint16_t)((1UL << SCALE_FRAC_BIT) / i);
    }
}

// Computes linear spline coefficients for a single component (real or imag)
int get_coeff(
    const int16_t* x,
    const int16_t* y,
    const uint32_t n,
    float* a,
    float* b
) {
    if (!x || !y || !a || !b || n == 0) 
        return -1;

    int32_t h;
    for (uint32_t i = 0; i != n; i++) {
        h = (int32_t)x[i + 1] - x[i];
        
        if (h <= 0) 
            return -1;

        b[i] = y[i];

        // Slope: a = (y[i+1] - y[i]) / h
        a[i] = (y[i + 1] - y[i])*(1.0 / h);
    }

    return 0;
}

int piecewise_linear_core(
    const int16_t* x,
    const c16_t* y,
    const uint32_t n,
    const int16_t* x_query,
    const uint32_t n_query,
    c16_t* y_query
) {
    // Input validation
    if (!x || !y || !x_query || !y_query || n < 2 || n_query == 0)
        return -1;

    // Allocate coefficient arrays
    float* a_real = malloc((n - 1) * sizeof(float));
    float* b_real = malloc((n - 1) * sizeof(float));
    float* a_imag = malloc((n - 1) * sizeof(float));
    float* b_imag = malloc((n - 1) * sizeof(float));

    // Extract real and imaginary parts and compute coefficients
    int16_t y_temp[n];
    for (uint32_t i = 0; i != n; i++) 
        y_temp[i] = y[i].r;
    
    int err = get_coeff(x, y_temp, n - 1, a_real, b_real);
    if (err != 0) {
        free(a_real); free(b_real);
        free(a_imag); free(b_imag);
        return err;
    }

    for (uint32_t i = 0; i != n; i++) 
        y_temp[i] = y[i].i;
    
    err = get_coeff(x, y_temp, n - 1, a_imag, b_imag);
    if (err != 0) {
        free(a_real); free(b_real);
        free(a_imag); free(b_imag);
        return err;
    }

    // Interpolation with cached index for sorted x_query
    uint32_t poly_index = 0;
    for (uint32_t j = 0; j != n_query; j++) {
        int16_t t = x_query[j];

        // Move to next interval if t exceeds current interval
        if (t >= x[poly_index + 1])
            poly_index++;

        if (poly_index >= n - 1)
            poly_index = n - 2;

        // Evaluate polynomial: y = a * h + b
        int32_t h = (int32_t)t - x[poly_index];

        y_query[j].r = round(a_real[poly_index] * h + b_real[poly_index]);
        y_query[j].i = round(a_imag[poly_index] * h + b_imag[poly_index]);
    }

    free(a_real); free(b_real);
    free(a_imag); free(b_imag);
    return 0;
}

int moving_average(
    const c16_t* x,
    const uint8_t x_frac_bit,
    const size_t input_size,
    const size_t window_size,
    c16_t* y
) {
    // Validate input parameters
    if (!x || !y || window_size == 0 || input_size < window_size || 
        window_size > NR_MAX_SCALE_SIZE
    ) {
        return -1;
    }

    // Initialize sums for real and imaginary to avoid overflow
    int32_t sumReal = 0;
    int32_t sumImag = 0;

    uint16_t scale = 0;

    // Update sums for the next window 
    // by removing the first element and adding the next
    for (size_t i = 0; i != input_size; ++i) {
        if (i < input_size && i > window_size - 1) {
            scale = LUT_INV_SCALE_TABLE[window_size];
            sumReal = sumReal + x[i].r - x[i - window_size].r;
            sumImag = sumImag + x[i].i - x[i - window_size].i;
        }

        if (i < window_size) {
            scale = LUT_INV_SCALE_TABLE[i + 1];
            sumReal += x[i].r;
            sumImag += x[i].i;
        } 

        y[i].r = (int16_t)(sumReal*scale >> SCALE_FRAC_BIT);
        y[i].i = (int16_t)(sumImag*scale >> SCALE_FRAC_BIT);
    }

    return 0;
}

void noise_filter(
    c16_t* x,
    const int16_t* w,
    const uint16_t cp_size,
    const uint16_t input_size
) {
    uint16_t hold_right_size = cp_size >> 1;
    uint16_t hold_left_size = cp_size - hold_right_size;
    
    uint16_t left_end = hold_left_size + cp_size;
    uint16_t right_start = input_size - hold_right_size - cp_size;
    
    for (uint16_t i = hold_left_size; i < input_size - hold_right_size; i++) {
        if (i < left_end) {
            uint16_t k = i - hold_left_size;
            x[i] = c16mulRealShift(x[i], w[cp_size - 1 - k], SCALE_FRAC_BIT);
        } else if (i >= right_start) {
            uint16_t k = i - right_start;
            x[i] = c16mulRealShift(x[i], w[k], SCALE_FRAC_BIT);
        } else {
            x[i] = (c16_t){0, 0}; // Assuming c16_t has real and imag int16_t fields
        }
    }
}

void create_raised_cosine_window(
    int16_t *window,
    uint16_t cp_size
) {
    for (uint i = 0; i != cp_size; i++) {
        double phi = M_PI * (cp_size + 1 - 2.0 * (i + 1)) / (2.0 * cp_size);

        window[i] = (int16_t)(0.5 * (1.0 - sin(phi)) * (1 << SCALE_FRAC_BIT));
    }
}

int nr_pssch_h_est_core(
	PHY_VARS_NR_UE *ue,
	int rxFSz,
	c16_t rxdataF[][rxFSz],
	unsigned char Ns,
	unsigned short p,
	unsigned char symbol,
	int ul_id,
	unsigned short bwp_start_subcarrier,
	sl_nr_rx_config_pssch_sci_pdu_t *pssch_pdu,

	uint32_t *nvar,
    uint32_t *rsrpDMRS
) {
	c16_t pilot[3280] __attribute__((aligned(32)));

	NR_gNB_PUSCH *pusch_vars = &ue->pssch_vars[ul_id];
	c16_t **ul_ch_estimates = (c16_t **)pusch_vars->ul_ch_estimates;
	const int fft_size = ue->SL_UE_PHY_PARAMS.sl_frame_params.ofdm_symbol_size;

	const int nushift = (p>>1) & 1;
	ue->SL_UE_PHY_PARAMS.sl_frame_params.nushift = nushift;
	
	const int symbol_offset = fft_size*symbol;

	const int k0 = bwp_start_subcarrier;
	const int nb_rb_pusch = pssch_pdu->subchannel_size*pssch_pdu->l_subch;

	NR_DL_FRAME_PARMS *fp = &ue->SL_UE_PHY_PARAMS.sl_frame_params;
	int rx_anten_count = fp->nb_antennas_rx;	

	int noise_var_count = 0;
	uint64_t noise_var = 0;

	//------------------generate DMRS------------------//
	int nb_re = ue->SL_UE_PHY_PARAMS.sl_frame_params.N_RB_UL*NR_NB_SC_PER_RB;
	uint32_t pssch_dmrs[(nb_re>>5)+1];  
	nr_init_pssch_dmrs_oneshot(
		&ue->SL_UE_PHY_PARAMS.sl_frame_params,
		pssch_pdu->Nid,
		pssch_dmrs,
		Ns,
		symbol
	);
	
	// call nr_pusch_dmrs_rx
	nr_pusch_dmrs_rx(
		NORMAL, 
		Ns, 
		pssch_dmrs, 
		(int32_t *)pilot, 
		(1000+p), 
		0, 
		nb_rb_pusch,
		(pssch_pdu->startrb)*NR_NB_SC_PER_RB, 
		0
	);
	//------------------------------------------------//


	c16_t ul_ls_est[fft_size] __attribute__((aligned(32)));
	memset(ul_ls_est, 0, sizeof(c16_t) * fft_size);

	uint16_t RE_COUNT = NR_NB_SC_PER_RB*nb_rb_pusch;
	c16_t *pilot_data = pilot;	    

	for (int rx_idx = 0; rx_idx < rx_anten_count; rx_idx++) {
        c32_t rsrp_dmrs = {0};
        int rsrp_count = 0;         

		c16_t *inputF = (c16_t *)&rxdataF[rx_idx][symbol_offset];
		c16_t *ul_ch = &ul_ch_estimates[p*rx_anten_count + rx_idx][symbol_offset];

		memset(ul_ch,0,sizeof(*ul_ch)*fft_size);
		c16_t *h_ls_est = malloc(RE_COUNT*sizeof(c16_t));

		int re_offset = 0;
		LOG_D(PHY,"PSSCH estimation DMRS type 1, Freq-domain interpolation");

		for (uint16_t k = 0; k != RE_COUNT; k ++) {
			re_offset = (k0 + k) % fft_size;

			if ((k & 0x1) == 0) {
				h_ls_est[k] = c16mulShift(*pilot_data++, inputF[re_offset], FREQUENCY_FRACTION);// b.*conj(a)
                rsrp_dmrs.r += h_ls_est[k].r;
                rsrp_dmrs.i += h_ls_est[k].i;
                rsrp_count++;                
			}

			// linear interpolation
			if ((k > 1) && ((k & 0x1) == 0))
				h_ls_est[k - 1] = c16addShift(h_ls_est[k], h_ls_est[k - 2], 1);

			if (k == RE_COUNT - 1) // based on last polynomial
				h_ls_est[k] = (c16_t){
					.r = (int16_t)(((3*h_ls_est[k - 1].r) - h_ls_est[k - 3].r) >> 1),
					.i = (int16_t)(((3*h_ls_est[k - 1].i) - h_ls_est[k - 3].i) >> 1)
				};
		}
					
        // ----------------------------------------------------
        // Step 2: Frequency smoothing && de-noise
        // ---
        c16_t *h_smooth = malloc(RE_COUNT*sizeof(c16_t));

        const uint8_t window_smooth_size = 5;
        const uint8_t H_FRACTION_BIT = 9; // TODO: will be update to 14 bit for both TX and Rx
        // create_lut_inv_scale();

        moving_average(
            h_ls_est,
            H_FRACTION_BIT,
            RE_COUNT,
            window_smooth_size,
            h_smooth
        );   

        c16_t *h_old_fft_shape = malloc(fft_size*sizeof(c16_t));
        memset(h_old_fft_shape, 0, fft_size*sizeof(c16_t));

        c16_t *h_time_domain = malloc(fft_size*sizeof(c16_t));

        const uint16_t k_start = (fft_size - RE_COUNT) >> 1;

        for (uint16_t k = 0; k != RE_COUNT; k ++) {
            h_old_fft_shape[k + k_start] = c16sub(h_ls_est[k], h_smooth[k]);
        }

        #ifdef PSSCH_CHANNEL_EST_DEBUG
            printf("h_smooth : ");
            for (uint16_t k = 0; k != RE_COUNT; k++)
                printf("(%d,%d) ", h_smooth[k].r, h_smooth[k].i);
            printf("\n================================================\n");

            printf("h_old_fft_shape before: ");
            for (uint16_t k = 0; k != RE_COUNT; k++)
                printf("(%d,%d) ", h_old_fft_shape[k + k_start].r, h_old_fft_shape[k + k_start].i);
            printf("\n");
        #endif

        nr_fft_core(
            ue->rx_ifft_interface,
            1,
            0,
            0,
            // FFTW_BACKWARD,
            TIME_FRACTION,
            FREQUENCY_FRACTION,
            h_old_fft_shape,
            h_time_domain
        );

        uint16_t cp_length = (
            fp->nb_prefix_samples*
            fp->N_RB_SL*NR_NB_SC_PER_RB/fft_size
        );
        int16_t *window_impulse = malloc(cp_length*sizeof(int16_t));

        create_raised_cosine_window(
            window_impulse,
            cp_length
        );

        #ifdef PSSCH_CHANNEL_EST_DEBUG
            printf("h_time_domain before: ");
            for (uint16_t k = 0; k != fft_size; k++)
                printf("(%d,%d) ", h_time_domain[k].r, h_time_domain[k].i);
            printf("\n");
        #endif

        noise_filter(
            h_time_domain,
            window_impulse,
            cp_length,
            fft_size
        );

        #ifdef PSSCH_CHANNEL_EST_DEBUG
            printf("h_time_domain after: ");
            for (uint16_t k = 0; k != fft_size; k++)
                printf("(%d,%d) ", h_time_domain[k].r, h_time_domain[k].i);
            printf("\n================================================\n");
        #endif

        c16_t *h_new_fft_shape = malloc(fft_size*sizeof(c16_t));
        memset(h_old_fft_shape, 0, fft_size*sizeof(c16_t));

        nr_fft_core(
            ue->rx_fft_interface,
            1,
            0,
            0,
            // FFTW_FORWARD,
            TIME_FRACTION,
            FREQUENCY_FRACTION,
            h_time_domain,
            h_new_fft_shape
        );

        #ifdef PSSCH_CHANNEL_EST_DEBUG
            printf("h_new_fft_shape: ");
            for (uint16_t k = 0; k != RE_COUNT; k++)
                printf("(%d,%d) ", h_new_fft_shape[k + k_start].r, h_new_fft_shape[k + k_start].i);
            printf("\n================================================\n");
        #endif	

        // Revert H power
        c16_t *out_h_pointer = &ul_ch_estimates[p*rx_anten_count + rx_idx][symbol_offset];
        
        for (int k = 0; k != RE_COUNT; k++) {
            re_offset = (k0 + k) % fft_size;

            out_h_pointer[re_offset] = c16add(h_smooth[k], h_new_fft_shape[k_start + k]);

            noise_var += c16amp2(c16sub(h_ls_est[k], out_h_pointer[re_offset]));
            noise_var_count++;
        }

        #ifdef PSSCH_CHANNEL_EST_DEBUG
            printf("out H : ");
            for (uint16_t k = k0; k != k0 + RE_COUNT; k++)
                printf("(%d,%d) ", out_h_pointer[k].r, out_h_pointer[k].i);
            printf("\n================================================\n");
        #endif

        // round and previous division to avoid overflow
        rsrp_dmrs.r = (rsrp_dmrs.r + (rsrp_count >> 1))/rsrp_count;
        rsrp_dmrs.i = (rsrp_dmrs.i + (rsrp_count >> 1))/rsrp_count;

        rsrpDMRS[rx_idx] = (
            ((rsrp_dmrs.r*rsrp_dmrs.r) >> FREQUENCY_FRACTION) + 
            ((rsrp_dmrs.i*rsrp_dmrs.i) >> FREQUENCY_FRACTION)
        )*rsrp_count;

        free(h_ls_est);
        free(h_smooth);
        free(h_old_fft_shape);
        free(h_time_domain);
        free(window_impulse);
        free(h_new_fft_shape);
	}

	if (nvar && noise_var_count > 0) {
	    *nvar = (uint32_t)(noise_var / noise_var_count);
	}	

	return 0;
}

void nr_pssch_channel_estimation(
	PHY_VARS_NR_UE *UE,
	sl_nr_rx_config_pssch_sci_pdu_t *pssch_pdu,

    const uint8_t slot_index,
    unsigned short *start_rb,
    const uint32_t PSCCH_N_ID,
    
    uint32_t *nVar,
    uint32_t *rsrpDMRS,
    c16_t rxdataF[][UE->frame_parms.samples_per_slot_wCP]
){
    NR_DL_FRAME_PARMS *frame_parms = &UE->SL_UE_PHY_PARAMS.sl_frame_params;
    uint16_t N_RB = pssch_pdu->l_subch * pssch_pdu->subchannel_size;

    uint16_t fft_size = frame_parms->ofdm_symbol_size;
    uint16_t pssch_dmrs_bit_mask = pssch_pdu->dmrs_symbol_position;
    uint8_t pssch_sym_count = pssch_pdu->pssch_numsym;	
	bool symbol_is_dmrs = 0;

	int rx_anten_count = frame_parms->nb_antennas_rx;
	uint8_t layer_count = pssch_pdu->num_layers;

    create_lut_inv_scale();

	uint16_t dmrs_index = 0;
	uint8_t dmrs_index_buffer[14];

    for (uint8_t i = 1; i != (pssch_sym_count + 1); i++) { // offset from AGC symbol
        symbol_is_dmrs = is_dmrs_symbol(i, pssch_dmrs_bit_mask); 

        if (symbol_is_dmrs) {   
			dmrs_index_buffer[dmrs_index++] = i;
			
            for (int layer_index = 0; layer_index != layer_count; layer_index++) {
                uint32_t nVar_tmp = 0;
                uint32_t rsrp_tmp[rx_anten_count];
                
                nr_pssch_h_est_core(
                    UE,
					UE->frame_parms.samples_per_slot_wCP,
					rxdataF,
					slot_index,
					layer_index,
					i,
					0,
					frame_parms->first_carrier_offset,
					pssch_pdu,
					nVar,
                    &rsrp_tmp[0]
                );

                *nVar += nVar_tmp;

                for (int ant = 0; ant != rx_anten_count; ant++) {
                    *rsrpDMRS += rsrp_tmp[ant];
                }                
            }
        }
    }

    *nVar /= (dmrs_index * layer_count * rx_anten_count);

    NR_gNB_PUSCH *rx_pssch_vars = &UE->pssch_vars[0];
    c16_t **in_h_est = rx_pssch_vars->ul_ch_estimates;
    c16_t **out_h_est = rx_pssch_vars->ul_ch_estimates_time; //based on FFT size vs symbols

	uint8_t dmrs_count = dmrs_index;

    int16_t *sample_index = malloc(dmrs_count * sizeof(int16_t));
    c16_t *sample_channel = malloc(dmrs_count * sizeof(c16_t));
    c16_t *interpolated_channel = malloc(pssch_sym_count * sizeof(c16_t));
    int16_t *symbol_index_query = malloc(pssch_sym_count * sizeof(int16_t));

    (*rsrpDMRS) /= (dmrs_count * layer_count);

    for (uint8_t i = 1; i != (pssch_sym_count + 1); i++) { // offset from AGC
        symbol_index_query[i - 1] = i + 1; // 1-based 
    }

    uint16_t start_sc = 0;
    uint16_t RE_COUNT = N_RB*NR_NB_SC_PER_RB;
    for (uint8_t sts = 0; sts != layer_count; sts++) { // colum dimension
        for (uint8_t ant_id = 0; ant_id != rx_anten_count; ant_id++) { // row dimension
            for (uint8_t k = 0; k != RE_COUNT; k++) {

                for (uint8_t i = 0; i != dmrs_count; i++) {
                    dmrs_index = dmrs_index_buffer[i];
                    start_sc = (
                        frame_parms->first_carrier_offset + 
                        start_rb[dmrs_index]*NR_NB_SC_PER_RB) % fft_size;

                    sample_index[i] = dmrs_index + 1;
                    sample_channel[i] = in_h_est[sts * rx_anten_count + ant_id][dmrs_index * fft_size + start_sc + k];
                }

                piecewise_linear_core(
                    sample_index,
                    sample_channel,
                    dmrs_count,
                    symbol_index_query,
                    pssch_sym_count,
                    interpolated_channel
                );

                #ifdef PSSCH_CHANNEL_EST_DEBUG
                    printf("interpolated_channel: ");
                    for (uint16_t k = 0; k != pssch_sym_count; k++)
                        printf("(%d,%d) ", interpolated_channel[k].r, interpolated_channel[k].i);
                    printf("\n================================================\n");
                #endif

                for (uint8_t i = 1; i != (pssch_sym_count + 1); i++) {
                    if (start_rb[i]*NR_NB_SC_PER_RB == RE_COUNT) continue; // bypass REs of SCI 1

                    start_sc = (
                        frame_parms->first_carrier_offset +
                        start_rb[i]*NR_NB_SC_PER_RB) % fft_size;

                    out_h_est[sts * rx_anten_count + ant_id][i * fft_size + ((start_sc + k) % fft_size)] =
                        interpolated_channel[i - 1];
                }
            }
        }
    }

    free(sample_index);
    free(sample_channel);
    free(interpolated_channel);
    free(symbol_index_query);

}
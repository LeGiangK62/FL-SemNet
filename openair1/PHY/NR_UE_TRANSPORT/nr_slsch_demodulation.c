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

#include "PHY/defs_nr_UE.h"
#include "PHY/phy_extern.h"
#include "PHY/NR_TRANSPORT/nr_transport_proto.h"
#include "nr_transport_proto_ue.h"
#include "PHY/sse_intrin.h"
#include "T.h"
#include "PHY/NR_REFSIG/nr_refsig.h"
#include "PHY/NR_REFSIG/dmrs_nr.h"
#include "common/utils/nr/nr_common.h"
#include <complex.h>
#include "openair1/PHY/TOOLS/phy_scope_interface.h"
#include "PHY/TOOLS/equalizer.h"
#include "PHY/NR_UE_TRANSPORT/nr_soft_bit_demapper.h"
#include "PHY/MODULATION/modulation_UE.h"
#include "PHY/NR_UE_ESTIMATION/nr_sl_channel_estimation.h"

#define PSSCH_NUM_DMRS_PER_RB 6 // DMRS_TYPE 1 

// #define DEBUG_PSSCH 1

/*
    Holds params needed for PSSCH resource mapping
*/
typedef struct {
    unsigned int N_ID;

    unsigned int first_sc_offset;
    unsigned int fft_size;
    unsigned int symbols_per_slot;

    unsigned int dmrs_symbol_bit_map;

    uint16_t *start_rb; // start RB for each symbol
    unsigned int N_RB;
    unsigned int start_symbol;
    unsigned int active_symbol_count; // allocated symbols
} nr_phy_pssch_params_t;

const int EQUALIZER_FRACTION = (FREQUENCY_FRACTION - 4);

static void layer_demapping(
	int16_t *llr_cw,
    uint8_t layer_count,
    uint8_t Qm,
    uint32_t total_bit,
    int16_t **llr_layers
) {
    uint32_t length = total_bit;
    switch (layer_count) {
        case 1:
            memcpy((void *)llr_cw, (void *)llr_layers[0], length * sizeof(int16_t));
            break;
        case 2:
        case 3:
        case 4:
            for (uint32_t i = 0; i < length / layer_count/ Qm; i++) {
                for (uint8_t l = 0; l < layer_count; l++) {
                    memcpy(
						&llr_cw[i * layer_count * Qm + l * Qm], 
                        &llr_layers[l][i * Qm], 
                        Qm * sizeof(int16_t)
					);
                }
            }
            break;
        default:
            AssertFatal(0, "Not supported number of layers %d\n", layer_count);
    }
}

__attribute__((always_inline)) inline bool is_dmrs_in_pilot_rb(
    const uint8_t index,
    const uint8_t mapping_type
) {
    if (mapping_type == 1) {
        return ((index & 1) == 0); // 0, 2, 4, ...
    }

    // add more mapping types here
    return false;
}

/*
    De-map all REs in one OFDM symbol
    This function operation is as follows: mapping is done on RB basis.
*/
static void demap_current_symbol(
    const nr_phy_pssch_params_t info,
    const uint16_t rb_start,
    const c16_t *rx_grid,
    const c16_t *rx_channel,
    const bool symbol_is_dmrs,
    c16_t *channel_seq_data_ptr,
    c16_t *shared_data_ptr
) {
    const unsigned int current_N_RE = (info.N_RB - rb_start)*NR_NB_SC_PER_RB;
    const unsigned int start_sc = (info.first_sc_offset + rb_start * NR_NB_SC_PER_RB) % info.fft_size;
    
    uint16_t k = 0;

    if (symbol_is_dmrs) {
        for (unsigned int re = 0; re != current_N_RE; re++) {
            k = (re + start_sc) % info.fft_size;

            // check if the RE is DMRS in allocated RBs
            if (is_dmrs_in_pilot_rb(re % NR_NB_SC_PER_RB, 1)) {				
				*channel_seq_data_ptr = *(rx_channel + k);
				channel_seq_data_ptr++; 
			} else {
				*shared_data_ptr = *(rx_grid + k);
				shared_data_ptr++;
			}
        }
    } else {
        for (unsigned int re = 0; re != current_N_RE; re++) {
            k = (re + start_sc) % info.fft_size;
            *shared_data_ptr = *(rx_grid + k);
			shared_data_ptr++;
        }
    }
}

__attribute__((always_inline)) inline void get_rb_start(
    uint16_t *start_rb,
    const uint16_t offset, 
    const uint16_t pscch_rb_count, 
    const uint8_t pscch_symbol_count, 
    const uint8_t symbol_per_slot
) {
    for (int i = 0; i < symbol_per_slot; i++) {
        start_rb[i] = (i > pscch_symbol_count || i == 0) ? 
            offset :
            offset + pscch_rb_count;
    }
}

/*
    De-map PSSCH data and DMRS in all of the scheduled symbols and PRBs
*/
static void demap_symbols(
    const nr_phy_pssch_params_t info,
    uint8_t rx_anten_count,
    uint8_t layer_count,
    c16_t **rx_grid,
    c16_t **rx_channel,
    c16_t **channel_seq_demap,
    c16_t **shared_seq_demap
) {
	c16_t *channel_seq_data_ptr = NULL;
	c16_t *shared_data_ptr = NULL;

	unsigned int current_N_RE;
	unsigned int start_sc;

	c16_t *rx_grid_ptr = NULL;
	c16_t *rx_channel_ptr = NULL;

    // included AGC symbol
	for (uint8_t ant_id = 0; ant_id != rx_anten_count; ant_id++) {
		for (uint8_t sts = 0; sts != layer_count; sts++) {
			channel_seq_data_ptr = channel_seq_demap[sts*rx_anten_count + ant_id];
			shared_data_ptr = shared_seq_demap[ant_id];

			for (int sym_idx = 1; sym_idx != (info.active_symbol_count + 1); sym_idx++) { // exclude AGC symbol
				rx_channel_ptr = (c16_t *)&rx_channel[sts*rx_anten_count + ant_id][sym_idx * info.fft_size];
				rx_grid_ptr = (c16_t *)&rx_grid[ant_id][sym_idx * info.fft_size];

				const bool symbol_is_dmrs = is_dmrs_symbol(sym_idx, info.dmrs_symbol_bit_map);

				current_N_RE = (info.N_RB - info.start_rb[sym_idx])*NR_NB_SC_PER_RB;
				start_sc = (info.first_sc_offset + info.start_rb[sym_idx] * NR_NB_SC_PER_RB) % info.fft_size;
				
				uint16_t k = 0;
			
				if (symbol_is_dmrs) {
					for (unsigned int re = 0; re != current_N_RE; re++) {
						k = (re + start_sc) % info.fft_size;
			
						// check if the RE is DMRS in allocated RBs
						if (!is_dmrs_in_pilot_rb(re % NR_NB_SC_PER_RB, 1)) {
							*shared_data_ptr = *(rx_grid_ptr + k);
							shared_data_ptr++;

							// tracking H interpolated follow shared data
							*channel_seq_data_ptr = *(rx_channel_ptr + k);
							channel_seq_data_ptr++;
						}
					}
				} else {
					for (unsigned int re = 0; re != current_N_RE; re++) {
						k = (re + start_sc) % info.fft_size;

						*channel_seq_data_ptr = *(rx_channel_ptr + k);
						channel_seq_data_ptr++; 					

						*shared_data_ptr = *(rx_grid_ptr + k);
						shared_data_ptr++;
					}
				}
			}
		}
	}
}
static void nr_sci_2_unscrambling(
	int16_t *source_soft_bit,
    uint32_t length,
    uint16_t N_ID,
    int16_t *sink_soft_bit
) {
    uint8_t reset = 1;
    uint32_t x1 = 0, x2 = 0, s = 0;

    x2 = (N_ID << 15) + 1010;

    for (uint32_t i = 0; i < length; i++) {
        if ((i & 0x1f) == 0) {
            s = lte_gold_generic(&x1, &x2, reset);
            reset = 0;
        }

        sink_soft_bit[i] = ((s >> (i % 32)) & 1) ? -source_soft_bit[i] : source_soft_bit[i];
    }
}

int sl_pssch_recover(
	PHY_VARS_NR_UE *UE,
	const UE_nr_rxtx_proc_t *proc,
	nr_phy_data_t *phy_data,

	uint32_t frame_index,
	uint8_t slot_index,
	unsigned char harq_pid,
	
	c16_t rxdataF[][UE->frame_parms.samples_per_slot_wCP],
	int16_t *sl_sch_unscrambler,
	uint32_t *G_SL_SCH
) {
	NR_DL_FRAME_PARMS *frame_parms = &UE->SL_UE_PHY_PARAMS.sl_frame_params;
	sl_nr_rx_config_pssch_sci_pdu_t *pssch_pdu = &phy_data->nr_sl_pssch_sci_pdu;

	uint8_t pscch_rb_count = pssch_pdu->pscch_numrbs;
    uint8_t pscch_sym_count = pssch_pdu->pscch_numsym;	

	uint16_t N_RB = pssch_pdu->l_subch * pssch_pdu->subchannel_size;

	uint16_t pssch_dmrs_bit_mask = pssch_pdu->dmrs_symbol_position;
	// 1's bit count
	uint8_t pssch_dmrs_sym_count = __builtin_popcount(pssch_dmrs_bit_mask);
	uint8_t pssch_sym_count = pssch_pdu->pssch_numsym;

	uint8_t num_layer = pssch_pdu->num_layers;
	uint16_t rx_anten_count = frame_parms->nb_antennas_rx;

	uint16_t *start_rb = malloc(sizeof(uint16_t) * frame_parms->symbols_per_slot);
    memset(start_rb, 0, sizeof(uint16_t) * frame_parms->symbols_per_slot);

	uint32_t PSCCH_N_ID = pssch_pdu->Nid;

	get_rb_start(
        start_rb,
        pssch_pdu->startrb,
        pscch_rb_count,
        pscch_sym_count,
        frame_parms->symbols_per_slot
    );
	
	//----------------------------------------------------------
	//--- Step 1: Channel estimation
	//---
	uint32_t nVar = 0;
	uint32_t total_re_dmrs_count = pssch_dmrs_sym_count*N_RB*NR_NB_SC_PER_RB >> 1;

	uint32_t rsrpDMRS = 0;

	nr_pssch_channel_estimation(
		UE,
		pssch_pdu,
		slot_index,
		start_rb,
		PSCCH_N_ID,
		&nVar,
		&rsrpDMRS,
		rxdataF
	);

	//----------------------------------------------------------
	//--- Step 2: Resource demap
	//---
	uint16_t total_active_re = 
		(pssch_sym_count*N_RB - pscch_sym_count*pscch_rb_count)*NR_NB_SC_PER_RB - 
		total_re_dmrs_count;
	
	__attribute__((aligned(32))) c16_t channel_demapper[num_layer * rx_anten_count][total_active_re];
	memset(channel_demapper, 0, sizeof(channel_demapper));

	__attribute__((aligned(32))) c16_t shared_data_demapper[rx_anten_count][total_active_re];
	memset(shared_data_demapper, 0, sizeof(shared_data_demapper));
    
	nr_phy_pssch_params_t params = {
		.N_ID = PSCCH_N_ID,
        
        .first_sc_offset = frame_parms->first_carrier_offset,
        .fft_size = frame_parms->ofdm_symbol_size,
        .symbols_per_slot = frame_parms->symbols_per_slot,
		
        .dmrs_symbol_bit_map = pssch_dmrs_bit_mask,
        .start_rb = start_rb,
        .N_RB = N_RB,
        .start_symbol = 1,
        .active_symbol_count = pssch_sym_count
    };

    NR_gNB_PUSCH *rx_pssch_vars = &UE->pssch_vars[0];
	rx_pssch_vars->ulsch_noise_power_tot = nVar >> FREQUENCY_FRACTION; // in 32 14 bit fraction
	rx_pssch_vars->ulsch_power_tot = rsrpDMRS; // in 32 14 bit fraction

	c16_t **channel_est_ptr = rx_pssch_vars->ul_ch_estimates_time;

	c16_t **rx_grid = malloc(rx_anten_count*sizeof(c16_t *));
	c16_t **data_grid_demapper = malloc(rx_anten_count*sizeof(c16_t *));
	c16_t **h_grid_demapper = malloc(num_layer*rx_anten_count*sizeof(c16_t *));
	for(int i = 0; i != rx_anten_count; i++) {
		rx_grid[i] = (c16_t *)&rxdataF[i];
		data_grid_demapper[i] = (c16_t *)&shared_data_demapper[i];
	}

	for(int i = 0; i != rx_anten_count*num_layer; i++) {
		h_grid_demapper[i] = (c16_t *)&channel_demapper[i];
	}

	demap_symbols(
		params,
		rx_anten_count,
		num_layer,
		
		rx_grid,
		channel_est_ptr,
		
		h_grid_demapper,
		data_grid_demapper
	);
	
	#ifdef DEBUG_PSSCH
		LOG_MATRIX(
			"rxdataF_sl_data.txt", 
			rx_anten_count,
			total_active_re,
			0,
			data_grid_demapper 
		);

		LOG_MATRIX(
			"rxdataF_sl_H.txt", 
			rx_anten_count*num_layer,
			total_active_re,
			0,
			h_grid_demapper 
		);
	#endif

	// free H_est
    // if (rx_pssch_vars->ul_ch_estimates) {
    //     for (int i = 0; i != rx_anten_count*num_layer; i++) {
    //         free_and_zero(rx_pssch_vars->ul_ch_estimates[i]);
    //     }
    //     free(rx_pssch_vars->ul_ch_estimates);
    // }
    
    // if (rx_pssch_vars->ul_ch_estimates_time) {
    //     for (int i = 0; i != rx_anten_count*num_layer; i++) {
    //         free_and_zero(rx_pssch_vars->ul_ch_estimates_time[i]);
    //     }
    //     free(rx_pssch_vars->ul_ch_estimates_time);
    // }

	free(rx_grid);
	free(data_grid_demapper);
	free(h_grid_demapper);

	//----------------------------------------------------------
	//--- Step 2: Channel Equalization
	//---
	uint8_t Qm = pssch_pdu->mod_order;
	int32_t buffer_length = ((total_active_re + 31) >> 5) << 5;
	__attribute__((aligned(32))) c16_t data_equalizer[num_layer][buffer_length];
	
	equalizer_mmse(
		total_active_re,
		num_layer,
		rx_anten_count,
		0,
		FREQUENCY_FRACTION,
		EQUALIZER_FRACTION,
		shared_data_demapper,
		channel_demapper,
		data_equalizer
	);

	#ifdef DEBUG_PSSCH
		LOG_M("rxdataF_sl_equalizer.txt", "", (void *)data_equalizer[0], total_active_re, 1, 1);
	#endif

	//----------------------------------------------------------
	//--- Step 3: Soft bit demap
	//---
	// preparing for SL-SCH decoding 
	int num_sci_one_dmrs_overlap = 
		pssch_dmrs_bit_mask & 
		((1 << (pscch_sym_count + 1)) - 2);

	uint16_t pscch_re_count = pssch_pdu->pscch_numrbs*NR_NB_SC_PER_RB;
	uint16_t sci_one_re_count = pscch_sym_count * pscch_re_count;

	uint16_t sci_two_re_count = get_NREsci2_2(
        pssch_pdu->sci2_alpha_times_100,
        pssch_pdu->sci2_len,
        pssch_pdu->sci2_beta_offset,
        pssch_pdu->pssch_numsym,
        pssch_pdu->pscch_numsym,
        pssch_pdu->pscch_numrbs,
        pssch_pdu->l_subch,
        pssch_pdu->subchannel_size,
        pssch_pdu->targetCodeRate,
        0
    );
	uint16_t G_SCI_2 = sci_two_re_count << 1;

	*G_SL_SCH = nr_get_G_SL(
		N_RB, 
		pssch_sym_count, 
		PSSCH_NUM_DMRS_PER_RB, 
		pssch_dmrs_sym_count, 
		num_sci_one_dmrs_overlap, 
		sci_one_re_count,
		pscch_rb_count, 
		sci_two_re_count, 
		0, 
		pssch_pdu->mod_order, 
		num_layer 
	);

	// Add 256 to avoid memory collision
	uint32_t buffer_sci_2_llr = G_SCI_2 + 256;
	uint32_t buffer_slsch_llr = (*G_SL_SCH) + 256;

	__attribute__((aligned(32))) int16_t sci_2_soft_bit_demapper[buffer_sci_2_llr]; // QPSK
	__attribute__((aligned(32))) int16_t soft_bit_demapper[num_layer][buffer_slsch_llr];

	// SCI 2
	qpsk_llr_demapper(
		(int32_t *)&data_equalizer[0][0],
		sci_two_re_count,
		(int16_t *)&sci_2_soft_bit_demapper
	);

	// gain llr by 1/nVar (fix point 32.28)
	uint32_t llr_gain = 1 << (2*FREQUENCY_FRACTION - log2_approx64(nVar));
	llr_gain = (llr_gain > 512) ? 512 : llr_gain; // avoid overflow

	for (uint8_t layer_index = 0; layer_index != num_layer; layer_index++) {
		nr_soft_bit_demapper(
			(int32_t *)&data_equalizer[layer_index][sci_two_re_count],
			Qm,
			(total_active_re - sci_two_re_count),
			llr_gain,
			(int16_t *)&soft_bit_demapper[layer_index]
		);
	}

	//----------------------------------------------------------
	//--- Step 4: Unscrambling
	//---
	int16_t sci_2_unscrambler[G_SCI_2];
	
	nr_sci_2_unscrambling(
		(int16_t *)&sci_2_soft_bit_demapper,
		G_SCI_2,
		PSCCH_N_ID,
		sci_2_unscrambler
	);

	uint64_t sci_2_payload[2] = {0};

	uint16_t dummy;
	uint16_t crc = polar_decoder_int16(
		sci_2_unscrambler,
		sci_2_payload,
		&dummy,
		1,
		NR_POLAR_SCI2_MESSAGE_TYPE,
		pssch_pdu->sci2_len,
		sci_two_re_count
	);

	int16_t **slsch_soft_bit = malloc(num_layer * sizeof(int16_t *));
	for (int i = 0; i < num_layer; i++) {
		slsch_soft_bit[i] = &soft_bit_demapper[i][0];
	}

	layer_demapping(
		sl_sch_unscrambler,
		num_layer,
		pssch_pdu->mod_order,
		(*G_SL_SCH),
		slsch_soft_bit
	);

	nr_codeword_unscrambling(
		sl_sch_unscrambler, 
		(*G_SL_SCH), 
		0, 
		1010, 
		PSCCH_N_ID
	);

	#ifdef DEBUG_PSSCH
		LOG_M("rxdataF_sci_2_llr.txt", "", (void *)sci_2_soft_bit_demapper, G_SCI_2, 1, 0);
		LOG_M("rxdataF_sl_llr.txt", "", (void *)soft_bit_demapper, buffer_slsch_llr, 1, 0);
		LOG_M("rxdataF_sl_unscrambling.txt", "", (void *)sl_sch_unscrambler, (*G_SL_SCH), 1, 0);
		LOG_M("rxdataF_sci_2_unscramb.txt", "", (void *)sci_2_unscrambler, G_SCI_2, 1, 0);
	#endif

	if (crc == 0) {
		sl_nr_sci_indication_t sci_ind = {0};
		sci_ind.sfn = proc->frame_rx;
		sci_ind.slot = proc->nr_slot_rx;
		
		sci_ind.sensing_result = 0;
		sci_ind.pssch_rsrp = 0;
		sci_ind.sci_pdu[sci_ind.number_of_SCIs].sci_format_type = SL_SCI_FORMAT_2_ON_PSSCH;
		sci_ind.sci_pdu[sci_ind.number_of_SCIs].subch_index = 0;
		sci_ind.sci_pdu[sci_ind.number_of_SCIs].pscch_rsrp = 0; // setting this flag to zero; measuring from sci1
		sci_ind.sci_pdu[sci_ind.number_of_SCIs].sci_payloadlen = pssch_pdu->sci2_len;
		sci_ind.sci_pdu[sci_ind.number_of_SCIs].Nid = 0;

		memcpy(sci_ind.sci_pdu[sci_ind.number_of_SCIs].sci_payloadBits,&sci_2_payload[0],(pssch_pdu->sci2_len + 7)/8);

		sci_ind.number_of_SCIs++;

		UE->SL_UE_PHY_PARAMS.pssch.rx_sci2_ok++;

		nr_sidelink_indication_t sl_indication;
		nr_fill_sl_indication(&sl_indication, NULL, &sci_ind, proc, UE, phy_data);
		UE->if_inst->sl_indication(&sl_indication);

		LOG_D(PHY, "[%d.%d] SCI2 decode success\n", proc->frame_rx, proc->nr_slot_rx);
	} else {
		UE->SL_UE_PHY_PARAMS.pssch.rx_sci2_errors++;
		LOG_D(PHY, "[%d.%d] SCI2 decode failed\n", proc->frame_rx, proc->nr_slot_rx);
		
		free(slsch_soft_bit);
		free(start_rb);		
		return -1;
	}

	free(slsch_soft_bit);
	free(start_rb);

	return 0;
}

void LOG_MATRIX(
    const char *filename,
    const int row_count,
    const int colmn_count,
    const int mode, // 1 - row direction, 0 - column direction
    c16_t **data
) {
    FILE *fp = fopen(filename, "w");
    if (mode != 0 && mode != 1) {
        LOG_E(PHY, "Invalid mode. mode is expected to be 0: column direction or 1: row direction\n");
        return;
    }

    if (mode == 0) {
        for (int i = 0; i != row_count; i++) {
            for (int j = 0; j != colmn_count; j++) {
                fprintf(fp, "%d,%d\n", data[i][j].r, data[i][j].i);
            }
        }
    }

    if (mode == 1) {
        for (int j = 0; j != colmn_count; j++) {
            for (int i = 0; i != row_count; i++) {
                fprintf(fp, "%d,%d\n", data[i][j].r, data[i][j].i);
            }
        }
    }
    fclose(fp);
}
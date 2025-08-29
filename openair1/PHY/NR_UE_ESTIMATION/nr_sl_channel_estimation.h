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

#include <string.h>

#include "PHY/sse_intrin.h"
#include "PHY/NR_REFSIG/nr_refsig.h"
#include "PHY/NR_REFSIG/refsig_defs_ue.h"
#include "PHY/NR_REFSIG/dmrs_nr.h"
#include "PHY/NR_REFSIG/ptrs_nr.h"
#include "PHY/NR_TRANSPORT/nr_transport_proto.h"
#include "PHY/NR_UE_TRANSPORT/srs_modulation_nr.h"
#include "PHY/MODULATION/modulation_UE.h"

#include "PHY/NR_REFSIG/ul_ref_seq_nr.h"

#ifndef __NR_SL_CHANNEL_ESTIMATION_H__
#define __NR_SL_CHANNEL_ESTIMATION_H__


void nr_pssch_channel_estimation(
	PHY_VARS_NR_UE *UE,
	sl_nr_rx_config_pssch_sci_pdu_t *pssch_pdu,

    const uint8_t slot_index,
    unsigned short *start_rb,
    const uint32_t PSCCH_N_ID,
    
    uint32_t *nVar,
    uint32_t *rsrpDMRS,
    c16_t rxdataF[][UE->frame_parms.samples_per_slot_wCP]
);

#endif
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

#ifndef __NR_SOFT_BIT_DEMAPPER_H__
#define __NR_SOFT_BIT_DEMAPPER_H__

#include "PHY/TOOLS/simd_helper.h"

void qpsk_llr_demapper(
	int32_t *input_symbol, 
	uint32_t N_RE,
	int16_t output_llr[N_RE << 1] // order is 2
);

void qam16_llr_demapper(
	int32_t *input_symbol, 
	uint32_t N_RE,
    int16_t gain,
	int16_t output_llr[N_RE << 2] // order is 4
);

void qam64_llr_demapper(
	int32_t *input_symbol, 
	uint32_t N_RE,
    int16_t gain,
	int16_t output_llr[N_RE*6] // order is 6
);

void nr_soft_bit_demapper(
	int32_t *source_data,
    uint8_t  Qm,
	uint32_t N_RE,
    int16_t gain,
    int16_t sink_llr[Qm*N_RE]
);

#endif /* __NR_SOFT_BIT_DEMAPPER_H__ */
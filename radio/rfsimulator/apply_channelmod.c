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
* Author and copyright: Laurent Thomas, open-cells.com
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


#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <stdbool.h>
#include <errno.h>


#include <common/utils/assertions.h>
#include <common/utils/LOG/log.h>
#include <common/config/config_userapi.h>
#include <openair1/SIMULATION/TOOLS/sim.h>
#include <common/utils/telnetsrv/telnetsrv.h>
#include <common/utils/load_module_shlib.h>
#include "rfsimulator.h"

/*
  RF Channel Simulator
  
  Applies channel effects including:
  - Path loss (gain/loss, signal power decay)
  - Multi-path propagation (convolution with channel impulse response)
  - AWGN noise
  
  Gain control:
  - Fixed gain in dB, target power in dBm, or AGC
  - AGC not re-implemented here; handled by UE via set_gain() calls
  - Linear amplitude: lin_amp = pow(10.0, 0.05*txpwr_dBm)/sqrt(nb_tx_antennas)
  
  Channel regeneration:
  - Legacy: regenerate each subframe (UL), each frame (DL)
  - Can be regenerated via random_channel(desc, 0) or kept across subframes
*/

// Normalized amplitude for OAI signal processing
#define OAI_NORMALIZED_AMPLITUDE 32767 // 16q15 format

/**
 * @brief Safe modulo operation that handles negative values correctly
 * @param value The value to take modulo of
 * @param modulus The modulus (must be positive)
 * @return Non-negative result in range [0, modulus)
 */
static inline int safe_circular_index(int64_t value, int modulus) {
  int result = value % modulus;
  return (result >= 0) ? result : result + modulus;
}

//-----------------------------------------------------------------
// Calculate total power (with DC component)
// Simpler and faster when DC removal is not needed
//-----------------------------------------------------------------
static inline int32_t compute_energy(const int32_t *input, uint32_t length)
{
  if (length == 0) return 0;
  
  __m128i in, in_clp, i16_min;
  __m128 sum_power, recp;
  
  sum_power = _mm_setzero_ps();
  i16_min = _mm_set1_epi16(SHRT_MIN);
  recp = _mm_rcp_ps(_mm_cvtepi32_ps(_mm_set1_epi32(length)));
  
  uint32_t i;
  for (i = 0; i < (length >> 2); i++) {
    in = _mm_loadu_si128((__m128i *)input);
    in_clp = _mm_subs_epi16(in, _mm_cmpeq_epi16(in, i16_min));
    sum_power = _mm_add_ps(sum_power, _mm_cvtepi32_ps(_mm_madd_epi16(in_clp, in_clp)));
    input += 4;
  }
  
  // Handle remainder
  const int16_t *input16 = (const int16_t *)input;
  float remainder = 0.0f;
  for (uint32_t j = (length & ~3); j < length; j++) {
    int16_t I = input16[0];
    int16_t Q = input16[1];
    if (I == SHRT_MIN) I++;
    if (Q == SHRT_MIN) Q++;
    remainder += (float)(I * I + Q * Q);
    input16 += 2;
  }
  
  __m128 avg = _mm_dp_ps(sum_power, recp, 0xF1);
  float total = _mm_cvtss_f32(avg) + remainder / length;
  
  return (int32_t)(total + 0.5f);
}

static inline bool log_rf_channel_stats(
  const c16_t *input_sig,
  const c16_t *output_sig,
  uint32_t nbSamples,
  uint64_t TS,
  uint32_t CirSize,
  int nbTx,
  double path_loss_dB,
  double configured_noise_dB
) {
  uint64_t input_start = (TS * nbTx) % CirSize;
  if (input_start + nbSamples > CirSize) {
    return false;
  }
  
  const double Q15_TO_DB = -300.0 * log10(2.0);
  
  double input_power_dBm = 10.0 * log10((double)compute_energy((int32_t *)&input_sig[input_start], nbSamples)) + Q15_TO_DB;
  double output_power_dBm = 10.0 * log10((double)compute_energy((int32_t *)output_sig, nbSamples)) + Q15_TO_DB;
  double expected_signal_dBm = input_power_dBm + path_loss_dB;
  
  double signal_linear = pow(10.0, expected_signal_dBm / 10.0);
  double output_linear = pow(10.0, output_power_dBm / 10.0);
  double noise_linear = fmax(output_linear - signal_linear, 1e-20);
  double measured_noise_dBm = 10.0 * log10(noise_linear);
  double snr_dB = output_power_dBm - measured_noise_dBm;
  
  if (snr_dB > 1 && snr_dB < 50) {
    LOG_I(HW, "RF: Pin=%+6.2f dB | Pout=%+6.2f dB | Loss=%+6.2f dB | Noise=%+6.2f dB | SNR=%+6.2f dB\n",
          input_power_dBm, 
          output_power_dBm, 
          path_loss_dB, 
          measured_noise_dBm,
          snr_dB);
  }

  return true;
}

/**
 * @brief Applies channel model and noise to input signal
 * 
 * Performs convolution with channel impulse response, applies path loss,
 * and adds AWGN noise to simulate RF channel propagation.
 * 
 * @param input_sig Input signal buffer (circular buffer, interleaved by TX antennas)
 * @param after_channel_sig Output signal buffer (MUST be pre-initialized; this function accumulates)
 * @param rxAnt Receive antenna index
 * @param channelDesc Channel descriptor containing impulse response and parameters
 * @param nbSamples Number of samples to process
 * @param TS Timestamp/offset in the circular buffer
 * @param CirSize Size of the circular buffer
 * 
 * @note after_channel_sig is NOT zeroed by this function - values are accumulated.
 *       Caller must initialize the buffer appropriately before calling.
 * @note path_loss_dB should contain total path gain: TX gain + path loss + RX gain
 * @note Using 20*log10 convention for voltage/amplitude (not power)
 */
void rxAddInput(const c16_t *input_sig,
                c16_t *after_channel_sig,
                int rxAnt,
                channel_desc_t *channelDesc,
                int nbSamples,
                uint64_t TS,
                uint32_t CirSize) {
  
  // Path loss: total RF path gain (TX gain + path loss + RX gain + antenna gains)
  // Using 20*log10 for voltage/amplitude domain
  const double pathLossLinear = pow(10.0, channelDesc->path_loss_dB / 20.0);
  
  // AWGN noise energy per sample
  // Since I and Q are independent: Total Noise Power = 2 × (single component power)
  const double per_component_noise_power_dB = channelDesc->noise_power_dB - 10.0 * log10(2.0);
  const double noise_per_sample = pow(10.0, per_component_noise_power_dB / 20.0) * OAI_NORMALIZED_AMPLITUDE;
  
  const int dd = abs(channelDesc->channel_offset);
  const int nbTx = channelDesc->nb_tx;

  const int64_t ts_offset = (int64_t)TS - dd;

  for (int i = 0; i < nbSamples; i++) {
    double rx_r = 0.0;  // Use double for accumulation to reduce rounding errors
    double rx_i = 0.0;

    const int64_t sample_base = ts_offset + i;

    // Convolve with channel impulse response for all TX antennas
    for (int txAnt = 0; txAnt < nbTx; txAnt++) {
      const struct complexd *channelModel = channelDesc->ch[rxAnt + (txAnt * channelDesc->nb_rx)];

      for (int l = 0; l < (int)channelDesc->channel_length; l++) {
        // Calculate circular buffer index safely
        // Note: Current design uses interleaved antennas in circular buffer
        // TODO: Consider separating antennas into individual flows for better flexibility
        int64_t buffer_position = (int64_t)(sample_base - l) * nbTx + txAnt;
        const int idx = safe_circular_index(buffer_position, CirSize);
        
        const struct complex16 tx16 = input_sig[idx];
        const struct complexd chan = channelModel[l];
        
        // Complex multiplication: (a + jb) * (c + jd) = (ac - bd) + j(ad + bc)
        rx_r += tx16.r * chan.r - tx16.i * chan.i;
        rx_i += tx16.i * chan.r + tx16.r * chan.i;
      }
    }
    const double noise_r = noise_per_sample * gaussZiggurat(0.0, 1.0);
    const double noise_i = noise_per_sample * gaussZiggurat(0.0, 1.0);

    // Apply path loss and add AWGN noise (independent I and Q)
    after_channel_sig[i].r += lround(rx_r * pathLossLinear + noise_r);
    after_channel_sig[i].i += lround(rx_i * pathLossLinear + noise_i);
  }

  // Log channel stats
  log_rf_channel_stats(input_sig, after_channel_sig, nbSamples, TS, CirSize,
    nbTx, channelDesc->path_loss_dB, channelDesc->noise_power_dB);
}
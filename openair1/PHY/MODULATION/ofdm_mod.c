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

/*
* @defgroup _PHY_MODULATION_
* @ingroup _physical_layer_ref_implementation_
* @{
\section _phy_modulation_ OFDM Modulation Blocks
This section deals with basic functions for OFDM Modulation.



*/

#include "PHY/defs_eNB.h"
#include "PHY/defs_gNB.h"
#include "PHY/impl_defs_top.h"
#include "PHY/impl_defs_nr.h"
#include "common/utils/LOG/log.h"
#include "common/utils/LOG/vcd_signal_dumper.h"
#include "modulation_common.h"
#include "PHY/LTE_TRANSPORT/transport_common_proto.h"
//#define DEBUG_OFDM_MOD


void normal_prefix_mod(int32_t *txdataF,int32_t *txdata,uint8_t nsymb,LTE_DL_FRAME_PARMS *frame_parms)
{


  PHY_ofdm_mod((int *)txdataF,        // input
               (int *)txdata,         // output
               frame_parms->ofdm_symbol_size,

               1,                 // number of symbols
               frame_parms->nb_prefix_samples0,               // number of prefix samples
               CYCLIC_PREFIX);
  PHY_ofdm_mod((int *)txdataF+frame_parms->ofdm_symbol_size,        // input
               (int *)txdata+OFDM_SYMBOL_SIZE_COMPLEX_SAMPLES0,         // output
               frame_parms->ofdm_symbol_size,
               nsymb-1,
               frame_parms->nb_prefix_samples,               // number of prefix samples
               CYCLIC_PREFIX);
  

  
}

void nr_normal_prefix_mod(c16_t *txdataF, c16_t *txdata, uint8_t nsymb, const NR_DL_FRAME_PARMS *frame_parms, uint32_t slot)
{
  // This function works only slot wise. For more generic symbol generation refer nr_feptx0()
  LOG_D(NR_PHY,"normal_prefix_mod: prefix0 %d, prefix %d, nsymb %d\n",frame_parms->nb_prefix_samples0,frame_parms->nb_prefix_samples,nsymb); 
  if (frame_parms->numerology_index != 0) { // case where numerology != 0
    if (!(slot%(frame_parms->slots_per_subframe/2))) {
      PHY_ofdm_mod((int *)txdataF,
                   (int *)txdata,
                   frame_parms->ofdm_symbol_size,
                   1,
                   frame_parms->nb_prefix_samples0,
                   CYCLIC_PREFIX);
      PHY_ofdm_mod((int *)txdataF + frame_parms->ofdm_symbol_size,
                   (int *)txdata + frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples0,
                   frame_parms->ofdm_symbol_size,
                   nsymb - 1,
                   frame_parms->nb_prefix_samples,
                   CYCLIC_PREFIX);
    }
    else {
      PHY_ofdm_mod((int *)txdataF,
                   (int *)txdata,
                   frame_parms->ofdm_symbol_size,
                   nsymb,
                   frame_parms->nb_prefix_samples,
                   CYCLIC_PREFIX);
    }
  }
  else { // numerology = 0, longer CP for every 7th symbol
      PHY_ofdm_mod((int *)txdataF,
                   (int *)txdata,
                   frame_parms->ofdm_symbol_size,
                   1,
                   frame_parms->nb_prefix_samples0,
                   CYCLIC_PREFIX);
      PHY_ofdm_mod((int *)txdataF + frame_parms->ofdm_symbol_size,
                  (int *)txdata + frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples0,
                  frame_parms->ofdm_symbol_size,
                  6,
                  frame_parms->nb_prefix_samples,
                  CYCLIC_PREFIX);
      PHY_ofdm_mod((int *)txdataF + 7*frame_parms->ofdm_symbol_size,
                   (int *)txdata + 6*(frame_parms->ofdm_symbol_size+frame_parms->nb_prefix_samples)
                                 + frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples0,
                   frame_parms->ofdm_symbol_size,
                   1,
                   frame_parms->nb_prefix_samples0,
                   CYCLIC_PREFIX);
      PHY_ofdm_mod((int *)txdataF + 8 * frame_parms->ofdm_symbol_size,
                   (int *)txdata + 6 * (frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples)
                                 + 2*(frame_parms->ofdm_symbol_size + frame_parms->nb_prefix_samples0),
                   frame_parms->ofdm_symbol_size,
                   6,
                   frame_parms->nb_prefix_samples,
                   CYCLIC_PREFIX);
  }

}

void PHY_ofdm_mod(int *input,                       /// pointer to complex input
                  int *output,                      /// pointer to complex output
                  int fftsize,            /// FFT_SIZE
                  unsigned char nb_symbols,         /// number of OFDM symbols
                  unsigned short nb_prefix_samples,  /// cyclic prefix length
                  Extension_t etype                /// type of extension
                 )
{

  if(nb_symbols == 0) return;

  int16_t temp[2*2*6144*4] __attribute__((aligned(32)));
  int i,j;

  volatile int *output_ptr=(int*)0;

  int *temp_ptr=(int*)0;
  idft_size_idx_t idftsize;

  switch (fftsize) {
  case 128:
    idftsize = IDFT_128;
    break;

  case 256:
    idftsize = IDFT_256;
    break;

  case 512:
    idftsize = IDFT_512;
    break;

  case 768:
    idftsize = IDFT_768;
    break;

  case 1024:
    idftsize = IDFT_1024;
    break;

  case 1536:
    idftsize = IDFT_1536;
    break;

  case 2048:
    idftsize = IDFT_2048;
    break;

  case 3072:
    idftsize = IDFT_3072;
    break;

  case 4096:
    idftsize = IDFT_4096;
    break;

  case 6144:
    idftsize= IDFT_6144;
    break;

 case 12288:
    idftsize= IDFT_12288;
    break;

 case 24576:
    idftsize= IDFT_24576;
    break;

  default:
    idftsize = IDFT_512;
    break;
  }

#ifdef DEBUG_OFDM_MOD
  printf("[PHY] OFDM mod (size %d,prefix %d) Symbols %d, input %p, output %p\n",
      fftsize,nb_prefix_samples,nb_symbols,input,output);
#endif



  for (i=0; i<nb_symbols; i++) {

#ifdef DEBUG_OFDM_MOD
    printf("[PHY] symbol %d/%d offset %d (%p,%p -> %p)\n",i,nb_symbols,i*fftsize+(i*nb_prefix_samples),input,&input[i*fftsize],&output[(i*fftsize) + ((i)*nb_prefix_samples)]);
#endif

    // on AVX2 need 256-bit alignment
    idft(idftsize,(int16_t *)&input[i*fftsize],
         (int16_t *)temp,
         1);

    // Copy to frame buffer with Cyclic Extension
    // Note:  will have to adjust for synchronization offset!

    switch (etype) {
    case CYCLIC_PREFIX:
      output_ptr = &output[(i*fftsize) + ((1+i)*nb_prefix_samples)];
      temp_ptr = (int *)temp;


      //      msg("Doing cyclic prefix method\n");

      {
        memcpy((void*)output_ptr,(void*)temp_ptr,fftsize<<2);
      }
      memcpy((void*)&output_ptr[-nb_prefix_samples],(void*)&output_ptr[fftsize-nb_prefix_samples],nb_prefix_samples<<2);
      break;

    case CYCLIC_SUFFIX:


      output_ptr = &output[(i*fftsize)+ (i*nb_prefix_samples)];

      temp_ptr = (int *)temp;

      //      msg("Doing cyclic suffix method\n");

      for (j=0; j<fftsize ; j++) {
        output_ptr[j] = temp_ptr[2*j];
      }


      for (j=0; j<nb_prefix_samples; j++)
        output_ptr[fftsize+j] = output_ptr[j];

      break;

    case ZEROS:

      break;

    case NONE:

      //      msg("NO EXTENSION!\n");
      output_ptr = &output[fftsize];

      temp_ptr = (int *)temp;

      for (j=0; j<fftsize ; j++) {
        output_ptr[j] = temp_ptr[2*j];


      }

      break;

    default:
      break;

    }



  }


}


void do_OFDM_mod(c16_t **txdataF, c16_t **txdata, uint32_t frame,uint16_t next_slot, LTE_DL_FRAME_PARMS *frame_parms)
{

  int aa, slot_offset, slot_offset_F;

  slot_offset_F = (next_slot)*(frame_parms->ofdm_symbol_size)*((frame_parms->Ncp==1) ? 6 : 7);
  slot_offset = (next_slot)*(frame_parms->samples_per_tti>>1);

  for (aa=0; aa<frame_parms->nb_antennas_tx; aa++) {
    if (is_pmch_subframe(frame,next_slot>>1,frame_parms)) {
      if ((next_slot%2)==0) {
        LOG_D(PHY,"Frame %d, subframe %d: Doing MBSFN modulation (slot_offset %d)\n",frame,next_slot>>1,slot_offset);
        PHY_ofdm_mod((int *)&txdataF[aa][slot_offset_F],        // input
                     (int *)&txdata[aa][slot_offset],         // output
                     frame_parms->ofdm_symbol_size,                
                     12,                 // number of symbols
                     frame_parms->ofdm_symbol_size>>2,               // number of prefix samples
                     CYCLIC_PREFIX);

        if (frame_parms->Ncp == EXTENDED)
          PHY_ofdm_mod((int *)&txdataF[aa][slot_offset_F],        // input
                       (int *)&txdata[aa][slot_offset],         // output
                       frame_parms->ofdm_symbol_size,                
                       2,                 // number of symbols
                       frame_parms->nb_prefix_samples,               // number of prefix samples
                       CYCLIC_PREFIX);
        else {
          LOG_D(PHY,"Frame %d, subframe %d: Doing PDCCH modulation\n",frame,next_slot>>1);
          normal_prefix_mod((int32_t *)&txdataF[aa][slot_offset_F],
                            (int32_t *)&txdata[aa][slot_offset],
                            2,
                            frame_parms);
        }
      }
    } else {
      if (frame_parms->Ncp == EXTENDED)
        PHY_ofdm_mod((int *)&txdataF[aa][slot_offset_F],        // input
                     (int *)&txdata[aa][slot_offset],         // output
                     frame_parms->ofdm_symbol_size,                
                     6,                 // number of symbols
                     frame_parms->nb_prefix_samples,               // number of prefix samples
                     CYCLIC_PREFIX);
      else {
        normal_prefix_mod((int32_t *)&txdataF[aa][slot_offset_F],
                          (int32_t *)&txdata[aa][slot_offset],
                          7,
                          frame_parms);
      }
    }
  }

}

void apply_nr_rotation_TX(const NR_DL_FRAME_PARMS *fp,
                          c16_t *txdataF,
                          const c16_t *symbol_rotation,
                          int slot,
                          int nb_rb,
                          int first_symbol,
                          int nsymb)
{
  int symb_offset = (slot % fp->slots_per_subframe) * fp->symbols_per_slot;

  symbol_rotation += symb_offset;

  for (int sidx = first_symbol; sidx < first_symbol + nsymb; sidx++) {
    const c16_t *this_rotation = symbol_rotation + sidx;
    c16_t *this_symbol = (txdataF) + sidx * fp->ofdm_symbol_size;

    LOG_D(PHY,"Rotating symbol %d, slot %d, symbol_subframe_index %d (%d,%d)\n",
      sidx,
      slot,
      sidx + symb_offset,
      this_rotation->r,
      this_rotation->i);

    if (nb_rb & 1) {
      rotate_cpx_vector(this_symbol, this_rotation, this_symbol,
                        (nb_rb + 1) * 6, 15);
      rotate_cpx_vector(this_symbol + fp->first_carrier_offset - 6,
                        this_rotation,
                        this_symbol + fp->first_carrier_offset - 6,
                        (nb_rb + 1) * 6, 15);
    } else {
      rotate_cpx_vector(this_symbol, this_rotation, this_symbol,
                        nb_rb * 6, 15);
      rotate_cpx_vector(this_symbol + fp->first_carrier_offset,
                        this_rotation,
                        this_symbol + fp->first_carrier_offset,
                        nb_rb * 6, 15);
    }
  }
}

#define DEFAULT_FRACTION_SIZE 15

void c16_to_fftw_avx(
  const c16_t *input, 
  fftw_complex *output, 
  int N, 
  uint8_t fraction_size
) {
  const __m256d scale = _mm256_set1_pd(1.0 / (1 << fraction_size));

  for (int i = 0; i < N - 3; i += 4) {
    // Load 8 int16_t (4 complex numbers)
    __m128i vec = _mm_loadu_si128((const __m128i*)&input[i]);

    // Sign-extend 8 int16_t to 8 int32_t
    __m256i vec_i32 = _mm256_cvtepi16_epi32(vec);

    // Split into lower and upper halves (4 components each)
    __m128i lo_i32 = _mm256_castsi256_si128(vec_i32);
    __m128i hi_i32 = _mm256_extracti128_si256(vec_i32, 1);

    // Convert to doubles and scale
    __m256d lo_f64 = _mm256_mul_pd(_mm256_cvtepi32_pd(lo_i32), scale);
    __m256d hi_f64 = _mm256_mul_pd(_mm256_cvtepi32_pd(hi_i32), scale);

    // Direct store in FFTW-compatible layout
    _mm256_storeu_pd(&output[i][0], lo_f64);    // Stores elements i and i+1
    _mm256_storeu_pd(&output[i+2][0], hi_f64);  // Stores elements i+2 and i+3
  }
}

void fftw_to_c16_avx(
  const fftw_complex *input, 
  c16_t *output, 
  int N, 
  uint8_t fraction_size
) {
  const __m256d scale = _mm256_set1_pd(1U << fraction_size);

  for (int i = 0; i < N - 3; i += 4) {
    // Load 4 complex numbers (8 doubles: 4 real, 4 imaginary)
    __m256d vec0 = _mm256_loadu_pd((const double*)&input[i]);     // re0, im0, re1, im1
    __m256d vec1 = _mm256_loadu_pd((const double*)&input[i + 2]); // re2, im2, re3, im3

    // Extract real and imaginary parts
    // vec0: re0, im0, re1, im1
    // vec1: re2, im2, re3, im3
    __m256d real_d = _mm256_permute4x64_pd(_mm256_shuffle_pd(vec0, vec1, 0x0), 0xD8); // re0, re1, re2, re3
    __m256d imag_d = _mm256_permute4x64_pd(_mm256_shuffle_pd(vec0, vec1, 0xF), 0xD8); // im0, im1, im2, im3

    // Scale and convert to int32_t
    __m256d scaled_real = _mm256_mul_pd(real_d, scale);
    __m256d scaled_imag = _mm256_mul_pd(imag_d, scale);

    __m128i real_i32 = _mm256_cvtpd_epi32(scaled_real); // 4x int32_t
    __m128i imag_i32 = _mm256_cvtpd_epi32(scaled_imag); // 4x int32_t

    // Interleave real and imaginary parts
    __m128i lo = _mm_unpacklo_epi32(real_i32, imag_i32); // re0, im0, re1, im1
    __m128i hi = _mm_unpackhi_epi32(real_i32, imag_i32); // re2, im2, re3, im3

    // Pack to 16-bit integers
    __m128i packed = _mm_packs_epi32(lo, hi); // re0, im0, re1, im1, re2, im2, re3, im3

    // Store results
    _mm_storeu_si128((__m128i*)&output[i], packed);
  }
}

void c16_to_fftw(const c16_t *input, fftw_complex *output, int N) {
  for (uint16_t i = 0; i != N; i++) {
    output[i][0] = (double)(input[i].r) * (1.0 / (1 << DEFAULT_FRACTION_SIZE)); // real part
    output[i][1] = (double)(input[i].i) * (1.0 / (1 << DEFAULT_FRACTION_SIZE)); // imag part
  }
}

void fftw_to_c16(const fftw_complex *input, c16_t *output, int N) {
  for (int i = 0; i < N; i++) { // Use "int" for loop index
    // Scale and clamp to 16-bit range
    double real = input[i][0] * (1 << DEFAULT_FRACTION_SIZE);
    double imag = input[i][1] * (1 << DEFAULT_FRACTION_SIZE);
    
    output[i].r = (int16_t)round(fmax(fmin(real, INT16_MAX), INT16_MIN));
    output[i].i = (int16_t)round(fmax(fmin(imag, INT16_MAX), INT16_MIN));
  }
}

void init_nr_fft_interface(
	nr_fft_interface_type *interface, 
	const NR_DL_FRAME_PARMS *params, 
	int direction
) {
    interface->direction = direction;
    interface->fft_size = params->ofdm_symbol_size;
    interface->source_data = (fftw_complex*) fftw_malloc(interface->fft_size * sizeof(fftw_complex));
    interface->sink_data = (fftw_complex*) fftw_malloc(interface->fft_size * sizeof(fftw_complex));
    interface->plan = (fftw_plan*) malloc(sizeof(fftw_plan));

    *(interface->plan) = fftw_plan_dft_1d(
      interface->fft_size,
      interface->source_data,
      interface->sink_data,
      interface->direction,
      FFTW_ESTIMATE
    );
}

void free_nr_fft_interface(nr_fft_interface_type *interface) {
	fftw_destroy_plan(*(interface->plan));
  free(interface->plan);

	fftw_free(interface->source_data);
	fftw_free(interface->sink_data);
}

int nr_fft_core(
  nr_fft_interface_type* nr_fft_interface,
  const uint16_t symbol_count,
  const uint16_t cyclic_prefix_count,
  const uint16_t symbol_offset,
  const uint8_t time_domain_fraction,
  const uint8_t frequency_domain_fraction,
  const c16_t *input,
  c16_t *output
) {
  // Initialize FFTW threads
  // fftw_init_threads();
  // fftw_plan_with_nthreads(2);
  uint16_t fft_size = nr_fft_interface->fft_size;
  int direction = nr_fft_interface->direction;

  if (direction != FFTW_FORWARD && direction != FFTW_BACKWARD) {
    LOG_E(PHY, "Invalid FFT direction (%d).\n", direction);
    return -1;
  }
  
	// fftw_complex *source_data = (fftw_complex*) fftw_malloc(fft_size * sizeof(fftw_complex));
	// fftw_complex *sink_data = (fftw_complex*) fftw_malloc(fft_size * sizeof(fftw_complex));

	// fftw_plan plan = fftw_plan_dft_1d(
	// 	fft_size, 
	// 	source_data,
	// 	sink_data,
	// 	direction, // Direction: FFTW_FORWARD or FFTW_BACKWARD
	// 	FFTW_MEASURE // Planning flag (FFTW_ESTIMATE or FFTW_MEASURE)
	// );
  
  const c16_t *input_ptr;
  c16_t *output_ptr;

  uint8_t forward_fraction = (direction == FFTW_BACKWARD) ? 
    frequency_domain_fraction: time_domain_fraction;

  uint8_t backward_fraction = (direction == FFTW_BACKWARD) ? 
    (time_domain_fraction - log2(fft_size)): frequency_domain_fraction;

  #pragma omp parallel for
  for (uint32_t i = 0; i != symbol_count; i++) {
    if (direction == FFTW_BACKWARD) { // modulation
      input_ptr = (input + i * fft_size); // grid

      output_ptr = (
        output + 
        (i * fft_size) + 
        ((i + 1) * cyclic_prefix_count)
      );
    } else { // demodulation
      input_ptr = ( // waveform
        input + cyclic_prefix_count + 
        i * (fft_size + cyclic_prefix_count)
      );

      // CP compensation
      memcpy(
        (void *)(input_ptr + fft_size - symbol_offset), 
        (void *)(input_ptr - symbol_offset), 
        symbol_offset * sizeof(c16_t)
      );

      output_ptr = (output + i * fft_size);
    }

    c16_to_fftw_avx(
      input_ptr,
      nr_fft_interface->source_data,
      fft_size,
      forward_fraction
    );

    // uint64_t start = rdtsc_oai();
    // FFT
    fftw_execute(*(nr_fft_interface->plan));

    // uint64_t end = rdtsc_oai();
    // printf("Time elapsed: %f seconds\n", (double)(end - start) / (2.59e9));    
    
    fftw_to_c16_avx(
      nr_fft_interface->sink_data,
      output_ptr,
      fft_size,
      backward_fraction
    );
    
    // CP insert
    if (direction == FFTW_BACKWARD) {
      memcpy(
        (void *)(output_ptr - cyclic_prefix_count), 
        (void *)(output_ptr + fft_size - cyclic_prefix_count), 
        cyclic_prefix_count * sizeof(c16_t)
      );
    }
  }
  
  // fftw_destroy_plan(plan);
	// fftw_free(source_data);
	// fftw_free(sink_data);
  // fftw_cleanup_threads();

  return 0;
}

void nr_ofdm_modulation(
  const NR_DL_FRAME_PARMS *carrier_config,
  nr_fft_interface_type *nr_fft_interface,
  const uint8_t time_domain_fraction,
  const uint8_t frequency_domain_fraction,
  const c16_t *input,
  c16_t *output
) {
  uint16_t fft_size = carrier_config->ofdm_symbol_size;

  nr_fft_core(
    nr_fft_interface,
    1,
    carrier_config->nb_prefix_samples0,
    0,
    time_domain_fraction,
    frequency_domain_fraction,
    input,
    output
  );

  nr_fft_core(
    nr_fft_interface,
    carrier_config->symbols_per_slot - 1,
    carrier_config->nb_prefix_samples,
    0,
    time_domain_fraction,
    frequency_domain_fraction,
    input + fft_size,
    output + fft_size + carrier_config->nb_prefix_samples0
  );
}

void nr_ofdm_demodulation(
  const NR_DL_FRAME_PARMS *carrier_config,
  nr_fft_interface_type *nr_fft_interface,
  const uint8_t time_domain_fraction,
  const uint8_t frequency_domain_fraction,
  const c16_t *input,
  c16_t *output
) {
  uint16_t fft_size = carrier_config->ofdm_symbol_size;

  uint16_t first_symbol_offset = 
    (carrier_config->nb_prefix_samples0 / carrier_config->ofdm_offset_divisor);

  uint16_t normal_symbol_offset = 
    (carrier_config->nb_prefix_samples / carrier_config->ofdm_offset_divisor);

  nr_fft_core(
    nr_fft_interface,
    1,
    carrier_config->nb_prefix_samples0,
    first_symbol_offset,
    time_domain_fraction,
    frequency_domain_fraction,
    input,
    output
  );

  nr_fft_core(
    nr_fft_interface,
    carrier_config->symbols_per_slot - 1,
    carrier_config->nb_prefix_samples,
    normal_symbol_offset,
    time_domain_fraction,
    frequency_domain_fraction,
    input + fft_size + carrier_config->nb_prefix_samples0,
    output + fft_size
  );
}
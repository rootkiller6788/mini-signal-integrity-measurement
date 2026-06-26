/*
 * tdr_analysis.h - Time-Domain Reflectometry for Crosstalk Analysis
 *
 * L1: TDR impedance profile, TDT (time-domain transmission), NEXT/FEXT waveforms
 * L2: Time-domain vs frequency-domain equivalence
 * L5: TDR-based crosstalk extraction algorithms
 * L6: TDR/TDT measurement of coupled lines, differential TDR
 *
 * References:
 *   Bogatin Ch.11 (TDR and TDT measurements)
 *   Keysight App Note 5989-9182EN (TDR measurements of crosstalk)
 *   Dascher 1996, "Measuring Crosstalk with TDR", Tek App Note
 *
 * Courses:
 *   Michigan EECS 411 (Microwave measurement techniques)
 *   Stanford EE247 (Optical/high-speed measurements)
 *   TU Munich High-Frequency Engineering (TDR metrology)
 *   Berkeley EE117 (Time-domain EM measurements)
 */

#ifndef TDR_ANALYSIS_H
#define TDR_ANALYSIS_H

#include "crosstalk_defs.h"
#include "coupled_tline.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: TDR Impedance Profile
 * ========================================================================== */

/*
 * compute_tdr_impedance_profile - Compute impedance vs distance from
 *   TDR reflection waveform.
 *
 * L1 definition. From Bogatin 2010 Sec.11.2.
 *
 *   Z(z) = Z0 * (1 + rho(t)) / (1 - rho(t))
 *   where rho(t) = V_reflected(t) / V_incident
 *   and z = vp * t / 2
 *
 * Parameters:
 *   tdr_waveform  - reflected voltage waveform [V] (num_samples long)
 *   num_samples   - number of samples
 *   dt            - time step [s]
 *   vp            - phase velocity [m/s]
 *   z0            - reference impedance [ohm]
 *   profile_z     - output: impedance values [ohm] at each sample
 *   profile_dist  - output: distance values [m] at each sample
 */
void compute_tdr_impedance_profile(const double *tdr_waveform,
                                   uint32_t num_samples,
                                   double dt,
                                   double vp,
                                   double z0,
                                   double *profile_z,
                                   double *profile_dist);

/*
 * generate_tdr_step - Generate an ideal TDR step waveform with finite
 *   rise time.
 *
 * L1/L5: TDR signal generation. Models the step as:
 *   V(t) = V_amplitude * (1 - exp(-2.2 * t / t_rise))  for t >= 0
 *
 * Parameters:
 *   config       - TDR configuration
 *   waveform     - output: time-domain step waveform [V]
 *   time_axis    - output: time values [s]
 */
void generate_tdr_step(const tdr_config_t *config,
                       double *waveform,
                       double *time_axis);

/* ==========================================================================
 * L5: TDR-based Crosstalk Extraction
 * ========================================================================== */

/*
 * extract_next_from_tdr - Extract NEXT from TDR measurement.
 *
 * L5 algorithm: Two-port TDR measurement. Drive port 1 with TDR step,
 * measure response at port 3 (near-end of victim line).
 *
 * The NEXT waveform is the TDT (time-domain transmission) from port 1
 * to port 3, normalized by the incident step amplitude.
 *
 *   NEXT(t) = V_port3(t) / V_incident
 *
 * Parameters:
 *   config        - TDR configuration
 *   tdr_port3     - measured waveform at port 3 (victim near end) [V]
 *   num_samples   - number of samples
 *   tdr_result    - output: time-domain crosstalk result
 *
 * Returns: 0 on success
 */
int extract_next_from_tdr(const tdr_config_t *config,
                          const double *tdr_port3,
                          uint32_t num_samples,
                          tdr_crosstalk_t *tdr_result);

/*
 * extract_fext_from_tdr - Extract FEXT from TDR measurement.
 *
 * L5 algorithm: TDT measurement at port 4 (far end of victim line).
 *
 *   FEXT(t) = V_port4(t) / V_incident
 *
 * Note: FEXT arrives after the propagation delay of the victim line,
 * while NEXT arrives immediately (at near end).
 */
int extract_fext_from_tdr(const tdr_config_t *config,
                          const double *tdr_port4,
                          uint32_t num_samples,
                          tdr_crosstalk_t *tdr_result);

/*
 * compute_tdr_crosstalk_peaks - Find peak NEXT and FEXT amplitudes
 *   and FWHM pulse widths from time-domain waveforms.
 *
 * L5 algorithm: Peak detection and FWHM measurement.
 *
 * Parameters:
 *   result - tdr_crosstalk_t structure (input waveforms, output peaks)
 */
void compute_tdr_crosstalk_peaks(tdr_crosstalk_t *result);

/* ==========================================================================
 * L2/L5: Differential TDR
 * ========================================================================== */

/*
 * differential_tdr_crosstalk - Perform differential TDR crosstalk
 *   measurement.
 *
 * L2 concept: Differential signaling uses two complementary signals.
 * Crosstalk can be:
 *   - Differential to differential (main concern)
 *   - Differential to common-mode (mode conversion)
 *   - Common-mode to differential (EMI susceptibility)
 *
 * L5 algorithm: Stimulate with differential step, measure differential
 *   response on victim pair.
 *
 * Parameters:
 *   config         - TDR config (differential_mode must be 1)
 *   victim_diff_wf - measured differential waveform on victim [V]
 *   num_samples    - number of samples
 *   result         - output: time-domain crosstalk
 *
 * Returns: 0 on success
 */
int differential_tdr_crosstalk(const tdr_config_t *config,
                               const double *victim_diff_wf,
                               uint32_t num_samples,
                               tdr_crosstalk_t *result);

/*
 * compute_mode_conversion - Compute differential-to-common-mode
 *   conversion from TDR measurements.
 *
 * L2 concept: Mode conversion is a key signal integrity metric.
 *   S_cd12 = common-mode output at port 1 due to differential input
 *
 *   Mode conversion (dB) = 20 * log10(|S_cd12|)
 *
 * Parameters:
 *   diff_stimulus   - differential stimulus waveform [V]
 *   common_response - measured common-mode response [V]
 *   num_samples     - number of samples
 *
 * Returns: mode conversion [dB]
 */
double compute_mode_conversion(const double *diff_stimulus,
                               const double *common_response,
                               uint32_t num_samples);

/* ==========================================================================
 * L5/L6: IFFT-based Crosstalk (Frequency to Time Domain)
 * ========================================================================== */

/*
 * s4p_to_time_domain - Convert frequency-domain S-parameters to
 *   time-domain crosstalk waveforms via IFFT.
 *
 * L5 algorithm: IFFT with proper windowing and renormalization.
 *
 * Steps:
 *   1. Extract S31(f) and S41(f) from S4P sweep
 *   2. Apply window (Hann) for reduced sidelobes
 *   3. Construct complex spectrum with negative frequencies (Hermitian)
 *   4. Compute IFFT
 *   5. Normalize by frequency step and FFT length
 *
 * Parameters:
 *   s4p_array  - frequency-domain S4P data (must be linear freq spacing!)
 *   n_freqs    - number of frequency points
 *   tdr_config - TDR configuration for time axis
 *   result     - output: time-domain crosstalk
 *
 * Returns: 0 on success
 */
int s4p_to_time_domain(const s4p_matrix_t *s4p_array,
                       uint32_t n_freqs,
                       const tdr_config_t *tdr_config,
                       tdr_crosstalk_t *result);

/*
 * simple_fft - Compute radix-2 FFT in-place (Cooley-Tukey algorithm).
 *
 * L5 algorithm: Essential for time-frequency conversion.
 * O(N log N) complexity.
 *
 * Parameters:
 *   data        - complex data array (input/output)
 *   n           - FFT length (must be power of 2)
 *   inverse     - 0 = forward FFT, 1 = inverse FFT
 */
void simple_fft(double complex *data, int n, int inverse);

/*
 * apply_hann_window - Apply Hann (Hanning) window to data array.
 *
 *   w[n] = 0.5 * (1 - cos(2*pi*n / (N-1)))
 */
void apply_hann_window(double *data, int n);

/* ==========================================================================
 * L2: Propagation Delay Extraction
 * ========================================================================== */

/*
 * extract_propagation_delay - Extract propagation delay from TDR/TDT
 *   measurements.
 *
 * L2 concept: The time difference between incident step launch and
 * initial reflection/transmission gives the propagation delay.
 *
 * Parameters:
 *   waveform       - TDR/TDT waveform [V]
 *   num_samples    - number of samples
 *   dt             - time step [s]
 *   threshold      - voltage threshold for edge detection [V]
 *
 * Returns: propagation delay [s], or -1 if not found
 */
double extract_propagation_delay(const double *waveform,
                                 uint32_t num_samples,
                                 double dt,
                                 double threshold);

/*
 * compute_odd_even_delay_difference - From TDR crosstalk data, extract
 *   the delay difference between odd and even mode propagation.
 *
 * L2 concept: This delay difference (skew) is the root cause of FEXT
 * in microstrip lines. The wider the NEXT pulse, the larger the skew.
 *
 *   delta_t = tpd_odd - tpd_even
 *
 * From Bogatin 2010, Sec.11.14.
 */
double compute_odd_even_delay_difference(const tdr_crosstalk_t *result);

#ifdef __cplusplus
}
#endif

#endif /* TDR_ANALYSIS_H */

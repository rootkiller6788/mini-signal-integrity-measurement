/*
 * crosstalk_measure.h - NEXT/FEXT Measurement Algorithms API
 *
 * L1: NEXT/FEXT metrics, power-sum crosstalk, integrated crosstalk noise
 * L2: Time-domain vs frequency-domain measurement approaches
 * L5: Measurement algorithms (VNA-based, TDR-based, statistical)
 * L6: Canonical crosstalk measurement problems
 *
 * References:
 *   IEEE 802.3bj Annex 93A (Integrated Crosstalk Noise)
 *   Keysight App Note 5992-0684EN (VNA Crosstalk Measurements)
 *   Bogatin Ch.11 (Time-domain crosstalk measurements)
 *
 * Courses:
 *   Stanford EE359 (Wireless interconnect measurements)
 *   Michigan EECS 411 (Microwave measurements)
 *   Georgia Tech ECE 6350 (EM compatibility measurements)
 */

#ifndef CROSSTALK_MEASURE_H
#define CROSSTALK_MEASURE_H

#include "crosstalk_defs.h"
#include "coupled_tline.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1/L5: NEXT/FEXT from S-Parameters
 * ========================================================================== */

/*
 * extract_next_fext_from_s4p - Extract NEXT and FEXT values from a
 *   4-port S-parameter matrix.
 *
 * L5 algorithm: Parse S-parameter matrix to locate crosstalk terms.
 *
 *   NEXT_dB = 20 * log10(|S31|)
 *   FEXT_dB = 20 * log10(|S41|)
 *
 * For reciprocal networks, also checks:
 *   |S31 - S13| < tolerance  (reciprocity check)
 *   |S41 - S14| < tolerance
 *
 * Parameters:
 *   s4p       - 4-port S-matrix (input)
 *   point     - extracted crosstalk point (output)
 *   tolerance - reciprocity check tolerance (e.g., 1e-6)
 *
 * Returns: 0 on success, -1 if reciprocity violated
 */
int extract_next_fext_from_s4p(const s4p_matrix_t *s4p,
                               crosstalk_point_t *point,
                               double tolerance);

/*
 * compute_crosstalk_from_sweep - Given a frequency sweep of S4P data,
 *   compute the crosstalk sweep.
 *
 * L5 algorithm: Batch processing of S-parameter snap files (.s4p).
 *
 * Parameters:
 *   s4p_array - array of S4P matrices (input, n_freqs elements)
 *   n_freqs   - number of frequency points
 *   sweep     - output crosstalk sweep (caller allocates, fills sweep->points)
 *
 * Returns: 0 on success
 */
int compute_crosstalk_from_sweep(const s4p_matrix_t *s4p_array,
                                 uint32_t n_freqs,
                                 crosstalk_sweep_t *sweep);

/* ==========================================================================
 * L1/L5: Power-Sum Crosstalk (Multiple Aggressors)
 * ========================================================================== */

/*
 * compute_power_sum_next - Calculate power-sum NEXT from individual
 *   NEXT contributions.
 *
 * L1 Definition (IEEE 802.3bj Annex 93A):
 *   PSNEXT = 10 * log10( sum_i 10^(NEXT_i / 10) )
 *
 * This accounts for the incoherent addition of crosstalk from multiple
 * independent aggressors.
 *
 * Parameters:
 *   next_values_db - array of individual NEXT values [dB]
 *   n_aggressors   - number of aggressors
 *
 * Returns: PSNEXT [dB]
 */
double compute_power_sum_next(const double *next_values_db,
                              uint32_t n_aggressors);

/*
 * compute_power_sum_fext - Calculate power-sum FEXT.
 *
 *   PSFEXT = 10 * log10( sum_i 10^(FEXT_i / 10) )
 */
double compute_power_sum_fext(const double *fext_values_db,
                              uint32_t n_aggressors);

/*
 * compute_power_sum_from_scenario - Compute PSNEXT and PSFEXT for a
 *   multi-aggressor scenario.
 *
 * L6 canonical problem: Multi-aggressor crosstalk analysis.
 *
 * Uses weak-coupling approximation to estimate each aggressor's
 * NEXT/FEXT contribution, then combines via power sum.
 *
 * Parameters:
 *   scenario - multi-aggressor scenario (input/output, fills psnext/psfext)
 *   pul      - per-unit-length parameters of victim-aggressor coupling
 *   frequency_hz - frequency of interest
 *
 * Returns: 0 on success
 */
int compute_power_sum_from_scenario(multi_aggressor_scenario_t *scenario,
                                    const pul_parameters_t *pul,
                                    double frequency_hz);

/* ==========================================================================
 * L2/L5: Integrated Crosstalk Noise (ICN)
 * ========================================================================== */

/*
 * compute_icn - Compute Integrated Crosstalk Noise per IEEE 802.3bj.
 *
 * L5 algorithm: Frequency-domain integration of crosstalk power
 * weighted by receiver filter response.
 *
 *   ICN = sqrt( integral |S_crosstalk(f)|^2 * |H_rx(f)|^2 df )
 *
 * where H_rx(f) is the receiver's frequency response (typically a
 * 4th-order Bessel-Thomson filter).
 *
 * Parameters:
 *   sweep    - crosstalk frequency sweep (input)
 *   rx_bw_hz - receiver bandwidth [Hz] (e.g., 0.75 * symbol_rate)
 *   rx_order - receiver filter order (typically 4)
 *   icn      - output: integrated crosstalk noise structure
 *
 * Returns: 0 on success
 */
int compute_icn(const crosstalk_sweep_t *sweep,
                double rx_bw_hz,
                int rx_order,
                integrated_crosstalk_t *icn);

/*
 * compute_bessel_thomson_response - Compute 4th-order Bessel-Thomson
 *   lowpass filter magnitude response.
 *
 * L5 algorithm: Bessel filter design for receiver modeling.
 * The Bessel-Thomson filter has maximally flat group delay,
 * making it ideal for minimizing ISI in digital receivers.
 *
 *   |H(f)| = 105 / sqrt(105 + 105*y^2 + 45*y^4 + 10*y^6 + y^8)
 *   where y = f / f_3dB * 2.1139  (normalized to -3dB point)
 *
 * Parameters:
 *   f_hz      - frequency [Hz]
 *   f_3db_hz  - -3dB bandwidth [Hz]
 *   order     - filter order
 *
 * Returns: |H(f)| (linear, not dB)
 */
double compute_bessel_thomson_response(double f_hz,
                                       double f_3db_hz,
                                       int order);

/* ==========================================================================
 * L5: Worst-Case Crosstalk Analysis
 * ========================================================================== */

/*
 * find_worst_case_crosstalk - Scan frequency sweep to find worst-case
 *   NEXT and FEXT values.
 *
 * L5 algorithm: Peak detection in frequency domain.
 *
 * Parameters:
 *   sweep - crosstalk sweep (input)
 *   icn   - output: worst-case values populated in icn struct
 */
void find_worst_case_crosstalk(const crosstalk_sweep_t *sweep,
                               integrated_crosstalk_t *icn);

/*
 * compute_crosstalk_at_frequency - Interpolate crosstalk value at a
 *   specific frequency from a sweep. Uses linear interpolation in dB
 *   domain (log-frequency).
 *
 * L5 algorithm: Interpolation for VNA discrete frequency points.
 */
double compute_crosstalk_at_frequency(const crosstalk_sweep_t *sweep,
                                      double frequency_hz,
                                      crosstalk_direction_t direction);

/* ==========================================================================
 * L6: Crosstalk Budget Analysis
 * ========================================================================== */

/*
 * init_crosstalk_budget - Initialize a crosstalk budget for a link design.
 *
 * L6 canonical problem: Allocating crosstalk budget for a high-speed
 * serial link (e.g., PCIe, 100GBASE-KR4).
 *
 * Parameters:
 *   total_budget_db - total allowed crosstalk (e.g., -40 dB)
 *   next_fraction   - fraction of budget for NEXT (0.0-1.0)
 *   budget          - output: initialized budget structure
 */
void init_crosstalk_budget(double total_budget_db,
                           double next_fraction,
                           crosstalk_budget_t *budget);

/*
 * allocate_crosstalk - Allocate crosstalk from budget for a specific
 *   aggressor.
 *
 * Reduces remaining margin. If margin becomes negative, sets
 * budget_exceeded flag.
 *
 * Returns: 0 if within budget, -1 if budget exceeded
 */
int allocate_crosstalk(crosstalk_budget_t *budget,
                       double next_db,
                       double fext_db);

/*
 * check_crosstalk_margin - Check remaining crosstalk margins.
 *
 * Returns: 1 if margin positive, 0 if margin exhausted, -1 if exceeded
 */
int check_crosstalk_margin(const crosstalk_budget_t *budget);

/* ==========================================================================
 * L7: Protocol-Specific Crosstalk Limits
 * ========================================================================== */

/*
 * get_pcie_crosstalk_limit - Return PCIe crosstalk specification limit.
 *
 * L7 application: PCI Express crosstalk compliance.
 * PCIe 5.0 (32 GT/s): NEXT < -42 dB at Nyquist, FEXT < -45 dB
 *
 * Parameters:
 *   generation - PCIe generation (1-6)
 *   direction  - NEXT or FEXT
 *
 * Returns: crosstalk limit [dB] (more negative = stricter)
 */
double get_pcie_crosstalk_limit(int generation,
                                crosstalk_direction_t direction);

/*
 * get_ieee_8023_crosstalk_limit - Return IEEE 802.3 backplane crosstalk limit.
 *
 * L7 application: Ethernet backplane crosstalk
 * 10GBASE-KR: PSNEXT < -35 dB, PSFEXT < -30 dB
 * 100GBASE-KR4: ICN < 2.5 mVrms
 *
 * Parameters:
 *   standard  - e.g., "10GBASE-KR", "100GBASE-KR4"
 *   direction - NEXT or FEXT
 *
 * Returns: crosstalk limit [dB]
 */
double get_ieee_8023_crosstalk_limit(const char *standard,
                                     crosstalk_direction_t direction);

/* ==========================================================================
 * L1: Crosstalk Conversion Utilities
 * ========================================================================== */

/*
 * next_db_to_voltage - Convert NEXT in dB to induced voltage.
 *
 * Given aggressor amplitude V_aggressor:
 *   V_next = V_aggressor * 10^(NEXT_dB / 20)
 */
double next_db_to_voltage(double next_db, double aggressor_amplitude_v);

/*
 * fext_db_to_voltage - Convert FEXT in dB to induced voltage.
 *
 *   V_fext = V_aggressor * 10^(FEXT_dB / 20)
 */
double fext_db_to_voltage(double fext_db, double aggressor_amplitude_v);

/*
 * voltage_to_next_db - Convert induced voltage to NEXT in dB.
 *
 *   NEXT_dB = 20 * log10(V_next / V_aggressor)
 */
double voltage_to_next_db(double v_next, double v_aggressor);

/*
 * NEXT to FEXT relationship for homogeneous media:
 * In stripline (homogeneous), lossless case FEXT = 0 theoretically.
 * FEXT arises from:
 *   1. Velocity mismatch (microstrip)
 *   2. Loss imbalance
 *   3. Asymmetric coupling
 *
 *   FEXT ~ NEXT * (vp_odd - vp_even) / vp_avg  [approximate]
 */
double estimate_fext_from_next_and_velocity_mismatch(
    double next_db, double vp_ratio);

#ifdef __cplusplus
}
#endif

#endif /* CROSSTALK_MEASURE_H */

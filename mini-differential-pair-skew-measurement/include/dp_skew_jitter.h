/**
 * @file dp_skew_jitter.h
 * @brief Jitter Decomposition and Analysis for Differential Pairs
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2 Core Concepts, L4 Fundamental Laws, L5 Algorithms
 *
 * Jitter analysis for differential signaling, with emphasis on how
 * intra-pair skew contributes to deterministic jitter (DJ) and how
 * skew-induced mode conversion can be separated from other jitter sources.
 *
 * Methodology follows:
 *   - Fibre Channel MJSQ (Methodologies for Jitter and Signal Quality)
 *   - IEEE 802.3bj/bs Clause 93A ? Jitter for 100GBASE-KR4/CR4
 *   - PCI Express Base Spec Rev 5.0 ? Jitter Budget
 *
 * @references
 *   - "Jitter Analysis: The Dual-Dirac Model", Agilent Technologies, 2013
 *   - Li, "Jitter, Noise, and Signal Integrity at High-Speed", 2008
 */

#ifndef DP_SKEW_JITTER_H
#define DP_SKEW_JITTER_H

#include "dp_skew_defs.h"

/**
 * @brief Decompose total jitter (TJ) into DJ and RJ using the Dual-Dirac model.
 *
 * The Dual-Dirac model assumes DJ is bounded by two Dirac delta functions
 * separated by DJ(pk-pk) and RJ is Gaussian with standard deviation ?.
 *
 * TJ(BER) = DJ_?? + ?(BER) ? RJ_?
 *
 * where ?(BER) is the crest factor: ? = ?2 ? erfc^(-1)(2?BER)
 * e.g., for BER=1e-12, ? ? 14.069; for BER=1e-15, ? ? 15.882
 *
 * @param tj_at_ber1      TJ measured at BER1 (typically 1e-6)
 * @param tj_at_ber2      TJ measured at BER2 (typically 1e-8)
 * @param ber1            First BER reference
 * @param ber2            Second BER reference
 * @param result          Output jitter decomposition
 * @return 0 on success
 *
 * @theorem Dual-Dirac Jitter Decomposition Theorem:
 *   For a channel with deterministic jitter bounded by [-DJ/2, +DJ/2] and
 *   unbounded Gaussian random jitter N(0, ??), the total jitter at BER is:
 *   TJ(BER) = DJ + 2??(BER)??
 *   where ?(BER) = ?2 ? erfc??(2?BER)
 */
int dp_jitter_dual_dirac_decomp(double tj_at_ber1, double tj_at_ber2,
                                 double ber1, double ber2,
                                 dp_jitter_decomp_t *result);

/**
 * @brief Compute the Q-scale factor for a given BER.
 *
 * Q(BER) = ?2 ? erfc^(-1)(2?BER)
 *
 * The Q-scale linearizes the Gaussian tail for bathtub curve extrapolation.
 * On a Q-scale plot, RJ appears as a straight line with slope 1/?.
 *
 * @param ber   Bit Error Rate (e.g., 1e-12)
 * @return Q-scale factor (dimensionless)
 */
double dp_jitter_q_scale(double ber);

/**
 * @brief Extract random jitter (RJ) from bathtub curve tail.
 *
 * On the Q-scale plot, the left and right bathtub edges follow:
 * Q_left(?)  = (? - ?_L) / ?
 * Q_right(?) = (?_R - ?) / ?
 *
 * where ?_L, ?_R are the DJ boundaries, and ? is the RJ standard deviation.
 * RJ_rms = 1/slope of the Q-scale fit line.
 *
 * @param bathtub    Bathtub curve data
 * @param rj_rms_out Output RJ RMS value (ps)
 * @return 0 on success, -1 if fit fails
 */
int dp_jitter_extract_rj_from_bathtub(const dp_bathtub_curve_t *bathtub,
                                       double *rj_rms_out);

/**
 * @brief Separate periodic jitter (PJ) from total jitter using FFT.
 *
 * Performs FFT on the time-interval error (TIE) sequence to identify
 * periodic components. PJ appears as spectral peaks above the noise floor.
 *
 * TIE[n] = t_crossing[n] - n?UI  (deviation from ideal edge timing)
 *
 * @param tie_array       Time interval error array (ps)
 * @param tie_len         Length of TIE array
 * @param sample_interval_ps Time between TIE samples
 * @param result          Output decomposition (updates pj_amplitude and pj_frequency)
 * @param num_peaks       Max number of spectral peaks to identify
 * @return Number of periodic jitter components found
 */
int dp_jitter_decompose_pj(const double *tie_array, size_t tie_len,
                            double sample_interval_ps,
                            dp_jitter_decomp_t *result, int num_peaks);

/**
 * @brief Compute duty-cycle distortion (DCD) from TIE measurements.
 *
 * DCD = |mean(TIE_rising) - mean(TIE_falling)|
 *
 * DCD is caused by asymmetric rise/fall times or offset threshold.
 * In differential pairs, skew can cause DCD because the differential
 * crossing time shifts.
 *
 * @param tie_array     TIE array
 * @param tie_len       Length
 * @param edge_types    Array of edge types (1=rising, -1=falling)
 * @param dcd_out       Output DCD in ps
 * @return 0 on success
 */
int dp_jitter_measure_dcd(const double *tie_array, size_t tie_len,
                           const int *edge_types, double *dcd_out);

/**
 * @brief Estimate ISI jitter from channel step response.
 *
 * ISI jitter = variation in zero-crossing time as function of
 * preceding bit pattern. Computed by convolving the channel
 * single-bit response (SBR) with all possible data patterns of
 * specified memory depth.
 *
 * @param step_response  Channel step response waveform
 * @param step_len       Length of step response
 * @param dt_ps          Time step
 * @param bit_rate_gbps  Data rate
 * @param memory_depth   Number of preceding bits to consider
 * @param isi_out        Output ISI jitter (pk-pk, ps)
 * @return 0 on success
 */
int dp_jitter_estimate_isi(const dp_waveform_point_t *step_response,
                            size_t step_len, double dt_ps,
                            double bit_rate_gbps, int memory_depth,
                            double *isi_out);

/**
 * @brief Compute bathtub curve from eye diagram measurements.
 *
 * The bathtub curve plots BER vs sampling time offset from the eye center.
 * At each horizontal offset ?, BER(?) = N_error(?) / N_total.
 *
 * Constructs both left and right edges of the bathtub and provides
 * data for Q-scale extrapolation to low BER values.
 *
 * @param waveform     Differential waveform
 * @param bathtub      Output bathtub curve (caller must free ber_values, ui_offset_*)
 * @param num_offsets  Number of horizontal offsets to sample
 * @return 0 on success
 */
int dp_jitter_build_bathtub(const dp_differential_waveform_t *waveform,
                             dp_bathtub_curve_t *bathtub,
                             size_t num_offsets);

/**
 * @brief Extrapolate TJ at low BER using Q-scale.
 *
 * Fits straight lines to the Q-scale bathtub edges and extrapolates
 * to find TJ at target BER (e.g., 1e-12, 1e-15).
 *
 * The extrapolation uses: TJ(BER_target) = DJ + ?(BER_target) ? ?
 * where DJ and ? are obtained from Q-scale linear regression.
 *
 * @param bathtub     Bathtub curve with measurement data
 * @param target_ber  Target BER for extrapolation
 * @param tj_out      Output TJ at target BER (ps, pk-pk)
 * @return 0 on success
 */
int dp_jitter_extrapolate_tj(dp_bathtub_curve_t *bathtub, double target_ber,
                              double *tj_out);

/**
 * @brief Compute skew-induced jitter contribution.
 *
 * Intra-pair skew causes the differential signal crossing to shift
 * by approximately ?_skew/2, contributing directly to DJ.
 *
 * This function quantifies how much of the measured DJ can be
 * attributed to intra-pair skew vs other sources.
 *
 * @param skew_ps            Measured intra-pair skew
 * @param bit_rate_gbps      Data rate
 * @param rise_time_ps       Signal rise time
 * @param skew_jitter_out    Output: jitter contribution from skew (ps, pk-pk)
 * @return 0 on success
 */
int dp_jitter_skew_contribution(double skew_ps, double bit_rate_gbps,
                                 double rise_time_ps, double *skew_jitter_out);

/**
 * @brief Compute total jitter from component jitters.
 *
 * TJ(BER) = DJ_pk-pk + ?(BER) ? RJ_rms
 *
 * Combines the deterministic jitter components (DJ = DCD + ISI + PJ + BUJ)
 * and random jitter to compute total jitter at specified BER.
 *
 * @param dj     Deterministic jitter decomposition
 * @param result Jitter result (updated with TJ, uses target_ber from result)
 * @return 0 on success
 */
int dp_jitter_compute_tj(const dp_jitter_decomp_t *dj,
                          dp_jitter_decomp_t *result);

#endif /* DP_SKEW_JITTER_H */

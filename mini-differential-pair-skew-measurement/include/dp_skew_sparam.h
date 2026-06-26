/**
 * @file dp_skew_sparam.h
 * @brief Mixed-Mode S-Parameter Analysis for Differential Pair Skew
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2 Core Concepts, L3 Mathematical Structures, L5 Algorithms
 *
 * Provides the transformation, analysis, and skew extraction from
 * mixed-mode S-parameters. The core transformation from standard 4-port
 * S-parameters to mixed-mode (SDD, SCC, SCD, SDC) is based on:
 *
 *   Bockelman & Eisenstadt, "Combined Differential and Common-Mode
 *   Scattering Parameters: Theory and Simulation", IEEE T-MTT, 1995.
 *
 * Skew manifests in the frequency domain as a linear phase difference
 * between the P and N paths: phase(SDD21) includes a term -???_skew.
 * Group delay difference directly gives the intra-pair skew.
 */

#ifndef DP_SKEW_SPARAM_H
#define DP_SKEW_SPARAM_H

#include "dp_skew_defs.h"

/**
 * @brief Convert standard 4-port S-parameters to mixed-mode S-parameters.
 *
 * Transforms single-ended S-parameters S[4][4] to mixed-mode using:
 *   S_mm = M ? S_std ? M^(-1)
 * where M is the mixed-mode transformation matrix:
 *   M = 1/?2 ? [[1, -1, 0, 0], [0, 0, 1, -1], [1, 1, 0, 0], [0, 0, 1, 1]]
 *
 * Result gives SDD (diff?diff), SDC (diff?common), SCD (common?diff), SCC (common?common).
 *
 * @param se_sparam   4x4 complex single-ended S-parameters (row-major, 16 complex values)
 * @param mm_sparam   Output 4x4 mixed-mode S-parameters (row-major, 16 complex values)
 *
 * @complexity O(64) complex multiplications (constant time)
 */
void dp_sparam_se_to_mixed_mode(const double complex se_sparam[16],
                                 double complex mm_sparam[16]);

/**
 * @brief Compute differential-to-common mode conversion (SCD21).
 *
 * SCD21 magnitude represents the amount of differential signal energy
 * converted to common mode, which is a key metric for skew-induced
 * mode conversion. Higher |SCD21| indicates more skew.
 *
 * SCD21(dB) = 20?log10(|SCD21|)
 *
 * @param mm_sparam   Mixed-mode S-parameter matrix (16 complex values)
 * @param freq_ghz    Frequency of this data point
 * @return SCD21 magnitude in dB
 */
double dp_sparam_scd21_db(const double complex mm_sparam[16], double freq_ghz);

/**
 * @brief Extract intra-pair skew from SDD21 phase response.
 *
 * The phase of SDD21 is: ?(f) = ?_0 - 2??f?(?_avg + ?_skew/2)
 * where ?_avg is average delay and ?_skew is the intra-pair skew.
 * Skew appears as a phase deviation from linear phase.
 *
 * Uses linear regression on the unwrapped phase to estimate group delay,
 * then analyzes residual phase to extract skew component.
 *
 * @param sparam      S-parameter matrix with frequency sweep
 * @param result      Output skew result
 * @return 0 on success, -1 if insufficient data
 */
int dp_sparam_extract_skew_from_phase(const dp_sparam_matrix_t *sparam,
                                       dp_skew_result_t *result);

/**
 * @brief Compute group delay from SDD21 phase.
 *
 * ?_g(f) = -1/(2?) ? d?/df
 *
 * Uses central difference on unwrapped phase for group delay estimation.
 * For a differential pair, group delay difference between P and N
 * legs indicates intra-pair skew.
 *
 * @param sparam      S-parameter matrix
 * @param group_delay Output group delay array (ps), caller-allocated size num_freq_points
 * @return 0 on success
 */
int dp_sparam_group_delay(const dp_sparam_matrix_t *sparam,
                           double *group_delay);

/**
 * @brief Compute differential insertion loss (SDD21).
 *
 * Converts the complex SDD21 to magnitude in dB:
 * IL(f) = -20?log10(|SDD21(f)|)
 *
 * This is a key compliance parameter for high-speed differential links.
 *
 * @param sparam     S-parameter matrix
 * @param il_db      Output insertion loss array in dB (caller-allocated)
 * @return 0 on success
 */
int dp_sparam_insertion_loss(const dp_sparam_matrix_t *sparam, double *il_db);

/**
 * @brief Compute differential return loss (SDD11).
 *
 * RL(f) = -20?log10(|SDD11(f)|)
 *
 * Return loss measures how much signal energy is reflected back at the
 * differential port. Impedance discontinuities (including those from
 * serpentine delay matching) worsen return loss.
 *
 * @param sparam     S-parameter matrix
 * @param rl_db      Output return loss array in dB (caller-allocated)
 * @return 0 on success
 */
int dp_sparam_return_loss(const dp_sparam_matrix_t *sparam, double *rl_db);

/**
 * @brief Apply frequency-domain window to S-parameters.
 *
 * Windows the S-parameter data to reduce Gibbs ringing before IFFT
 * for time-domain transformation. Supports Hann, Hamming, Blackman,
 * Kaiser, Gaussian, and Chebyshev windows.
 *
 * Window function w(n) is applied: S_windowed[n] = S[n] ? w(n)
 *
 * @param sparam     S-parameter matrix (modified in-place)
 * @param window_type Window function to apply
 * @param param      Optional parameter (Kaiser ?, Gaussian ?, Chebyshev sidelobe dB)
 * @return 0 on success
 */
int dp_sparam_apply_window(dp_sparam_matrix_t *sparam,
                            dp_window_type_t window_type, double param);

/**
 * @brief Convert frequency-domain S-parameters to time-domain impulse response.
 *
 * Uses inverse fast Fourier transform (IFFT) with Hermitian symmetry
 * enforcement to convert complex frequency-domain S-parameters to
 * real-valued time-domain impulse response. Padding and windowing
 * control the time resolution and ringing.
 *
 * @param sparam        Input S-parameter matrix
 * @param td_response   Output time-domain response array (caller-allocated)
 * @param td_len        Desired time-domain length (should be power of 2)
 * @param dt_ps         Output time resolution in ps
 * @return 0 on success
 */
int dp_sparam_to_timedomain(const dp_sparam_matrix_t *sparam,
                             double *td_response, size_t td_len,
                             double *dt_ps);

/**
 * @brief Estimate intra-pair skew from mode conversion peak.
 *
 * In a differential pair with skew, mode conversion (SCD21) shows a
 * characteristic response. The frequency of the first null in SCD21
 * relates to the skew: f_null = 1/(2??_skew).
 *
 * This provides an alternative skew measurement method that does not
 * require precise phase information.
 *
 * @param sparam     S-parameter matrix
 * @param result     Output skew result
 * @return 0 if null was found and skew estimated, -1 otherwise
 */
int dp_sparam_skew_from_mode_conversion(const dp_sparam_matrix_t *sparam,
                                         dp_skew_result_t *result);

/**
 * @brief De-embed fixture/cable delay from S-parameter measurements.
 *
 * Removes the phase shift caused by measurement cables and fixtures:
 * S_deembedded(f) = S_measured(f) ? exp(j?2??f??_fixture)
 *
 * This is critical for accurate skew measurement since cable delay
 * on P and N legs may differ, introducing artificial skew.
 *
 * @param sparam        S-parameter matrix (modified in-place)
 * @param fixture_delay_ps Total fixture delay to remove
 * @return 0 on success
 */
int dp_sparam_deembed_fixture(dp_sparam_matrix_t *sparam,
                               double fixture_delay_ps);

/**
 * @brief Compute differential characteristic impedance from S-parameters.
 *
 * Uses the S-parameter reflection coefficient to extract Z_diff:
 * Z_diff = Z_0 ? (1 + SDD11) / (1 - SDD11)
 *
 * Evaluated at low frequency where the impedance is most accurate.
 *
 * @param sparam     S-parameter matrix
 * @param z_diff_out Output differential impedance
 * @return 0 on success
 */
int dp_sparam_extract_z_diff(const dp_sparam_matrix_t *sparam,
                              double *z_diff_out);

#endif /* DP_SKEW_SPARAM_H */

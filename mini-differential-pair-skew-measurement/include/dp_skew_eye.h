/**
 * @file dp_skew_eye.h
 * @brief Eye Diagram Generation and Analysis under Differential Skew
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2 Core Concepts, L5 Algorithms, L6 Canonical Problems
 *
 * Eye diagram analysis for differential pairs with skew. Constructs eye
 * diagrams from either time-domain waveforms or statistical convolution
 * of channel impulse response with data patterns. Quantifies eye closure
 * due to intra-pair skew and inter-symbol interference.
 *
 * @references
 *   - "Understanding Eye Diagram Measurement", Keysight Technologies, 2019
 *   - Derickson & Muller, "Digital Communications Test and Measurement", 2008
 *   - PCI Express Base Specification, Rev 5.0 ? Eye Diagram Compliance
 */

#ifndef DP_SKEW_EYE_H
#define DP_SKEW_EYE_H

#include "dp_skew_defs.h"

/**
 * @brief Generate a PRBS (Pseudo-Random Bit Sequence) pattern.
 *
 * Implements PRBS-7 (x^7+x^6+1), PRBS-9 (x^9+x^5+1), PRBS-11, PRBS-15,
 * PRBS-23, and PRBS-31 using linear feedback shift register (LFSR).
 *
 * These are standard test patterns for eye diagram measurement per
 * ITU-T O.150 and IEEE 802.3.
 *
 * @param pattern   Output bit array (0 or 1), caller-allocated
 * @param length    Desired pattern length
 * @param prbs_order PRBS order: 7, 9, 11, 15, 23, or 31
 * @return Number of bits generated, 0 if invalid order
 */
size_t dp_eye_generate_prbs(int *pattern, size_t length, int prbs_order);

/**
 * @brief Generate differential NRZ waveform from bit pattern with skew.
 *
 * Creates P and N leg waveforms with specified rise/fall time, amplitude,
 * and an intentional intra-pair timing skew between P and N transitions.
 *
 * Uses error-function transition model for finite rise time:
 * V(t) = V_amp ? 0.5 ? (1 + erf((t - t_edge) / (??2)))
 *
 * The skew parameter delays the N-leg relative to the P-leg.
 *
 * @param waveform      Output differential waveform (allocated by caller)
 * @param pattern       Bit sequence (0/1)
 * @param pattern_len   Number of bits
 * @param bit_rate_gbps Data rate in Gbps
 * @param amplitude_v   Differential voltage swing (Vpp)
 * @param rise_time_ps  Rise time (10%-90%) in ps
 * @param skew_ps       Intra-pair timing skew (ps), positive = N delayed
 * @param samples_per_ui Number of time samples per unit interval
 * @return 0 on success, -1 on allocation error
 */
int dp_eye_generate_skewed_waveform(dp_differential_waveform_t *waveform,
                                     const int *pattern, size_t pattern_len,
                                     double bit_rate_gbps, double amplitude_v,
                                     double rise_time_ps, double skew_ps,
                                     int samples_per_ui);

/**
 * @brief Construct eye diagram from differential waveform.
 *
 * Overlays all unit intervals of the differential signal to construct
 * the eye diagram. Computes eye height, eye width, rise/fall time,
 * jitter at crossing, and mask violation count.
 *
 * Eye height = min(V_top) - max(V_bottom) at center of eye
 * Eye width = time between left and right crossing points
 *
 * @param waveform   Differential waveform (with skew applied)
 * @param eye        Output eye diagram parameters (pre-configured mask)
 * @return 0 on success
 *
 * @complexity O(N_pts + N_UI?log N_UI) where N_pts = total samples, N_UI = number of UIs
 */
int dp_eye_construct(const dp_differential_waveform_t *waveform,
                      dp_eye_diagram_t *eye);

/**
 * @brief Compute eye mask compliance.
 *
 * Checks if any waveform sample falls within the defined eye mask region.
 * The mask is typically a diamond or hexagon defined by the relevant
 * standard (PCIe, USB, HDMI, etc.).
 *
 * Uses line-segment intersection test to check if each waveform segment
 * crosses the mask boundary.
 *
 * @param waveform   Differential waveform
 * @param eye        Eye diagram with mask definition (updated with hit count)
 * @return Number of mask violations (0 = clean eye, no violations)
 */
int dp_eye_check_mask(const dp_differential_waveform_t *waveform,
                       dp_eye_diagram_t *eye);

/**
 * @brief Analyze eye height degradation as function of skew.
 *
 * Sweeps the intra-pair skew parameter and measures eye height
 * at each skew value to characterize eye sensitivity to skew.
 *
 * Key insight: Eye height degradation is approximately:
 * ?H ? (skew_ps / UI_ps) ? V_amplitude for small skew values.
 *
 * @param bit_rate_gbps Data rate
 * @param amplitude_v   Voltage swing
 * @param rise_time_ps  Rise time
 * @param skew_start_ps Start skew value
 * @param skew_stop_ps  End skew value
 * @param skew_step_ps  Skew step size
 * @param prbs_order    PRBS pattern order
 * @param heights       Output eye height array (caller-allocated, n_steps entries)
 * @return Number of skew steps evaluated, -1 on error
 */
int dp_eye_skew_sensitivity(double bit_rate_gbps, double amplitude_v,
                             double rise_time_ps, double skew_start_ps,
                             double skew_stop_ps, double skew_step_ps,
                             int prbs_order, double *heights);

/**
 * @brief Compute differential eye from single-ended P and N measurements.
 *
 * When using a 2-channel oscilloscope, the P and N signals are captured
 * separately. This function computes the differential signal
 * V_diff(t) = V_P(t) - V_N(t) and constructs the eye.
 *
 * Accounts for the fact that measurement scope channels may have
 * their own skew (channel-to-channel skew).
 *
 * @param se_waveform_p Single-ended P waveform
 * @param se_waveform_n Single-ended N waveform
 * @param num_pts      Number of points per waveform
 * @param scope_skew_ps Scope channel-to-channel skew calibration
 * @param eye          Output eye diagram
 * @return 0 on success
 */
int dp_eye_from_single_ended(const dp_waveform_point_t *se_waveform_p,
                              const dp_waveform_point_t *se_waveform_n,
                              size_t num_pts, double scope_skew_ps,
                              dp_eye_diagram_t *eye);

/**
 * @brief Estimate the maximum tolerable skew for a given eye height budget.
 *
 * Given a minimum acceptable eye height (e.g., from BER requirements),
 * estimates the maximum intra-pair skew that can be tolerated.
 *
 * Uses the linear degradation model with correction for nonlinear
 * effects at large skew.
 *
 * @param bit_rate_gbps      Data rate
 * @param amplitude_v        Nominal amplitude
 * @param rise_time_ps       Rise time
 * @param min_eye_height_v   Minimum acceptable eye height
 * @param max_skew_ps_out    Output: maximum tolerable skew
 * @return 0 on success
 */
int dp_eye_max_tolerable_skew(double bit_rate_gbps, double amplitude_v,
                               double rise_time_ps, double min_eye_height_v,
                               double *max_skew_ps_out);

/**
 * @brief Construct statistical eye diagram from S-parameters.
 *
 * Uses statistical convolution of the channel single-bit response (SBR)
 * with the data pattern probability distribution to generate the eye
 * without time-domain simulation.
 *
 * Based on: Casper, Schutt-Aine, "Statistical Analysis of High-Speed
 * Interconnects", DesignCon 2009.
 *
 * @param sparam       Channel S-parameters
 * @param bit_rate_gbps Data rate
 * @param amplitude_v  Voltage swing
 * @param eye          Output eye diagram (statistical)
 * @return 0 on success
 */
int dp_eye_statistical_from_sparam(const dp_sparam_matrix_t *sparam,
                                    double bit_rate_gbps, double amplitude_v,
                                    dp_eye_diagram_t *eye);

/**
 * @brief Compute the unit interval (UI) in picoseconds.
 *
 * UI_ps = 1000 / bit_rate_gbps  (for NRZ)
 * UI_ps = 2000 / bit_rate_gbps  (for PAM4, symbol interval)
 *
 * @param bit_rate_gbps Data rate
 * @param encoding      Encoding type
 * @return Unit interval in picoseconds
 */
double dp_eye_unit_interval_ps(double bit_rate_gbps, dp_encoding_t encoding);

/**
 * @brief Measure rise/fall time from waveform edge.
 *
 * Implements the standard rise-time measurement between specified
 * percentage thresholds. Linear interpolation between samples gives
 * sub-sample accuracy.
 *
 * @param waveform    Waveform array
 * @param num_pts     Number of points
 * @param start_idx   Start search index
 * @param direction   1 for rising, -1 for falling
 * @param convention  Percentage convention (10-90, 20-80, 30-70)
 * @param amplitude   Full amplitude for threshold computation
 * @param baseline    Baseline voltage
 * @return Rise or fall time in ps, -1 if edge not found
 */
double dp_eye_measure_rise_time(const dp_waveform_point_t *waveform,
                                 size_t num_pts, size_t start_idx,
                                 int direction, dp_rise_convention_t convention,
                                 double amplitude, double baseline);

#endif /* DP_SKEW_EYE_H */

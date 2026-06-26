/**
 * @file dp_skew_tdr.h
 * @brief Time-Domain Reflectometry (TDR) Based Skew Measurement API
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2 Core Concepts, L5 Algorithms/Methods
 *
 * TDR-based skew measurement sends a fast-rise-time step into a differential
 * pair and analyzes the reflected waveforms to determine timing differences
 * between the P and N legs.
 *
 * Key concept: The time difference between impedance discontinuity reflections
 * on the P and N traces directly yields intra-pair skew. For inter-pair skew,
 * the time difference between reflections at corresponding features on
 * different pairs is measured.
 *
 * @references
 *   - "TDR Impedance Measurements: A Foundation for Signal Integrity", Tektronix, 2008
 *   - Dascher, "Measuring Skew in Differential Pairs Using TDR", Agilent AN 1380-3
 *   - Paul, "Introduction to EMC", Ch.8 ? Transmission Lines, 2006
 */

#ifndef DP_SKEW_TDR_H
#define DP_SKEW_TDR_H

#include "dp_skew_defs.h"

/* ---------------------------------------------------------------------------
 * L5 ? TDR Waveform Generation and Simulation
 * --------------------------------------------------------------------------- */

/**
 * @brief Generate a synthetic TDR step waveform with finite rise time.
 *
 * Convolution of an ideal step with a Gaussian impulse response models the
 * bandwidth-limited TDR step: V(t) = V_amp * 0.5 * (1 + erf((t - t0) / (??2)))
 * where ? = t_rise / (?(2?) * 0.8), mapping 10%-90% rise time.
 *
 * @param waveform  Output waveform array (caller-allocated)
 * @param num_pts   Number of time points
 * @param t_start_ps Start time in ps
 * @param t_step_ps Time step in ps
 * @param amplitude Amplitude in volts
 * @param rise_time_ps 10%-90% rise time in ps
 * @param trigger_delay_ps Delay before step transition
 * @return Number of points generated, 0 on error
 */
size_t dp_tdr_generate_step(dp_waveform_point_t *waveform, size_t num_pts,
                             double t_start_ps, double t_step_ps,
                             double amplitude, double rise_time_ps,
                             double trigger_delay_ps);

/**
 * @brief Simulate differential TDR response for a uniform transmission line.
 *
 * Uses lattice diagram (bounce diagram) method to compute the TDR waveform
 * reflected from a transmission line with given characteristic impedance and
 * propagation delay. Computes reflection coefficient: ? = (Z_L - Z_0)/(Z_L + Z_0)
 *
 * @param tdr_step      Incident TDR step waveform
 * @param tdr_len       Length of incident waveform
 * @param z0            Characteristic impedance (?)
 * @param z_load        Load impedance (?)
 * @param delay_ps      One-way propagation delay (ps)
 * @param attenuation   Attenuation factor per trip (0-1, 1=lossless)
 * @param reflected     Output reflected waveform (caller-allocated)
 * @param max_reflections Maximum number of reflections to compute
 * @return Number of valid points in reflected waveform
 */
size_t dp_tdr_simulate_reflection(const dp_waveform_point_t *tdr_step,
                                   size_t tdr_len, double z0, double z_load,
                                   double delay_ps, double attenuation,
                                   dp_waveform_point_t *reflected,
                                   int max_reflections);

/**
 * @brief Measure intra-pair skew from differential TDR waveforms.
 *
 * Aligns the P and N TDR reflections at a specified impedance feature
 * (usually the first major discontinuity, e.g., connector or open end)
 * and computes the time difference.
 *
 * Uses cross-correlation for coarse alignment followed by least-squares
 * interpolation near the reflection edge for sub-sample accuracy.
 *
 * @param waveform_p   TDR waveform from P leg
 * @param waveform_n   TDR waveform from N leg
 * @param num_pts      Number of points in each waveform
 * @param threshold_v  Voltage threshold for edge detection
 * @param edge_polarity 1=rising edge, -1=falling edge
 * @param result       Output skew measurement result
 * @return 0 on success, -1 if edge not found
 *
 * @complexity O(N log N) from cross-correlation FFT
 */
int dp_tdr_measure_intra_pair_skew(const dp_waveform_point_t *waveform_p,
                                    const dp_waveform_point_t *waveform_n,
                                    size_t num_pts, double threshold_v,
                                    int edge_polarity,
                                    dp_skew_result_t *result);

/**
 * @brief Measure inter-pair skew between two differential pairs using TDR.
 *
 * Compares the first reflection feature timing between pair A and pair B.
 * Handles mode conversion by analyzing common-mode reflections.
 *
 * @param pair_a_p    Pair A, P leg TDR waveform
 * @param pair_a_n    Pair A, N leg TDR waveform
 * @param pair_b_p    Pair B, P leg TDR waveform
 * @param pair_b_n    Pair B, N leg TDR waveform
 * @param num_pts     Number of points per waveform
 * @param result      Output skew result
 * @return 0 on success, -1 on error
 */
int dp_tdr_measure_inter_pair_skew(const dp_waveform_point_t *pair_a_p,
                                    const dp_waveform_point_t *pair_a_n,
                                    const dp_waveform_point_t *pair_b_p,
                                    const dp_waveform_point_t *pair_b_n,
                                    size_t num_pts,
                                    dp_skew_result_t *result);

/**
 * @brief Extract impedance profile from TDR waveform.
 *
 * Converts the reflection coefficient ?(t) to impedance Z(t) using:
 * Z(t) = Z_0 * (1 + ?(t)) / (1 - ?(t))
 *
 * This is the fundamental TDR impedance equation ? the basis for
 * locating impedance discontinuities along a differential pair.
 *
 * @param incident     Incident step waveform
 * @param reflected    Reflected waveform
 * @param num_pts      Number of points
 * @param z0           Reference impedance
 * @param impedance    Output impedance profile array (caller-allocated)
 * @param distance     Output physical distance array (mm) (caller-allocated)
 * @param velocity_factor Propagation velocity factor
 * @return 0 on success
 */
int dp_tdr_extract_impedance_profile(const dp_waveform_point_t *incident,
                                      const dp_waveform_point_t *reflected,
                                      size_t num_pts, double z0,
                                      double *impedance, double *distance,
                                      double velocity_factor);

/**
 * @brief Compute the equivalent length mismatch from measured skew.
 *
 * Converts timing skew back to physical length difference:
 * ?L = skew_ps * c * velocity_factor / 1000 (in mm)
 *
 * For FR-4 microstrip, 1 ps ? 0.141 mm. This guides PCB re-layout.
 *
 * @param skew_ps           Measured skew in ps
 * @param velocity_factor   Propagation velocity factor
 * @return Equivalent length mismatch in mm (positive = N longer than P)
 */
double dp_tdr_skew_to_length_mismatch(double skew_ps, double velocity_factor);

/**
 * @brief Compute the delay skew caused by dielectric constant variation.
 *
 * For a trace of length L, a change ??r in relative permittivity
 * changes the propagation delay by:
 * ?t = L * (?(?r + ??r) - ??r) / c
 *
 * @param length_mm        Trace length in mm
 * @param er_nominal       Nominal relative permittivity
 * @param er_variation     Permittivity variation (??r)
 * @return Delay change in ps
 */
double dp_tdr_dielectric_skew(double length_mm, double er_nominal,
                               double er_variation);

/**
 * @brief Characterize the TDR instrument response for deconvolution.
 *
 * Measures the TDR step response parameters (rise time, overshoot,
 * settling time) by analyzing the step waveform itself. These parameters
 * are used to de-embed the instrument from the DUT measurements.
 *
 * @param step_waveform   Measured TDR step (open-port reflection)
 * @param num_pts         Number of points
 * @param rise_time_out   Measured rise time (ps)
 * @param overshoot_pct   Measured overshoot (%)
 * @param settling_pct    Settling to within pct of final value
 * @param settling_time   Time to settle (ps)
 * @return 0 on success
 */
int dp_tdr_characterize_instrument(const dp_waveform_point_t *step_waveform,
                                    size_t num_pts, double *rise_time_out,
                                    double *overshoot_pct,
                                    double settling_pct,
                                    double *settling_time);

/**
 * @brief Detect and locate impedance discontinuities in a TDR profile.
 *
 * Uses first and second derivative thresholding to find impedance
 * change locations. Classifies each as capacitive (negative ?),
 * inductive (positive ?), or resistive transition.
 *
 * @param impedance    Impedance profile array
 * @param distance     Physical distance array (mm)
 * @param num_pts      Number of points
 * @param threshold_ohm_thresholds?  Minimum impedance change to flag (?)
 * @param discontinuity_distances   Output array of discontinuity positions (mm)
 * @param discontinuity_types       Output array of types (0=cap, 1=ind, 2=res)
 * @param max_disc                  Maximum number of discontinuities to find
 * @return Number of discontinuities found
 */
int dp_tdr_find_discontinuities(const double *impedance, const double *distance,
                                 size_t num_pts, double threshold_ohm,
                                 double *discontinuity_distances,
                                 int *discontinuity_types, int max_disc);

#endif /* DP_SKEW_TDR_H */

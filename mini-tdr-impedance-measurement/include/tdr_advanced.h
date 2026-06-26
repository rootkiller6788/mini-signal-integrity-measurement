/**
 * @file    tdr_advanced.h
 * @brief   Advanced TDR techniques: S-parameter conversion, gating,
 *          eye diagram estimation, impedance matching, and statistical analysis.
 *
 * Knowledge Coverage:
 *   L5 - Algorithms: FFT-based S↔TDR conversion, time gating
 *   L6 - Canonical Problems: impedance matching network design
 *   L7 - Applications: production impedance testing, statistical pass/fail
 *   L8 - Advanced Topics: Monte Carlo tolerance analysis, multi-port,
 *        adaptive windowing, Bayesian discontinuity detection
 *
 * Reference:
 *   - IEEE 370-2020, "Standard for Electrical Characterization of
 *     Printed Circuit Board and Related Interconnects at Frequencies
 *     up to 50 GHz"
 *   - Marks, R.B., "A Multiline Method of Network Analyzer Calibration",
 *     IEEE MTT, vol. 39, 1991.
 *   - Dunsmore, J.P., "Handbook of Microwave Component Measurements",
 *     2nd Ed., Wiley 2020.
 */

#ifndef TDR_ADVANCED_H
#define TDR_ADVANCED_H

#include "tdr_core.h"
#include "tdr_impedance_profile.h"

/* Window types for time-domain gating */
#define TDR_WINDOW_RECTANGULAR  0
#define TDR_WINDOW_HANNING      1
#define TDR_WINDOW_HAMMING      2
#define TDR_WINDOW_BLACKMAN     3
#define TDR_WINDOW_KAISER       4
#define TDR_WINDOW_GAUSSIAN     5
#define TDR_WINDOW_NUTTALL      6

/* Gating modes */
#define TDR_GATE_BANDPASS       0
#define TDR_GATE_NOTCH          1

/* Impedance matching network topologies */
#define TDR_MATCH_SERIES_R      0
#define TDR_MATCH_SHUNT_R       1
#define TDR_MATCH_L_SECTION     2
#define TDR_MATCH_PI_SECTION    3
#define TDR_MATCH_T_SECTION     4
#define TDR_MATCH_STUB_SINGLE   5
#define TDR_MATCH_STUB_DOUBLE   6
#define TDR_MATCH_QUARTER_WAVE  7
#define TDR_MATCH_TAPERED       8

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L5: S-parameter ↔ TDR conversion (IEEE 370)
 * ================================================================ */

/**
 * @brief Convert frequency-domain S11 data to time-domain TDR step response.
 *
 * Uses Inverse Fast Fourier Transform (IFFT) with proper windowing
 * and DC extrapolation. This is the standard method for converting
 * VNA measurements to pseudo-TDR for impedance profiling.
 *
 * The step response s(t) is computed as:
 *   s(t) = IFFT{ S11(f) × W(f) × (j2πf)⁻¹ }
 * where W(f) is an optional window function and the term (j2πf)⁻¹
 * accounts for the integration from impulse to step response.
 *
 * @param s_params     S-parameter data block (frequency domain).
 * @param tdr_result   Output: time-domain TDR result (must be pre-allocated).
 * @param window_type  Window type for sidelobe suppression.
 * @param window_param Window parameter (e.g., Kaiser beta).
 * @return             Number of time-domain points, or -1 on error.
 *
 * Complexity: O(N log N).  Reference: IEEE 370-2020 §5.2.
 */
int tdr_s_to_tdr(const TDR_SParams *s_params,
                  TDR_Result *tdr_result,
                  int window_type,
                  double window_param);

/**
 * @brief Convert time-domain TDR response to frequency-domain S11.
 *
 * Uses FFT to transform the time-domain step response into
 * the frequency domain and extracts S11(f).
 *
 * S11(f) = j2πf × FFT{ s(t) − 1 }
 *
 * @param tdr_result  Time-domain TDR result.
 * @param s_params    Output: S-parameter data structure (pre-allocated
 *                    with freq_hz array).
 * @return            Number of valid frequency points, or -1 on error.
 *
 * Complexity: O(N log N).  Reference: IEEE 370-2020 §5.3.
 */
int tdr_tdr_to_s(const TDR_Result *tdr_result,
                  TDR_SParams *s_params);

/**
 * @brief Allocate S-parameter data with linear frequency sweep.
 *
 * @param s_params       Pointer to TDR_SParams to allocate.
 * @param num_points     Number of frequency points.
 * @param f_start_hz     Start frequency (Hz).
 * @param f_stop_hz      Stop frequency (Hz).
 * @param ref_z0         Reference impedance (Ohms).
 * @return               Non-zero on success, 0 on failure.
 */
int tdr_sparams_alloc(TDR_SParams *s_params, size_t num_points,
                       double f_start_hz, double f_stop_hz,
                       double ref_z0);

/**
 * @brief Free S-parameter data.
 * @param s_params  Pointer to TDR_SParams.
 */
void tdr_sparams_free(TDR_SParams *s_params);

/* ================================================================
 * L5: Time-domain gating
 * ================================================================ */

/**
 * @brief Apply time-domain gating to isolate a section of a TDR profile.
 *
 * Time-domain gating mathematically removes reflections from outside
 * a specified distance window. This is useful for:
 *   - Removing connector reflections at the beginning of a trace
 *   - Isolating a specific section (e.g., a via or BGA breakout)
 *   - Removing the open-circuit reflection at the end of a line
 *
 * Implemented as:
 *   Z_gated(d) = Z(d) × w(d)
 * where w(d) is a window function centered at gate_center with
 * width gate_width, and zero outside.
 *
 * @param result          TDR_Result (modified in place).
 * @param gate_center_mm  Center of the gate window (mm from ref plane).
 * @param gate_width_mm   Width of the gate window (mm).
 * @param gate_mode       TDR_GATE_BANDPASS or TDR_GATE_NOTCH.
 * @param window_type     Window function for smooth cutoff.
 * @return                0 on success, -1 on error.
 *
 * Complexity: O(N).  Reference: Dunsmore §8.4.
 */
int tdr_time_gating(TDR_Result *result,
                     double gate_center_mm,
                     double gate_width_mm,
                     int gate_mode,
                     int window_type);

/**
 * @brief Compute window function values for N points.
 *
 * @param window_values  Output: window coefficients [0, N).
 * @param n              Number of points.
 * @param window_type    Window type.
 * @param param          Optional parameter (e.g., Kaiser beta).
 *
 * Complexity: O(N).
 */
void tdr_compute_window(double *window_values, size_t n,
                         int window_type, double param);

/* ================================================================
 * L6: Impedance matching network design from TDR data
 * ================================================================ */

/**
 * @brief Design a simple series/shunt impedance matching component.
 *
 * Given the measured impedance at a specific distance point,
 * computes the value of a series resistor or shunt resistor
 * needed to match Z_measured to Z_target.
 *
 * For series matching at the source:
 *   R_series = Z_target − Z_measured_source
 *
 * For shunt matching:
 *   R_shunt = (Z_measured × Z_target) / (Z_measured − Z_target)
 *
 * @param z_measured     Measured impedance at the mismatch point (Ohms).
 * @param z_target       Target impedance (Ohms).
 * @param topology       Matching topology (TDR_MATCH_SERIES_R, TDR_MATCH_SHUNT_R).
 * @param r_match        Output: matching component value (Ohms).
 * @return               0 on success, -1 if matching is impossible.
 *
 * Complexity: O(1).
 */
int tdr_design_impedance_match(double z_measured, double z_target,
                                int topology, double *r_match);

/**
 * @brief Design an L-section impedance matching network.
 *
 * An L-network uses one series and one shunt reactive component
 * to match two real impedances. Two configurations:
 *   - Z_load > Z_source: shunt C (or L) at load, series L (or C)
 *   - Z_load < Z_source: series L (or C), shunt C (or L) at load
 *
 * @param z_source      Source impedance (Ohms).
 * @param z_load        Load impedance (Ohms).
 * @param freq_hz       Operating frequency (Hz).
 * @param l_value_nh    Output: inductor value (nH).
 * @param c_value_pf    Output: capacitor value (pF).
 * @param is_lowpass    Non-zero for low-pass L-network, 0 for high-pass.
 * @return              0 on success, -1 if matching not feasible.
 *
 * Complexity: O(1).  Reference: Pozar §5.2.
 */
int tdr_design_l_network(double z_source, double z_load,
                          double freq_hz,
                          double *l_value_nh, double *c_value_pf,
                          int is_lowpass);

/**
 * @brief Design a single-stub impedance matching network.
 *
 * Uses a shunt or series stub (open or short) at distance d from
 * the load to cancel the reactive component and match impedance.
 *
 * @param z_load           Load impedance (Ohms).
 * @param z0               Characteristic impedance (Ohms).
 * @param freq_hz          Operating frequency (Hz).
 * @param velocity_factor  Velocity factor of stub medium.
 * @param stub_distance_mm Output: distance from load to stub (mm).
 * @param stub_length_mm   Output: stub length (mm).
 * @param is_open_stub     Non-zero for open stub, 0 for shorted stub.
 * @param is_shunt_stub    Non-zero for shunt stub, 0 for series stub.
 * @return                 0 on success, -1 on error.
 *
 * Complexity: O(1).  Reference: Pozar §5.3.
 */
int tdr_design_stub_match(double z_load, double z0, double freq_hz,
                           double velocity_factor,
                           double *stub_distance_mm,
                           double *stub_length_mm,
                           int is_open_stub, int is_shunt_stub);

/**
 * @brief Design a quarter-wave transformer.
 *
 * The quarter-wave transformer matches two real impedances using
 * a λ/4 length of transmission line with characteristic impedance:
 *   Z_quarter = √(Z_source × Z_load)
 *
 * @param z_source        Source impedance (Ohms).
 * @param z_load          Load impedance (Ohms).
 * @param freq_hz         Operating frequency (Hz).
 * @param velocity_factor Velocity factor of transformer medium.
 * @param z_quarter       Output: required Z0 of transformer (Ohms).
 * @param length_mm       Output: λ/4 length (mm).
 * @return                0 on success, -1 if impedances not real.
 *
 * Complexity: O(1).  Reference: Pozar §5.5.
 */
int tdr_design_quarter_wave(double z_source, double z_load,
                             double freq_hz, double velocity_factor,
                             double *z_quarter, double *length_mm);

/* ================================================================
 * L6: Eye diagram estimation from TDR
 * ================================================================ */

/**
 * @brief Estimate eye diagram opening from impedance profile.
 *
 * The impedance profile reveals reflections that degrade eye opening.
 * Given a data rate and an impedance profile, estimates the worst-case
 * eye height and eye width due to impedance discontinuities alone.
 *
 * Uses the peak distortion analysis method (superposition of all
 * reflected pulses):
 *   Eye_closure = Σ |Γ_i| × V_swing
 *
 * @param result         TDR_Result with impedance profile.
 * @param data_rate_gbps Data rate in Gbps.
 * @param v_swing        Voltage swing (V).
 * @param rise_time_ps   Rise time (ps).
 * @param eye_height     Output: estimated eye height (V).
 * @param eye_width_ps   Output: estimated eye width (ps).
 * @return               0 on success.
 *
 * Complexity: O(N).  Reference: Bogatin §12.8.
 */
int tdr_eye_diagram_estimate(const TDR_Result *result,
                              double data_rate_gbps,
                              double v_swing,
                              double rise_time_ps,
                              double *eye_height,
                              double *eye_width_ps);

/**
 * @brief Compute Intersymbol Interference (ISI) from impedance profile.
 *
 * ISI is the voltage margin consumed by reflections arriving within
 * the bit period. Computed as:
 *   ISI(V) = Σ |Γ_i| × V_swing × e^{−t_i / τ}
 * where t_i is the round-trip time to the i-th discontinuity and
 * τ is the RC time constant of the channel.
 *
 * @param result       TDR_Result.
 * @param data_rate_gbps Data rate.
 * @param v_swing      Voltage swing.
 * @param isi_v        Output: ISI in volts.
 * @param isi_percent  Output: ISI as percentage of swing.
 * @return             0 on success.
 *
 * Complexity: O(N).  Reference: Johnson & Graham, §3.5.
 */
int tdr_isi_from_profile(const TDR_Result *result,
                          double data_rate_gbps,
                          double v_swing,
                          double *isi_v,
                          double *isi_percent);

/* ================================================================
 * L7: Production test — statistical impedance analysis
 * ================================================================ */

/**
 * @brief Compute Cp/Cpk process capability indices for impedance.
 *
 * For production impedance testing, Cp and Cpk measure how well
 * the impedance distribution fits within tolerance limits.
 *
 *   Cp = (USL − LSL) / (6 × σ)
 *   Cpk = min( (USL − μ) / (3σ), (μ − LSL) / (3σ) )
 *
 * where USL/LSL are upper/lower spec limits, μ is mean, σ is stddev.
 *
 * @param z_values           Array of measured impedance values.
 * @param num_values          Number of measurements.
 * @param lower_spec_limit    Lower specification limit (Ohms).
 * @param upper_spec_limit    Upper specification limit (Ohms).
 * @param cp                  Output: Cp (process capability).
 * @param cpk                 Output: Cpk (centered capability).
 * @return                    0 on success.
 *
 * Complexity: O(N).  Reference: ISO 22514-4, IPC-9151D.
 */
int tdr_process_capability(const double *z_values,
                            size_t num_values,
                            double lower_spec_limit,
                            double upper_spec_limit,
                            double *cp, double *cpk);

/**
 * @brief Production pass/fail impedance test with statistical sampling.
 *
 * Tests N TDR impedance profiles against specification limits and
 * produces a pass/fail verdict using statistical confidence.
 *
 * Uses Student's t-distribution for small sample sizes to compute
 * confidence interval of the mean impedance.
 *
 * @param profiles       Array of TDR_Result pointers (multiple samples).
 * @param num_profiles   Number of profiles in the sample.
 * @param z_nominal      Nominal impedance (Ohms).
 * @param tolerance_pct  Tolerance (%).
 * @param confidence     Confidence level (0.90 for 90%, 0.95 for 95%).
 * @param pass_count     Output: number of passing profiles.
 * @param fail_count     Output: number of failing profiles.
 * @return               0 if lot passes, 1 if lot fails.
 *
 * Complexity: O(N × P) where P = profiles.
 * Reference: IPC-9151D "Process Capability, Quality, and Relative
 *            Reliability (PCQR²) Benchmark Test Standard".
 */
int tdr_production_test(TDR_Result **profiles, size_t num_profiles,
                         double z_nominal, double tolerance_pct,
                         double confidence,
                         size_t *pass_count, size_t *fail_count);

/* ================================================================
 * L8: Advanced Topics — Monte Carlo, Bayesian inference
 * ================================================================ */

/**
 * @brief Monte Carlo tolerance analysis of impedance profile.
 *
 * Randomly varies manufacturing parameters (trace width, substrate
 * height, εr) according to their statistical distributions, computes
 * the resulting impedance profile for each trial, and accumulates
 * statistics for the distribution of impedance at each distance.
 *
 * @param geometry        Nominal geometry.
 * @param width_tol_mm    ±3σ tolerance for trace width (mm).
 * @param height_tol_mm   ±3σ tolerance for dielectric height (mm).
 * @param epsr_tol        ±3σ tolerance for εr.
 * @param num_trials      Number of Monte Carlo iterations.
 * @param z_mean          Output: mean impedance at each distance point.
 * @param z_stddev        Output: stddev at each distance point.
 * @param num_points      Number of distance points (input & output).
 * @return                Number of trials actually run, or -1 on error.
 *
 * Complexity: O(T × N) for T trials.  Reference: IPC-9151D.
 */
int tdr_monte_carlo_impedance(const TDR_Geometry *geometry,
                               double width_tol_mm,
                               double height_tol_mm,
                               double epsr_tol,
                               int num_trials,
                               double *z_mean,
                               double *z_stddev,
                               size_t num_points);

/**
 * @brief Bayesian discontinuity detection.
 *
 * Uses a Bayesian changepoint detection model to identify impedance
 * discontinuities with probability estimates, offering better
 * detection in noisy profiles than simple threshold methods.
 *
 * The model: the impedance profile is piecewise constant with
 * Gaussian noise. A changepoint at position i has prior probability
 * p (geometric prior). The posterior probability of a changepoint
 * at each location is computed via forward-backward recursion.
 *
 * @param profile                   Impedance array.
 * @param num_points                 Number of points.
 * @param noise_stddev               Measurement noise stddev (Ohms).
 * @param prior_change_prob          Prior probability of change per point.
 * @param posterior_probs            Output: posterior change probability.
 * @param max_probs                  Size of posterior_probs array.
 * @return                           Number of probable changepoints, or -1.
 *
 * Complexity: O(N).  Reference: Barry & Hartigan, "A Bayesian
 *            Analysis for Change Point Problems", JASA 1993.
 *            (Adapted for 1D impedance profiles.)
 */
int tdr_bayesian_discontinuities(const double *profile,
                                   size_t num_points,
                                   double noise_stddev,
                                   double prior_change_prob,
                                   double *posterior_probs,
                                   size_t max_probs);

/**
 * @brief Adaptive impedance window optimization.
 *
 * For production testing, automatically determines the optimal
 * distance window for impedance measurement based on where the
 * impedance is most stable (minimizes variance within window).
 *
 * @param result          TDR_Result with profile.
 * @param window_width_mm Desired window width (mm).
 * @param best_start_mm   Output: optimal window start (mm).
 * @param window_z_mean   Output: mean Z in optimal window.
 * @param window_z_stddev Output: stddev in optimal window.
 * @return                0 on success.
 *
 * Complexity: O(N).  Reference: IPC-TM-650 §2.5.5.7.
 */
int tdr_adaptive_window(const TDR_Result *result,
                         double window_width_mm,
                         double *best_start_mm,
                         double *window_z_mean,
                         double *window_z_stddev);

/* ================================================================
 * L8: Multi-port TDR (Advanced)
 * ================================================================ */

/**
 * @brief Compute crosstalk-based TDR for adjacent lines.
 *
 * When a step is injected on an aggressor line, the induced
 * crosstalk on a victim line can be analyzed to determine
 * coupling along the length. This provides a "crosstalk TDR"
 * profile that highlights coupling hot-spots.
 *
 * @param aggressor_waveform  TDR waveform on aggressor line.
 * @param victim_waveform     Induced waveform on victim line.
 * @param xtalk_profile       Output: coupling vs distance.
 * @param num_points          Number of sample points.
 * @return                    0 on success.
 *
 * Complexity: O(N).
 */
int tdr_crosstalk_profile(const double *aggressor_waveform,
                           const double *victim_waveform,
                           double *xtalk_profile,
                           size_t num_points);

/**
 * @brief Compute impedance matrix for multi-conductor transmission line.
 *
 * From a set of TDR measurements (step on line i, measure on line j
 * for all i,j), computes the impedance matrix [Z] of the coupled
 * transmission line system.
 *
 * @param waveforms       num_lines × num_lines matrix of TDR waveforms
 *                        [i][j] = waveform on line j when line i is driven.
 * @param num_lines       Number of coupled lines.
 * @param num_points      Samples per waveform.
 * @param z_matrix        Output: impedance matrix Z[i][j] at each distance.
 * @return                0 on success.
 *
 * Complexity: O(L² × N).  Reference: Paul, "Analysis of Multiconductor
 *            Transmission Lines", 2nd Ed., Wiley 2008, Chapter 4.
 */
int tdr_multiconductor_impedance(const double **waveforms,
                                   int num_lines,
                                   size_t num_points,
                                   double **z_matrix);

#ifdef __cplusplus
}
#endif

#endif /* TDR_ADVANCED_H */

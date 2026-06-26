/**
 * @file    tdr_impedance_profile.h
 * @brief   TDR impedance profile extraction and analysis.
 *
 * Converts raw TDR voltage waveforms into impedance-vs-distance profiles.
 * Implements layer-peeling, multiple-reflection handling, and
 * discontinuity detection algorithms.
 *
 * Knowledge Coverage:
 *   L5 - Algorithms: Layer peeling, impedance profile extraction
 *   L6 - Canonical Problems: PCB trace impedance, cable fault location
 *
 * Reference:
 *   - "TDR Impedance Measurements: A Foundation for Signal Integrity",
 *     Tektronix Application Note, 2008.
 *   - Strickland, J., "Time Domain Reflectometry Measurements",
 *     Tektronix Measurement Concepts Series, 1970.
 */

#ifndef TDR_IMPEDANCE_PROFILE_H
#define TDR_IMPEDANCE_PROFILE_H

#include "tdr_core.h"

/* Profile extraction method codes */
#define TDR_PROFILE_METHOD_DIRECT     0
#define TDR_PROFILE_METHOD_PEELING    1
#define TDR_PROFILE_METHOD_ITERATIVE  2

/* Smoothing filter types */
#define TDR_SMOOTH_NONE         0
#define TDR_SMOOTH_GAUSSIAN     1
#define TDR_SMOOTH_MEDIAN       2
#define TDR_SMOOTH_SAVITZKY     3

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L5: Impedance profile extraction algorithms
 * ================================================================ */

/**
 * @brief Extract impedance profile from a raw TDR voltage waveform.
 *
 * Given the measured voltage at each time point V(t), the step amplitude
 * V_0, and the reference impedance Z_0, computes:
 *   Γ(t) = V(t) / V_0 − 1
 *   Z(t) = Z_0 × (1 + Γ(t)) / (1 − Γ(t))
 *   d(t) = (vf × c × t) / 2
 *
 * This method assumes negligible multiple reflections (single-reflection
 * approximation, valid when discontinuities are small).
 *
 * @param result          Pre-allocated TDR_Result (samples filled by caller).
 * @param voltage_waveform Array of measured voltages, length = result->num_samples.
 * @return                Number of valid profile points, or -1 on error.
 *
 * Complexity: O(N).  Reference: Tektronix App Note 55W-14601-2.
 */
int tdr_profile_direct_method(TDR_Result *result,
                               const double *voltage_waveform);

/**
 * @brief Extract impedance profile using the layer-peeling algorithm.
 *
 * For cascaded discontinuities where the single-reflection approximation
 * breaks down. The peeling algorithm recursively computes reflection
 * coefficients at each interface, "peeling off" the effect of earlier
 * discontinuities to reveal later ones.
 *
 * Formula (L5 — Peeling Algorithm):
 *   For interface i:
 *     Γ_i = (V_reflected_i − Σ_{j<i} T_{j,i} × Γ_j) / T_{i,i}
 *   where T_{j,i} accounts for transmission through interfaces 0..i-1.
 *
 * @param result            Pre-allocated TDR_Result.
 * @param voltage_waveform   Measured voltage array.
 * @param z_segments        Array of impedance values for each segment.
 * @param num_segments      Number of segments in the model.
 * @return                  Number of valid profile points, or -1 on error.
 *
 * Complexity: O(N × M) where N = samples, M = segments.
 * Reference: Feit & Fleck, "Light Propagation in Graded-Index Optical
 *            Fibers", Applied Optics 17(24), 1978 (optical TDR analogy).
 */
int tdr_profile_peeling_method(TDR_Result *result,
                                const double *voltage_waveform,
                                const double *z_segments,
                                size_t num_segments);

/**
 * @brief Extract impedance profile using iterative deconvolution.
 *
 * Iteratively deconvolves the system response from the measurement
 * to remove multiple reflection artifacts. Uses the Van Cittert
 * iteration:
 *   Z^{(k+1)}(t) = Z^{(k)}(t) + α × (V_measured(t) − F{Z^{(k)}(t)})
 *
 * where F{} is the forward model (computes expected V from known Z).
 *
 * @param result            Pre-allocated TDR_Result.
 * @param voltage_waveform  Measured voltage array.
 * @param max_iterations    Maximum iterations (typical: 20–100).
 * @param convergence_tol   Convergence tolerance (e.g., 1e-6).
 * @return                  Number of iterations performed, or -1 on error.
 *
 * Complexity: O(K × N) where K = iterations.  Reference: IEEE 370.
 */
int tdr_profile_iterative_method(TDR_Result *result,
                                  const double *voltage_waveform,
                                  int max_iterations,
                                  double convergence_tol);

/* ================================================================
 * L5: Discontinuity detection and characterization
 * ================================================================ */

/**
 * @brief Detect impedance discontinuities in a profile.
 *
 * Scans the impedance profile Z(d) and identifies locations where
 * the impedance changes significantly. Uses first-derivative
 * thresholding after smoothing.
 *
 * For each detected discontinuity, classifies the type:
 *   - Impedance step: Z changes abruptly
 *   - Inductive: Z spikes up then down (series L, positive-going peak)
 *   - Capacitive: Z dips down then up (shunt C, negative-going dip)
 *
 * @param result         TDR_Result with computed impedance profile.
 * @param threshold_pct  Detection threshold (% of Z0, e.g., 5.0 for 5%).
 * @param min_distance   Minimum distance between discontinuities (mm).
 * @return               Number of discontinuities detected, or -1 on error.
 *
 * Complexity: O(N).  Reference: Tektronix 80E04 TDR Sampling Module Manual.
 */
int tdr_detect_discontinuities(TDR_Result *result,
                                double threshold_pct,
                                double min_distance);

/**
 * @brief Characterize the parasitic of a detected discontinuity.
 *
 * For an inductive discontinuity (series L):
 *   L ≈ Z_0 × Δt / 2 (where Δt is the pulse width of the inductive spike)
 *
 * For a capacitive discontinuity (shunt C):
 *   C ≈ Δt / (2 × Z_0)
 *
 * @param disc          Pointer to discontinuity to fill parasitic value.
 * @param samples       TDR sample array.
 * @param num_samples   Number of samples.
 * @param z0            Reference impedance (Ohms).
 *
 * Complexity: O(1).  Reference: Dascher, HP Journal, April 1996.
 */
void tdr_characterize_discontinuity(TDR_Discontinuity *disc,
                                     const TDR_Sample *samples,
                                     size_t num_samples,
                                     double z0);

/**
 * @brief Compute impulse response from TDR step response.
 *
 * The impulse response h(t) is the derivative of the step response s(t):
 *   h(t) = d/dt s(t)
 *
 * Implemented using central finite differences. The impulse response
 * is useful for frequency-domain conversion and for identifying
 * closely-spaced reflections.
 *
 * @param step_response      Input step response waveform (N samples).
 * @param impulse_response   Output impulse response (N samples).
 * @param num_samples        Number of samples.
 * @param dt_ps              Time between samples (ps).
 *
 * Complexity: O(N).
 */
void tdr_step_to_impulse(const double *step_response,
                          double *impulse_response,
                          size_t num_samples,
                          double dt_ps);

/* ================================================================
 * L5: Profile post-processing
 * ================================================================ */

/**
 * @brief Smooth an impedance profile using Gaussian kernel convolution.
 *
 * Convolves Z(d) with a Gaussian of given sigma (in samples).
 * Reduces measurement noise while preserving impedance step edges
 * better than simple moving average.
 *
 * @param profile_in   Input impedance array.
 * @param profile_out  Output smoothed impedance array.
 * @param num_points   Number of points.
 * @param sigma        Gaussian sigma in sample units (e.g., 2.0).
 *
 * Complexity: O(N × W) where W is the kernel width (6σ).
 */
void tdr_smooth_gaussian(const double *profile_in,
                          double *profile_out,
                          size_t num_points,
                          double sigma);

/**
 * @brief Smooth using median filter (robust to outliers).
 *
 * Replaces each point with the median of its neighborhood.
 * Window size = 2*radius + 1. Excellent at removing impulsive noise.
 *
 * @param profile_in   Input impedance array.
 * @param profile_out  Output array.
 * @param num_points   Number of points.
 * @param radius       Window half-width in samples.
 *
 * Complexity: O(N × W log W) with sorting for median.
 */
void tdr_smooth_median(const double *profile_in,
                        double *profile_out,
                        size_t num_points,
                        int radius);

/**
 * @brief Smooth using Savitzky-Golay filter.
 *
 * Fits a low-degree polynomial to a sliding window using least squares.
 * Preserves higher moments of the signal (peak heights, widths) better
 * than moving average.
 *
 * @param profile_in   Input array.
 * @param profile_out  Output array.
 * @param num_points   Number of points.
 * @param window       Window size (odd, e.g., 5 or 7).
 * @param poly_order   Polynomial order (e.g., 2 for quadratic).
 *
 * Complexity: O(N × W).  Reference: Savitzky & Golay, Anal. Chem. 1964.
 */
void tdr_smooth_savitzky_golay(const double *profile_in,
                                double *profile_out,
                                size_t num_points,
                                int window,
                                int poly_order);

/**
 * @brief Interpolate impedance profile to uniform distance spacing.
 *
 * TDR samples are uniformly spaced in time, but velocity factor
 * variations along the line may make distance spacing non-uniform.
 * This resamples to fixed distance intervals using linear interpolation.
 *
 * @param result            TDR_Result with computed profile.
 * @param uniform_distance  Desired uniform spacing (mm).
 * @param uniform_z         Output uniform impedance array.
 * @param max_points        Maximum output points.
 * @return                  Number of output points, or -1 on error.
 *
 * Complexity: O(N).
 */
int tdr_profile_uniform_resample(const TDR_Result *result,
                                  double uniform_distance,
                                  double *uniform_z,
                                  size_t max_points);

/**
 * @brief Compare two impedance profiles and compute per-point differences.
 *
 * Computes ΔZ(d) = Z_a(d) − Z_b(d) after resampling to common distance basis.
 * Reports RMS difference and maximum absolute difference.
 *
 * @param result_a      First profile.
 * @param result_b      Second profile.
 * @param rms_diff      Output: RMS difference (Ohms).
 * @param max_diff      Output: Maximum absolute difference (Ohms).
 * @return              Number of comparison points, or -1 on error.
 *
 * Complexity: O(N).
 */
int tdr_profile_compare(const TDR_Result *result_a,
                         const TDR_Result *result_b,
                         double *rms_diff,
                         double *max_diff);

/**
 * @brief Compute summary statistics for an impedance profile.
 *
 * Fills mean, stddev, min, max, and VSWR_max fields in the result.
 *
 * @param result  TDR_Result with computed samples.
 *
 * Complexity: O(N).
 */
void tdr_profile_statistics(TDR_Result *result);

#ifdef __cplusplus
}
#endif

#endif /* TDR_IMPEDANCE_PROFILE_H */

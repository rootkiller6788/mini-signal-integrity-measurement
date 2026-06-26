/**
 * @file dp_skew_tdr.c
 * @brief TDR-based Differential Pair Skew Measurement Implementation
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2, L5
 *
 * Implements Time-Domain Reflectometry methods for measuring intra-pair
 * and inter-pair skew in differential signaling.
 *
 * Core physical principle: TDR sends a fast voltage step into a transmission
 * line. Impedance discontinuities reflect energy back. The round-trip time
 * to a discontinuity is 2??_prop. By comparing reflection arrival times on
 * P and N legs, the intra-pair skew is directly measured.
 */

#include "dp_skew_defs.h"
#include "dp_skew_tdr.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* External functions from dp_skew_core.c */
extern double dp_erfc_approx(double x);
extern int dp_cross_correlation(const double *x, size_t nx,
                                 const double *y, size_t ny,
                                 double *corr, size_t *corr_len);
extern double dp_complex_mag(double re, double im);
extern int dp_linear_regression(const double *x, const double *y, size_t n,
                                 double *slope, double *intercept);
extern int dp_find_edge(const dp_waveform_point_t *waveform, size_t n,
                         double threshold, int polarity, double *edge_time_ps,
                         size_t *edge_index);
extern double dp_skew_to_length(double skew_ps, double velocity_factor);
extern double dp_length_to_skew(double length_mm, double velocity_factor);

/* =========================================================================
 * L5 ? Generate TDR Step Waveform
 * =========================================================================
 *
 * Models a bandwidth-limited TDR step as convolution of an ideal step
 * with a Gaussian impulse response:
 *
 * V(t) = V_amp * 0.5 * (1 + erf((t - t0) / (??2)))
 *
 * where ? maps from 10%-90% rise time: ? = t_rise / 2.563
 * (since 10%-90% of erf transition spans ~2.563?)
 */
size_t dp_tdr_generate_step(dp_waveform_point_t *waveform, size_t num_pts,
                             double t_start_ps, double t_step_ps,
                             double amplitude, double rise_time_ps,
                             double trigger_delay_ps)
{
    if (!waveform || num_pts == 0 || t_step_ps <= 0.0) return 0;

    /* Map 10%-90% rise time to Gaussian sigma:
     * erf(1.2816) = 0.8, so ? = t_rise / (2 * 1.2816) = t_rise / 2.563 */
    double sigma = rise_time_ps / 2.563;
    if (sigma < t_step_ps) sigma = t_step_ps; /* Avoid division by tiny sigma */

    for (size_t i = 0; i < num_pts; i++) {
        double t = t_start_ps + i * t_step_ps;
        waveform[i].time_ps = t;
        double arg = (t - trigger_delay_ps) / (sigma * M_SQRT2);
        waveform[i].voltage = amplitude * 0.5 * (1.0 + erf(arg));
    }

    return num_pts;
}

/* =========================================================================
 * L5 ? Simulate TDR Reflection using Lattice Diagram
 * =========================================================================
 *
 * The reflection coefficient at the load is:
 *   ? = (Z_load - Z_0) / (Z_load + Z_0)
 *
 * The reflected waveform at the source after N round trips:
 *   V_reflected(t) = ?_{n=1}^{N} ?^n ? V_incident(t - 2n??_prop) ? ?^(2n)
 *
 * where ?_prop is one-way propagation delay and ? is attenuation per trip.
 */
size_t dp_tdr_simulate_reflection(const dp_waveform_point_t *tdr_step,
                                   size_t tdr_len, double z0, double z_load,
                                   double delay_ps, double attenuation,
                                   dp_waveform_point_t *reflected,
                                   int max_reflections)
{
    if (!tdr_step || !reflected || tdr_len == 0 || max_reflections < 1)
        return 0;
    if (z0 <= 0.0 || z_load <= 0.0) return 0;

    double gamma = (z_load - z0) / (z_load + z0);

    /* Initialize output to zero */
    double dt = tdr_step[1].time_ps - tdr_step[0].time_ps;
    for (size_t i = 0; i < tdr_len; i++) {
        reflected[i].time_ps = tdr_step[i].time_ps;
        reflected[i].voltage = 0.0;
    }

    for (int n = 1; n <= max_reflections; n++) {
        double round_trip = 2.0 * n * delay_ps;
        double ampl = pow(gamma, n) * pow(attenuation, 2.0 * n);

        if (fabs(ampl) < 1e-12) break;

        size_t shift_samples = (size_t)(round_trip / dt + 0.5);
        if (shift_samples >= tdr_len) continue;

        for (size_t i = shift_samples; i < tdr_len; i++) {
            reflected[i].voltage += ampl * tdr_step[i - shift_samples].voltage;
        }
    }

    return tdr_len;
}

/* =========================================================================
 * L5 ? Measure Intra-Pair Skew from TDR Waveforms
 * =========================================================================
 *
 * Method:
 * 1. Find the first major reflection edge in each waveform (connector or open)
 * 2. Compute the time difference between P and N reflection arrival
 * 3. Use linear interpolation around the edge for sub-sample precision
 *
 * Confidence interval assumes Gaussian measurement noise:
 *   CI_95 = 1.96 ? ? / ?N
 */
int dp_tdr_measure_intra_pair_skew(const dp_waveform_point_t *waveform_p,
                                    const dp_waveform_point_t *waveform_n,
                                    size_t num_pts, double threshold_v,
                                    int edge_polarity,
                                    dp_skew_result_t *result)
{
    if (!waveform_p || !waveform_n || num_pts < 4 || !result) return -1;

    double t_p, t_n;
    size_t idx_p, idx_n;

    if (dp_find_edge(waveform_p, num_pts, threshold_v, edge_polarity,
                      &t_p, &idx_p) < 0) return -1;
    if (dp_find_edge(waveform_n, num_pts, threshold_v, edge_polarity,
                      &t_n, &idx_n) < 0) return -1;

    double skew = t_p - t_n; /* positive = P arrives later than N */

    result->skew_ps = skew;
    result->skew_type = DP_SKEW_INTRA_PAIR;
    result->measurement_method = "TDR edge alignment";

    /* Standard FR-4 velocity for length conversion */
    result->velocity_factor = DP_VEL_FR4;
    result->skew_delay_mm = dp_skew_to_length(fabs(skew), DP_VEL_FR4);

    /* Unit interval for a typical high-speed link (10 Gbps reference) */
    double ui_ps = 1000.0 / 10.0;
    result->skew_percent_ui = (fabs(skew) / ui_ps) * 100.0;

    /* Confidence interval estimation using local SNR around the edge */
    double local_noise_rms = 0.0;
    size_t window = 5;
    if (idx_p > window && idx_p + window < num_pts) {
        /* Estimate noise from pre-edge baseline */
        double mean = 0.0;
        for (size_t i = idx_p - window; i < idx_p; i++)
            mean += waveform_p[i].voltage;
        mean /= window;
        for (size_t i = idx_p - window; i < idx_p; i++) {
            double diff = waveform_p[i].voltage - mean;
            local_noise_rms += diff * diff;
        }
        local_noise_rms = sqrt(local_noise_rms / window);
    }

    double dt = waveform_p[1].time_ps - waveform_p[0].time_ps;
    double slew_rate = (waveform_p[idx_p].voltage - waveform_p[idx_p - 1].voltage) / dt;
    if (fabs(slew_rate) > 1e-30) {
        result->confidence_95pct = 1.96 * local_noise_rms / fabs(slew_rate);
    } else {
        result->confidence_95pct = dt;
    }

    result->measurement_count = 1;

    return 0;
}

/* =========================================================================
 * L5 ? Measure Inter-Pair Skew using TDR
 * =========================================================================
 *
 * First constructs differential signals for each pair:
 * V_diff_A(t) = V_PA(t) - V_NA(t)
 * V_diff_B(t) = V_PB(t) - V_NB(t)
 *
 * Then finds the first reflection edge in each differential waveform
 * and computes the time difference. This represents the lane-to-lane
 * or pair-to-pair skew critical for multi-lane buses.
 */
int dp_tdr_measure_inter_pair_skew(const dp_waveform_point_t *pair_a_p,
                                    const dp_waveform_point_t *pair_a_n,
                                    const dp_waveform_point_t *pair_b_p,
                                    const dp_waveform_point_t *pair_b_n,
                                    size_t num_pts,
                                    dp_skew_result_t *result)
{
    if (!pair_a_p || !pair_a_n || !pair_b_p || !pair_b_n || num_pts < 2 || !result)
        return -1;

    /* Construct differential waveforms */
    dp_waveform_point_t *diff_a = (dp_waveform_point_t *)
        malloc(num_pts * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *diff_b = (dp_waveform_point_t *)
        malloc(num_pts * sizeof(dp_waveform_point_t));
    if (!diff_a || !diff_b) {
        free(diff_a); free(diff_b);
        return -1;
    }

    for (size_t i = 0; i < num_pts; i++) {
        diff_a[i].time_ps = pair_a_p[i].time_ps;
        diff_a[i].voltage = pair_a_p[i].voltage - pair_a_n[i].voltage;
        diff_b[i].time_ps = pair_b_p[i].time_ps;
        diff_b[i].voltage = pair_b_p[i].voltage - pair_b_n[i].voltage;
    }

    /* Find maximum absolute voltage to set threshold */
    double max_v = 0.0;
    for (size_t i = 0; i < num_pts; i++) {
        if (fabs(diff_a[i].voltage) > max_v) max_v = fabs(diff_a[i].voltage);
        if (fabs(diff_b[i].voltage) > max_v) max_v = fabs(diff_b[i].voltage);
    }
    if (max_v < 1e-9) { free(diff_a); free(diff_b); return -1; }

    double threshold = max_v * 0.5;

    double t_a, t_b;
    size_t idx_a, idx_b;
    int ret = 0;

    if (dp_find_edge(diff_a, num_pts, threshold, 1, &t_a, &idx_a) < 0) ret = -1;
    if (dp_find_edge(diff_b, num_pts, threshold, 1, &t_b, &idx_b) < 0) ret = -1;

    if (ret == 0) {
        result->skew_ps = t_a - t_b;
        result->skew_type = DP_SKEW_INTER_PAIR;
        result->measurement_method = "TDR differential inter-pair";
        result->velocity_factor = DP_VEL_FR4;
        result->skew_delay_mm = dp_skew_to_length(fabs(result->skew_ps), DP_VEL_FR4);
        double ui_ps = 1000.0 / 10.0;
        result->skew_percent_ui = (fabs(result->skew_ps) / ui_ps) * 100.0;
        double dt = diff_a[1].time_ps - diff_a[0].time_ps;
        result->confidence_95pct = dt;
        result->measurement_count = 1;
    }

    free(diff_a);
    free(diff_b);
    return ret;
}

/* =========================================================================
 * L5 ? Extract Impedance Profile from TDR Waveform
 * =========================================================================
 *
 * The TDR measures the reflection coefficient ?(t) = V_reflected(t) / V_incident(t).
 * The impedance as a function of distance is:
 *
 *   Z(d) = Z_0 * (1 + ?(t)) / (1 - ?(t))
 *
 * where distance d = (c ? vf ? t) / 2 (round-trip conversion, divided by 2).
 *
 * For differential TDR:
 *   Z_diff(d) = 2 * Z_0 * (1 + ?_odd(t)) / (1 - ?_odd(t))
 *
 * where ?_odd is the odd-mode (differential) reflection coefficient.
 */
int dp_tdr_extract_impedance_profile(const dp_waveform_point_t *incident,
                                      const dp_waveform_point_t *reflected,
                                      size_t num_pts, double z0,
                                      double *impedance, double *distance,
                                      double velocity_factor)
{
    if (!incident || !reflected || num_pts < 2 || !impedance || !distance)
        return -1;
    if (z0 <= 0.0 || velocity_factor <= 0.0) return -1;

    for (size_t i = 0; i < num_pts; i++) {
        double inc_v = incident[i].voltage;
        double ref_v = reflected[i].voltage;

        /* Avoid division by zero for reflection coefficient */
        if (fabs(inc_v) < 1e-12) {
            impedance[i] = z0;
            distance[i] = 0.0;
            continue;
        }

        double rho = ref_v / inc_v;

        /* Clamp rho to physically meaningful range (-0.999 to 0.999) */
        if (rho > 0.999) rho = 0.999;
        if (rho < -0.999) rho = -0.999;

        /* Z = Z_0 * (1 + ?) / (1 - ?) */
        impedance[i] = z0 * (1.0 + rho) / (1.0 - rho);

        /* Distance from TDR time: d = v ? t / 2 (round trip) */
        double t_ps = reflected[i].time_ps;
        distance[i] = t_ps * 1e-12 * DP_C_LIGHT * velocity_factor / 2.0 * 1e3;
    }

    return 0;
}

/* =========================================================================
 * L5 ? Convert Skew to Length Mismatch
 * =========================================================================
 *
 * ?L = skew_ps * c * velocity_factor * 1e-12 * 1e3  (in mm)
 *
 * Example: 1 ps skew on FR-4 ? 1 * 3e8 * 0.47 * 1e-12 * 1e3 ? 0.141 mm
 * This means every 1 ps of skew corresponds to ~0.14 mm of length mismatch.
 */
double dp_tdr_skew_to_length_mismatch(double skew_ps, double velocity_factor)
{
    return dp_skew_to_length(skew_ps, velocity_factor);
}

/* =========================================================================
 * L5 ? Dielectric Skew Computation
 * =========================================================================
 *
 * When ?r varies between P and N traces (e.g., due to glass weave effect),
 * the propagation delay difference is:
 *
 *   ?t = L/c * (?(?r + ??r) - ??r)
 *
 * For small variations: ?t ? L/(2c??r) ? ??r
 *
 * This is the "fiber-weave effect" critical in high-speed PCB design
 * where the glass cloth pattern creates local ?r variations.
 */
double dp_tdr_dielectric_skew(double length_mm, double er_nominal,
                               double er_variation)
{
    if (length_mm <= 0.0 || er_nominal <= 1.0) return 0.0;

    double t1 = length_mm * 1e-3 * sqrt(er_nominal) / DP_C_LIGHT * 1e12;
    double t2 = length_mm * 1e-3 * sqrt(er_nominal + er_variation) / DP_C_LIGHT * 1e12;

    return t2 - t1;
}

/* =========================================================================
 * L5 ? Characterize TDR Instrument Response
 * =========================================================================
 *
 * From an ideal short/open TDR waveform, measures:
 * - Rise time (10%-90%)
 * - Overshoot percentage
 * - Settling time to within specified percentage of final value
 *
 * These characterize the TDR bandwidth and can be used for
 * deconvolution to remove instrument effects from DUT measurements.
 */
int dp_tdr_characterize_instrument(const dp_waveform_point_t *step_waveform,
                                    size_t num_pts, double *rise_time_out,
                                    double *overshoot_pct,
                                    double settling_pct,
                                    double *settling_time)
{
    if (!step_waveform || num_pts < 10 || !rise_time_out
        || !overshoot_pct || !settling_time) return -1;

    /* Find steady-state value (average of last 10% of waveform) */
    size_t avg_start = num_pts - num_pts / 10;
    if (avg_start < num_pts / 2) avg_start = num_pts / 2;
    double steady_state = 0.0;
    for (size_t i = avg_start; i < num_pts; i++)
        steady_state += step_waveform[i].voltage;
    steady_state /= (num_pts - avg_start);

    if (fabs(steady_state) < 1e-12) return -1;

    /* 10%-90% rise time */
    double v10 = 0.10 * steady_state;
    double v90 = 0.90 * steady_state;
    double t10 = 0.0, t90 = 0.0;
    int found10 = 0, found90 = 0;

    for (size_t i = 1; i < num_pts; i++) {
        if (!found10 && step_waveform[i - 1].voltage < v10
            && step_waveform[i].voltage >= v10) {
            double frac = (v10 - step_waveform[i - 1].voltage)
                        / (step_waveform[i].voltage - step_waveform[i - 1].voltage);
            t10 = step_waveform[i - 1].time_ps
                + frac * (step_waveform[i].time_ps - step_waveform[i - 1].time_ps);
            found10 = 1;
        }
        if (!found90 && step_waveform[i - 1].voltage < v90
            && step_waveform[i].voltage >= v90) {
            double frac = (v90 - step_waveform[i - 1].voltage)
                        / (step_waveform[i].voltage - step_waveform[i - 1].voltage);
            t90 = step_waveform[i - 1].time_ps
                + frac * (step_waveform[i].time_ps - step_waveform[i - 1].time_ps);
            found90 = 1;
        }
        if (found10 && found90) break;
    }

    *rise_time_out = found10 && found90 ? (t90 - t10) : -1.0;

    /* Overshoot: find maximum value after first crossing of steady_state */
    double max_v = steady_state;
    int crossing_found = 0;
    for (size_t i = 0; i < num_pts; i++) {
        if (!crossing_found && step_waveform[i].voltage >= steady_state)
            crossing_found = 1;
        if (crossing_found && step_waveform[i].voltage > max_v)
            max_v = step_waveform[i].voltage;
    }

    *overshoot_pct = (max_v - steady_state) / steady_state * 100.0;

    /* Settling time: find when waveform stays within settling_pct of final value */
    double settle_band = settling_pct / 100.0 * fabs(steady_state);
    int settled = 0;
    for (size_t i = num_pts - 1; i > 0; i--) {
        if (fabs(step_waveform[i].voltage - steady_state) > settle_band) {
            settled = 1;
            /* Find the last time it ENTERS the band */
            for (size_t j = i + 1; j < num_pts; j++) {
                if (fabs(step_waveform[j].voltage - steady_state) <= settle_band) {
                    *settling_time = step_waveform[j].time_ps;
                    return 0;
                }
            }
            break;
        }
    }
    if (!settled) *settling_time = step_waveform[0].time_ps;

    return 0;
}

/* =========================================================================
 * L5 ? Find Impedance Discontinuities
 * =========================================================================
 *
 * Scans the impedance profile for discontinuities using derivative
 * thresholding. Classifies each by the sign and magnitude of the
 * impedance change:
 * - Capacitive: negative-going impedance dip (Z drops, then recovers)
 * - Inductive: positive-going impedance spike (Z rises, then recovers)
 * - Resistive: monotonic change to a new impedance level
 */
int dp_tdr_find_discontinuities(const double *impedance, const double *distance,
                                 size_t num_pts, double threshold_ohm,
                                 double *discontinuity_distances,
                                 int *discontinuity_types, int max_disc)
{
    if (!impedance || !distance || num_pts < 3
        || !discontinuity_distances || !discontinuity_types || max_disc < 1)
        return 0;

    int count = 0;

    for (size_t i = 2; i < num_pts - 2 && count < max_disc; i++) {
        double d1 = impedance[i] - impedance[i - 1];
        double d2 = impedance[i + 1] - impedance[i];

        /* Detect sign change in first derivative (peak or valley) */
        if (d1 * d2 < 0.0 && fabs(d1) > threshold_ohm / 2.0) {
            double delta_z = impedance[i] - impedance[i - 2];
            discontinuity_distances[count] = distance[i];

            if (delta_z < -threshold_ohm) {
                discontinuity_types[count] = 0; /* Capacitive (impedance dip) */
            } else if (delta_z > threshold_ohm) {
                discontinuity_types[count] = 1; /* Inductive (impedance spike) */
            } else {
                discontinuity_types[count] = 2; /* Resistive transition */
            }
            count++;
            i += 3; /* Skip ahead to avoid multiple detections of same feature */
        }
    }

    return count;
}

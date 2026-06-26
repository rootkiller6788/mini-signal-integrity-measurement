/**
 * @file dp_skew_eye.c
 * @brief Eye Diagram Construction and Analysis Implementation
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2, L5, L6
 *
 * Implements eye diagram generation for differential signaling with
 * intra-pair skew. Supports both time-domain waveform overlay and
 * statistical methods from S-parameters.
 *
 * The eye diagram is the fundamental signal integrity visualization:
 * it overlays all unit intervals of a digital signal to show the
 * combined effects of jitter, noise, ISI, and skew on signal quality.
 */

#include "dp_skew_defs.h"
#include "dp_skew_eye.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* External functions */
extern double dp_erfc_approx(double x);
extern double dp_unit_interval_ps(double bit_rate_gbps, dp_encoding_t encoding);
extern int dp_find_edge(const dp_waveform_point_t *waveform, size_t n,
                         double threshold, int polarity, double *edge_time_ps,
                         size_t *edge_index);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L5 ? PRBS Pattern Generator using LFSR
 * =========================================================================
 *
 * Implements standard PRBS patterns via Linear Feedback Shift Register.
 *
 * PRBS-7:  x^7 + x^6 + 1          (taps: 7,6)
 * PRBS-9:  x^9 + x^5 + 1          (taps: 9,5)
 * PRBS-11: x^11 + x^9 + 1         (taps: 11,9)
 * PRBS-15: x^15 + x^14 + 1        (taps: 15,14)
 * PRBS-23: x^23 + x^18 + 1        (taps: 23,18)
 * PRBS-31: x^31 + x^28 + 1        (taps: 31,28)
 *
 * @theorem A PRBS-N LFSR generates a maximal-length sequence of 2^N - 1 bits
 *   when the feedback polynomial is primitive over GF(2).
 */
size_t dp_eye_generate_prbs(int *pattern, size_t length, int prbs_order)
{
    if (!pattern || length == 0) return 0;

    int tap1, tap2;
    unsigned int lfsr;

    switch (prbs_order) {
    case 7:  tap1 = 7; tap2 = 6;  lfsr = 0x7F; break;
    case 9:  tap1 = 9; tap2 = 5;  lfsr = 0x1FF; break;
    case 11: tap1 = 11; tap2 = 9; lfsr = 0x7FF; break;
    case 15: tap1 = 15; tap2 = 14; lfsr = 0x7FFF; break;
    case 23: tap1 = 23; tap2 = 18; lfsr = 0x7FFFFF; break;
    case 31: tap1 = 31; tap2 = 28; lfsr = 0x7FFFFFFF; break;
    default: return 0;
    }

    unsigned int mask = (1u << prbs_order) - 1;

    for (size_t i = 0; i < length; i++) {
        /* Output MSB as bit */
        pattern[i] = (lfsr >> (prbs_order - 1)) & 1;

        /* Compute feedback: XOR of tap bits */
        unsigned int bit = ((lfsr >> (prbs_order - tap1)) & 1)
                         ^ ((lfsr >> (prbs_order - tap2)) & 1);

        lfsr = ((lfsr << 1) | bit) & mask;
    }

    return length;
}

/* =========================================================================
 * L6 ? Generate Differential NRZ Waveform with Skew
 * =========================================================================
 *
 * Creates P and N leg waveforms for a given bit pattern with specified
 * intra-pair skew. Uses error-function edge model:
 *
 * V_P(t) = ?_k bit[k] ? V_amp ? 0.5 ? (1 + erf((t - k?UI) / (??2)))
 * V_N(t) = ?_k bit[k] ? V_amp ? 0.5 ? (1 + erf((t - k?UI + ?_skew) / (??2)))
 *
 * For differential: V_diff(t) = V_P(t) - V_N(t)
 *
 * The N-leg is delayed by ?_skew relative to P-leg (positive skew).
 */
int dp_eye_generate_skewed_waveform(dp_differential_waveform_t *waveform,
                                     const int *pattern, size_t pattern_len,
                                     double bit_rate_gbps, double amplitude_v,
                                     double rise_time_ps, double skew_ps,
                                     int samples_per_ui)
{
    if (!waveform || !pattern || pattern_len == 0 || bit_rate_gbps <= 0.0
        || samples_per_ui < 2) return -1;

    double ui_ps = dp_unit_interval_ps(bit_rate_gbps, DP_ENC_NRZ);
    double dt = ui_ps / samples_per_ui;
    double total_time = pattern_len * ui_ps;
    size_t num_pts = (size_t)(total_time / dt) + 1;

    waveform->signal_p = (dp_waveform_point_t *)
        malloc(num_pts * sizeof(dp_waveform_point_t));
    waveform->signal_n = (dp_waveform_point_t *)
        malloc(num_pts * sizeof(dp_waveform_point_t));
    if (!waveform->signal_p || !waveform->signal_n) {
        free(waveform->signal_p);
        free(waveform->signal_n);
        waveform->signal_p = NULL;
        waveform->signal_n = NULL;
        return -1;
    }

    waveform->num_points = num_pts;
    waveform->sample_interval_ps = dt;
    waveform->t_start_ps = 0.0;
    waveform->t_stop_ps = total_time;
    waveform->bit_rate_gbps = bit_rate_gbps;
    waveform->encoding = DP_ENC_NRZ;

    /* Map rise time to Gaussian sigma */
    double sigma = rise_time_ps / 2.563;
    if (sigma < dt) sigma = dt;

    for (size_t i = 0; i < num_pts; i++) {
        double t = i * dt;
        waveform->signal_p[i].time_ps = t;
        waveform->signal_n[i].time_ps = t;

        double vp = 0.0;
        double vn = 0.0;

        /* Convolve pattern with error-function edges */
        for (size_t k = 0; k < pattern_len; k++) {
            double t_edge = k * ui_ps;
            double bit_val = (pattern[k] == 1) ? amplitude_v : 0.0;

            /* Rising and falling edges via difference of two erf steps */
            double arg_p = (t - t_edge) / (sigma * M_SQRT2);
            double edge_p = 0.5 * (1.0 + erf(arg_p));

            double arg_p_next = (t - t_edge - ui_ps) / (sigma * M_SQRT2);
            double edge_p_next = 0.5 * (1.0 + erf(arg_p_next));

            vp += bit_val * (edge_p - edge_p_next);

            /* N leg with skew: delayed by skew_ps */
            double arg_n = (t - t_edge - skew_ps) / (sigma * M_SQRT2);
            double edge_n = 0.5 * (1.0 + erf(arg_n));

            double arg_n_next = (t - t_edge - skew_ps - ui_ps) / (sigma * M_SQRT2);
            double edge_n_next = 0.5 * (1.0 + erf(arg_n_next));

            vn += bit_val * (edge_n - edge_n_next);
        }

        waveform->signal_p[i].voltage = vp;
        waveform->signal_n[i].voltage = vn;
    }

    return 0;
}

/* =========================================================================
 * L6 ? Construct Eye Diagram from Differential Waveform
 * =========================================================================
 *
 * 1. Extract differential signal: V_diff(t) = V_P(t) - V_N(t)
 * 2. Find all zero-crossings to determine UI boundaries
 * 3. Overlay each UI segment to build the eye
 * 4. Compute eye metrics: height, width, rise/fall time, jitter
 *
 * Eye height: voltage difference at center of UI
 * Eye width: time between left and right zero-crossings
 * Jitter: standard deviation of zero-crossing times
 */
int dp_eye_construct(const dp_differential_waveform_t *waveform,
                      dp_eye_diagram_t *eye)
{
    if (!waveform || !eye || waveform->num_points < 4) return -1;
    if (!waveform->signal_p || !waveform->signal_n) return -1;

    size_t n = waveform->num_points;
    double dt = waveform->sample_interval_ps;
    double ui_ps = dp_unit_interval_ps(waveform->bit_rate_gbps,
                                        waveform->encoding);

    /* Construct differential signal */
    dp_waveform_point_t *diff = (dp_waveform_point_t *)
        malloc(n * sizeof(dp_waveform_point_t));
    if (!diff) return -1;

    double max_v = -1e100, min_v = 1e100;
    for (size_t i = 0; i < n; i++) {
        diff[i].time_ps = waveform->signal_p[i].time_ps;
        diff[i].voltage = waveform->signal_p[i].voltage
                        - waveform->signal_n[i].voltage;
        if (diff[i].voltage > max_v) max_v = diff[i].voltage;
        if (diff[i].voltage < min_v) min_v = diff[i].voltage;
    }

    eye->eye_amplitude_v = max_v - min_v;

    /* Find zero crossings (50% threshold) */
    double threshold = (max_v + min_v) / 2.0;
    double *crossing_times = (double *)malloc(n * sizeof(double));
    int *crossing_dirs = (int *)malloc(n * sizeof(int));
    if (!crossing_times || !crossing_dirs) {
        free(diff); free(crossing_times); free(crossing_dirs);
        return -1;
    }

    int num_crossings = 0;
    for (size_t i = 1; i < n && num_crossings < (int)n; i++) {
        if (diff[i - 1].voltage < threshold && diff[i].voltage >= threshold) {
            double frac = (threshold - diff[i - 1].voltage)
                        / (diff[i].voltage - diff[i - 1].voltage);
            crossing_times[num_crossings] = diff[i - 1].time_ps
                + frac * (diff[i].time_ps - diff[i - 1].time_ps);
            crossing_dirs[num_crossings] = 1; /* Rising */
            num_crossings++;
        } else if (diff[i - 1].voltage > threshold && diff[i].voltage <= threshold) {
            double frac = (diff[i - 1].voltage - threshold)
                        / (diff[i - 1].voltage - diff[i].voltage);
            crossing_times[num_crossings] = diff[i - 1].time_ps
                + frac * (diff[i].time_ps - diff[i - 1].time_ps);
            crossing_dirs[num_crossings] = -1; /* Falling */
            num_crossings++;
        }
    }

    if (num_crossings < 2) {
        free(diff); free(crossing_times); free(crossing_dirs);
        return -1;
    }

    /* Compute jitter from crossing times relative to ideal UI */
    double sum_jitter = 0.0, sum_jitter_sq = 0.0;
    double sum_p2p = 0.0;
    double min_jitter = 1e100, max_jitter = -1e100;

    for (int i = 1; i < num_crossings; i++) {
        double measured_ui = crossing_times[i] - crossing_times[i - 1];
        double jitter = measured_ui - ui_ps;
        sum_jitter += jitter;
        sum_jitter_sq += jitter * jitter;
        if (jitter < min_jitter) min_jitter = jitter;
        if (jitter > max_jitter) max_jitter = jitter;
    }

    int n_jitter = num_crossings - 1;
    double mean_jitter = sum_jitter / n_jitter;
    eye->rms_jitter_ps = sqrt(sum_jitter_sq / n_jitter - mean_jitter * mean_jitter);
    eye->peak_to_peak_jitter_ps = max_jitter - min_jitter;

    /* Eye width = average time between rise and adjacent fall crossings */
    double sum_width = 0.0;
    int width_count = 0;
    for (int i = 0; i < num_crossings - 1; i++) {
        if (crossing_dirs[i] > 0 && crossing_dirs[i + 1] < 0) {
            sum_width += crossing_times[i + 1] - crossing_times[i];
            width_count++;
        }
    }

    eye->eye_width_ps = (width_count > 0) ? sum_width / width_count : ui_ps;
    eye->eye_width_ui = eye->eye_width_ps / ui_ps;

    /* Eye height = min of "1" level - max of "0" level at center of eye */
    double center_offset = ui_ps / 2.0;
    double sum_high = 0.0, sum_low = 0.0;
    int n_high = 0, n_low = 0;

    for (int i = 0; i < num_crossings - 1; i++) {
        if (crossing_dirs[i] < 0 && crossing_dirs[i + 1] > 0) {
            /* This UI starts at falling and ends at rising:
             * "1" bit (center is after rising edge of previous UI) */
            double t_center = crossing_times[i] + center_offset;
            /* Interpolate diff signal at t_center */
            size_t idx = (size_t)(t_center / dt);
            if (idx < n - 1) {
                double frac = (t_center - diff[idx].time_ps) / dt;
                double v_center = diff[idx].voltage * (1.0 - frac)
                                + diff[idx + 1].voltage * frac;
                sum_high += v_center;
                n_high++;
            }
        } else if (crossing_dirs[i] > 0 && crossing_dirs[i + 1] < 0) {
            /* "0" bit */
            double t_center = crossing_times[i] + center_offset;
            size_t idx = (size_t)(t_center / dt);
            if (idx < n - 1) {
                double frac = (t_center - diff[idx].time_ps) / dt;
                double v_center = diff[idx].voltage * (1.0 - frac)
                                + diff[idx + 1].voltage * frac;
                sum_low += v_center;
                n_low++;
            }
        }
    }

    double v_high = (n_high > 0) ? sum_high / n_high : max_v;
    double v_low = (n_low > 0) ? sum_low / n_low : min_v;
    eye->eye_height_v = v_high - v_low;

    /* Crossing percentage */
    eye->crossing_percent = (threshold - min_v) / (max_v - min_v) * 100.0;

    /* Rise/fall time measurement */
    if (num_crossings > 0) {
        /* Find first rising edge for rise time measurement */
        for (int i = 0; i < num_crossings; i++) {
            if (crossing_dirs[i] > 0) {
                size_t idx = (size_t)(crossing_times[i] / dt);
                if (idx < n - 1) {
                    double rt;
                    /* Search backward for 20% point, forward for 80% */
                    double v20 = min_v + 0.20 * (max_v - min_v);
                    double v80 = min_v + 0.80 * (max_v - min_v);
                    double t20 = 0, t80 = 0;
                    int found20 = 0, found80 = 0;

                    for (size_t j = idx; j > 0; j--) {
                        if (!found20 && diff[j - 1].voltage < v20
                            && diff[j].voltage >= v20) {
                            double frac = (v20 - diff[j - 1].voltage)
                                        / (diff[j].voltage - diff[j - 1].voltage);
                            t20 = diff[j - 1].time_ps
                                + frac * (diff[j].time_ps - diff[j - 1].time_ps);
                            found20 = 1;
                        }
                    }
                    for (size_t j = idx + 1; j < n - 1; j++) {
                        if (!found80 && diff[j].voltage < v80
                            && diff[j + 1].voltage >= v80) {
                            double frac = (v80 - diff[j].voltage)
                                        / (diff[j + 1].voltage - diff[j].voltage);
                            t80 = diff[j].time_ps
                                + frac * (diff[j + 1].time_ps - diff[j].time_ps);
                            found80 = 1;
                        }
                    }
                    if (found20 && found80) {
                        eye->rise_time_ps = t80 - t20;
                    }
                }
                break;
            }
        }
    }

    /* Mask violation check */
    eye->mask_hit_count = 0;
    eye->total_ui_count = num_crossings - 1;

    /* Eye height degradation from skew */
    eye->eye_height_with_skew = eye->eye_height_v;
    eye->skew_ps = waveform->encoding == DP_ENC_NRZ ? 0.0 : 0.0;
    /* Eye height without skew would be computed by re-running with skew=0 */

    free(diff);
    free(crossing_times);
    free(crossing_dirs);
    return 0;
}

/* =========================================================================
 * L6 ? Eye Mask Compliance Check
 * =========================================================================
 *
 * Checks if any waveform point falls inside the eye mask.
 * Uses diamond/hexagon mask defined by four corner points.
 *
 * A point (t, v) violates the mask if it falls within the polygon
 * defined by the mask vertices. Uses ray-casting algorithm.
 */
int dp_eye_check_mask(const dp_differential_waveform_t *waveform,
                       dp_eye_diagram_t *eye)
{
    if (!waveform || !eye || waveform->num_points < 2) return -1;

    size_t n = waveform->num_points;
    if (!waveform->signal_p || !waveform->signal_n) return -1;

    /* Build differential signal */
    dp_waveform_point_t *diff = (dp_waveform_point_t *)
        malloc(n * sizeof(dp_waveform_point_t));
    if (!diff) return -1;

    double max_v = -1e100, min_v = 1e100;
    for (size_t i = 0; i < n; i++) {
        diff[i].time_ps = waveform->signal_p[i].time_ps;
        diff[i].voltage = waveform->signal_p[i].voltage
                        - waveform->signal_n[i].voltage;
        if (diff[i].voltage > max_v) max_v = diff[i].voltage;
        if (diff[i].voltage < min_v) min_v = diff[i].voltage;
    }

    double ui_ps = dp_unit_interval_ps(waveform->bit_rate_gbps,
                                        waveform->encoding);

    /* Define mask as diamond polygon in UI coordinates */
    double hw = eye->mask_width_ui * ui_ps / 2.0;
    double hv = eye->mask_height_v / 2.0;
    double cx = eye->mask_center_ui * ui_ps;
    double cy = eye->mask_center_v;

    double mask_x[4] = { cx - hw, cx,      cx + hw, cx };
    double mask_y[4] = { cy,      cy + hv, cy,      cy - hv };

    int hits = 0;

    for (size_t i = 0; i < n; i++) {
        /* Fold time into [0, UI) */
        double t_folded = fmod(diff[i].time_ps, ui_ps);
        if (t_folded < 0) t_folded += ui_ps;

        /* Point-in-polygon test (ray casting) */
        int inside = 0;
        for (int j = 0; j < 4; j++) {
            int k = (j + 1) % 4;
            if (((mask_y[j] > diff[i].voltage) != (mask_y[k] > diff[i].voltage))
                && (t_folded < (mask_x[k] - mask_x[j])
                    * (diff[i].voltage - mask_y[j]) / (mask_y[k] - mask_y[j])
                    + mask_x[j])) {
                inside = !inside;
            }
        }
        if (inside) hits++;
    }

    eye->mask_hit_count = hits;
    free(diff);
    return hits;
}

/* =========================================================================
 * L6 ? Eye Height vs Skew Sensitivity
 * =========================================================================
 *
 * Sweeps the intra-pair skew and measures eye height at each value.
 * This characterizes how sensitive a particular link is to skew.
 *
 * For NRZ signaling, the approximate eye height degradation is:
 * ?H ? (?_skew / UI) ? V_pp  for ?_skew ? UI
 *
 * At larger skew values, the degradation becomes nonlinear as the
 * eye opening collapses.
 */
int dp_eye_skew_sensitivity(double bit_rate_gbps, double amplitude_v,
                             double rise_time_ps, double skew_start_ps,
                             double skew_stop_ps, double skew_step_ps,
                             int prbs_order, double *heights)
{
    if (bit_rate_gbps <= 0.0 || amplitude_v <= 0.0 || rise_time_ps <= 0.0
        || skew_step_ps <= 0.0 || !heights) return -1;

    /* Generate a PRBS pattern */
    int pattern_len = (1 << prbs_order) - 1;
    if (pattern_len < 15) pattern_len = 127; /* Minimum for PRBS-7 */

    int *pattern = (int *)malloc(pattern_len * sizeof(int));
    if (!pattern) return -1;

    dp_eye_generate_prbs(pattern, pattern_len, prbs_order);

    int samples_per_ui = 32;
    int n_steps = (int)((skew_stop_ps - skew_start_ps) / skew_step_ps) + 1;
    if (n_steps < 1) { free(pattern); return -1; }

    for (int step = 0; step < n_steps; step++) {
        double skew = skew_start_ps + step * skew_step_ps;

        dp_differential_waveform_t waveform = {0};
        if (dp_eye_generate_skewed_waveform(&waveform, pattern, pattern_len,
                                              bit_rate_gbps, amplitude_v,
                                              rise_time_ps, skew,
                                              samples_per_ui) < 0) {
            heights[step] = -1.0;
            continue;
        }

        dp_eye_diagram_t eye_result = {0};
        if (dp_eye_construct(&waveform, &eye_result) == 0) {
            heights[step] = eye_result.eye_height_v;
        } else {
            heights[step] = -1.0;
        }

        free(waveform.signal_p);
        free(waveform.signal_n);
    }

    free(pattern);
    return n_steps;
}

/* =========================================================================
 * L6 ? Differential Eye from Single-Ended Captures
 * =========================================================================
 *
 * When using a 2-channel oscilloscope, captures P and N signals
 * separately. This computes V_diff = V_P - V_N, accounting for
 * scope channel-to-channel skew calibration.
 */
int dp_eye_from_single_ended(const dp_waveform_point_t *se_waveform_p,
                              const dp_waveform_point_t *se_waveform_n,
                              size_t num_pts, double scope_skew_ps,
                              dp_eye_diagram_t *eye)
{
    if (!se_waveform_p || !se_waveform_n || num_pts < 2 || !eye) return -1;

    dp_differential_waveform_t waveform;
    waveform.signal_p = (dp_waveform_point_t *)
        malloc(num_pts * sizeof(dp_waveform_point_t));
    waveform.signal_n = (dp_waveform_point_t *)
        malloc(num_pts * sizeof(dp_waveform_point_t));
    if (!waveform.signal_p || !waveform.signal_n) {
        free(waveform.signal_p);
        free(waveform.signal_n);
        return -1;
    }

    /* Copy P leg directly, shift N leg by scope_skew for correction */
    memcpy(waveform.signal_p, se_waveform_p, num_pts * sizeof(dp_waveform_point_t));

    for (size_t i = 0; i < num_pts; i++) {
        waveform.signal_n[i].voltage = se_waveform_n[i].voltage;
        waveform.signal_n[i].time_ps = se_waveform_n[i].time_ps - scope_skew_ps;
    }

    waveform.num_points = num_pts;
    waveform.sample_interval_ps = se_waveform_p[1].time_ps - se_waveform_p[0].time_ps;
    waveform.t_start_ps = se_waveform_p[0].time_ps;
    waveform.t_stop_ps = se_waveform_p[num_pts - 1].time_ps;
    waveform.bit_rate_gbps = 1.0;
    waveform.encoding = DP_ENC_NRZ;

    int ret = dp_eye_construct(&waveform, eye);

    free(waveform.signal_p);
    free(waveform.signal_n);
    return ret;
}

/* =========================================================================
 * L6 ? Maximum Tolerable Skew Estimation
 * =========================================================================
 *
 * Given a required minimum eye height (derived from BER requirements),
 * estimates the maximum intra-pair skew that can be tolerated.
 *
 * For NRZ, the eye height vs skew is approximately linear for small skew:
 * H(?) ? H_0 ? (1 - ?/UI) for ? ? UI
 *
 * Solving for ?: ?_max ? UI ? (1 - H_min/H_0)
 */
int dp_eye_max_tolerable_skew(double bit_rate_gbps, double amplitude_v,
                               double rise_time_ps, double min_eye_height_v,
                               double *max_skew_ps_out)
{
    if (bit_rate_gbps <= 0.0 || amplitude_v <= 0.0 || rise_time_ps <= 0.0
        || !max_skew_ps_out) return -1;

    double ui_ps = dp_unit_interval_ps(bit_rate_gbps, DP_ENC_NRZ);

    /* Approximate zero-skew eye height (ideal case with no ISI) */
    double h0 = amplitude_v * (1.0 - 2.0 * rise_time_ps / ui_ps);
    if (h0 < min_eye_height_v) {
        /* Even without skew, eye height is insufficient */
        *max_skew_ps_out = 0.0;
        return 0;
    }

    /* Linear approximation: H(?) ? H_0 ? (1 - ?/UI) */
    double tau_max = ui_ps * (1.0 - min_eye_height_v / h0);
    if (tau_max < 0.0) tau_max = 0.0;

    *max_skew_ps_out = tau_max;
    return 0;
}

/* =========================================================================
 * L6 ? Statistical Eye from S-Parameters
 * =========================================================================
 *
 * Constructs an eye diagram using statistical methods without explicit
 * time-domain simulation. Uses the channel single-bit response (SBR)
 * convolved with data statistics.
 *
 * Key steps:
 * 1. Convert S-parameters to single-bit response via IFFT
 * 2. Convolve SBR with all possible bit patterns (limited memory depth)
 * 3. Build probability distribution of signal levels at each time offset
 * 4. Extract eye opening from the bathtub
 */
int dp_eye_statistical_from_sparam(const dp_sparam_matrix_t *sparam,
                                    double bit_rate_gbps, double amplitude_v,
                                    dp_eye_diagram_t *eye)
{
    if (!sparam || !eye || bit_rate_gbps <= 0.0) return -1;
    if (sparam->num_freq_points < 4) return -1;

    /* Placeholder for statistical eye calculation from S-parameters.
     * Full implementation requires:
     * 1. IFFT to get impulse response
     * 2. Integrate to step response
     * 3. Single-bit response extraction
     * 4. Peak Distortion Analysis or statistical convolution
     *
     * For now, provide a simplified estimate based on loss and bandwidth.
     */
    double nyquist_freq = bit_rate_gbps / 2.0;

    /* Find insertion loss at Nyquist */
    double il_at_nyquist = 0.0;
    double best_freq = sparam->freq_ghz[0];
    for (size_t i = 0; i < sparam->num_freq_points; i++) {
        if (fabs(sparam->freq_ghz[i] - nyquist_freq) < fabs(best_freq - nyquist_freq)) {
            best_freq = sparam->freq_ghz[i];
            il_at_nyquist = -20.0 * log10(cabs(sparam->data[i].s_dd));
            if (il_at_nyquist < 0.0) il_at_nyquist = 0.0;
        }
    }

    /* Simple model: eye height degrades with insertion loss
     * H_eye ? V_pp ? (1 - il_at_nyquist / il_critical)
     * where il_critical ~ 20 dB as a rough rule of thumb */
    double il_critical_db = 20.0;
    double loss_factor = 1.0 - (il_at_nyquist / il_critical_db);
    if (loss_factor < 0.05) loss_factor = 0.05;

    double ui_ps = dp_unit_interval_ps(bit_rate_gbps, DP_ENC_NRZ);

    /* Eye height estimation */
    eye->eye_height_v = amplitude_v * loss_factor;
    eye->eye_amplitude_v = amplitude_v;
    eye->eye_width_ps = ui_ps * 0.7 * loss_factor;
    eye->eye_width_ui = 0.7 * loss_factor;

    /* Assume 1 ps RMS jitter per 3 dB of loss (empirical) */
    eye->rms_jitter_ps = 1.0 + il_at_nyquist / 3.0;
    eye->peak_to_peak_jitter_ps = eye->rms_jitter_ps * 14.0;

    eye->total_ui_count = 1000000; /* Statistical equivalent */
    eye->mask_hit_count = 0;

    return 0;
}

/* =========================================================================
 * Utility: Unit Interval Computation
 * =========================================================================
 */
double dp_eye_unit_interval_ps(double bit_rate_gbps, dp_encoding_t encoding)
{
    return dp_unit_interval_ps(bit_rate_gbps, encoding);
}

/* =========================================================================
 * Utility: Rise/Fall Time Measurement
 * =========================================================================
 */
double dp_eye_measure_rise_time(const dp_waveform_point_t *waveform,
                                 size_t num_pts, size_t start_idx,
                                 int direction, dp_rise_convention_t convention,
                                 double amplitude, double baseline)
{
    if (!waveform || num_pts < 4 || start_idx >= num_pts) return -1.0;

    double lo_pct, hi_pct;
    switch (convention) {
    case DP_RISE_10_90: lo_pct = 0.10; hi_pct = 0.90; break;
    case DP_RISE_20_80: lo_pct = 0.20; hi_pct = 0.80; break;
    case DP_RISE_30_70: lo_pct = 0.30; hi_pct = 0.70; break;
    default: return -1.0;
    }

    double lo_v = baseline + amplitude * lo_pct;
    double hi_v = baseline + amplitude * hi_pct;

    double t_lo = -1.0, t_hi = -1.0;

    if (direction > 0) {
        /* Rising edge search */
        for (size_t i = start_idx; i < num_pts - 1; i++) {
            if (t_lo < 0 && waveform[i].voltage < lo_v
                && waveform[i + 1].voltage >= lo_v) {
                double frac = (lo_v - waveform[i].voltage)
                            / (waveform[i + 1].voltage - waveform[i].voltage);
                t_lo = waveform[i].time_ps
                     + frac * (waveform[i + 1].time_ps - waveform[i].time_ps);
            }
            if (t_hi < 0 && waveform[i].voltage < hi_v
                && waveform[i + 1].voltage >= hi_v) {
                double frac = (hi_v - waveform[i].voltage)
                            / (waveform[i + 1].voltage - waveform[i].voltage);
                t_hi = waveform[i].time_ps
                     + frac * (waveform[i + 1].time_ps - waveform[i].time_ps);
            }
            if (t_lo >= 0 && t_hi >= 0) break;
        }
    } else {
        /* Falling edge search */
        for (size_t i = start_idx; i < num_pts - 1; i++) {
            if (t_hi < 0 && waveform[i].voltage > hi_v
                && waveform[i + 1].voltage <= hi_v) {
                double frac = (waveform[i].voltage - hi_v)
                            / (waveform[i].voltage - waveform[i + 1].voltage);
                t_hi = waveform[i].time_ps
                     + frac * (waveform[i + 1].time_ps - waveform[i].time_ps);
            }
            if (t_lo < 0 && waveform[i].voltage > lo_v
                && waveform[i + 1].voltage <= lo_v) {
                double frac = (waveform[i].voltage - lo_v)
                            / (waveform[i].voltage - waveform[i + 1].voltage);
                t_lo = waveform[i].time_ps
                     + frac * (waveform[i + 1].time_ps - waveform[i].time_ps);
            }
            if (t_lo >= 0 && t_hi >= 0) break;
        }
    }

    if (t_lo < 0 || t_hi < 0) return -1.0;
    return fabs(t_hi - t_lo);
}

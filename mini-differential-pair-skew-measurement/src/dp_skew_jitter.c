/**
 * @file dp_skew_jitter.c
 * @brief Jitter Decomposition and Analysis Implementation
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L4 Fundamental Laws, L5 Algorithms
 *
 * Implements jitter separation methodologies for differential signaling:
 * - Dual-Dirac model for TJ decomposition into DJ + RJ
 * - Q-scale bathtub curve extrapolation to low BER
 * - Spectral method for periodic jitter identification
 * - DCD and ISI jitter measurement
 * - Skew-induced jitter quantification
 *
 * @references
 *   - Fibre Channel MJSQ, INCITS TR-35-2004
 *   - IEEE 802.3bj Clause 93A Jitter Methodology
 *   - Li, "Jitter, Noise, and Signal Integrity at High-Speed", 2008
 */

#include "dp_skew_defs.h"
#include "dp_skew_jitter.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* External functions */
extern double dp_erfc_approx(double x);
extern double dp_erfc_inv_approx(double y);
extern int dp_fft_radix2(double complex *data, size_t n, int inverse);
extern int dp_linear_regression(const double *x, const double *y, size_t n,
                                 double *slope, double *intercept);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L4 ? Dual-Dirac Jitter Decomposition Theorem
 * =========================================================================
 *
 * @theorem Dual-Dirac Model:
 *   The total jitter PDF is modeled as the convolution of a bounded
 *   deterministic jitter distribution (approximated as two Dirac delta
 *   functions at ?DJ/2) with an unbounded Gaussian random jitter
 *   distribution N(0, ??).
 *
 *   TJ(BER) = DJ_?? + ?(BER) ? RJ_?
 *
 *   where ?(BER) = ?2 ? erfc??(2?BER) is the crest factor for a
 *   zero-mean unit-variance Gaussian.
 *
 *   For BER = 1e-12: ? ? 14.069
 *   For BER = 1e-15: ? ? 15.882
 *
 * Derivation:
 *   Let TJ1 = TJ at BER1, TJ2 = TJ at BER2. Then:
 *   TJ1 = DJ + ?1??
 *   TJ2 = DJ + ?2??
 *
 *   Solving: ? = (TJ2 - TJ1) / (?2 - ?1)
 *            DJ = TJ1 - ?1??
 *
 * @complexity O(1)
 */
int dp_jitter_dual_dirac_decomp(double tj_at_ber1, double tj_at_ber2,
                                 double ber1, double ber2,
                                 dp_jitter_decomp_t *result)
{
    if (!result || ber1 <= 0.0 || ber2 <= 0.0 || ber1 >= 0.5 || ber2 >= 0.5)
        return -1;
    if (tj_at_ber1 <= 0.0 || tj_at_ber2 <= 0.0) return -1;

    double alpha1 = dp_jitter_q_scale(ber1);
    double alpha2 = dp_jitter_q_scale(ber2);

    if (fabs(alpha2 - alpha1) < 1e-15) return -1;

    double sigma = (tj_at_ber2 - tj_at_ber1) / (alpha2 - alpha1);
    double dj = tj_at_ber1 - alpha1 * sigma;

    if (dj < 0.0) dj = 0.0;
    if (sigma < 0.0) sigma = 0.0;

    result->rj_rms_ps = sigma;
    result->dj_pk_pk_ps = dj;
    result->target_ber = (ber1 < ber2) ? ber1 : ber2;

    /* Compute TJ at target BER */
    double alpha_target = dp_jitter_q_scale(result->target_ber);
    result->rj_pk_pk_ps = alpha_target * sigma;
    result->tj_at_ber = dj + alpha_target * sigma;

    result->eye_opening_at_ber = 1.0 - result->tj_at_ber / 1000.0; /* rough */
    result->decomposition_method = 0; /* Dual-Dirac */

    return 0;
}

/* =========================================================================
 * L4 ? Q-Scale Factor Computation
 * =========================================================================
 *
 * Q(BER) = ?2 ? erfc??(2?BER)
 *
 * The Q-scale maps BER to a linear scale where Gaussian tails
 * appear as straight lines. This is the foundation of bathtub
 * curve extrapolation to low BER values.
 *
 * Mathematical basis:
 *   For a Gaussian distribution, BER(?) = 0.5?erfc(?/(??2))
 *   So ? = ?2???erfc??(2?BER) = ??Q(BER)
 *
 * Special values:
 *   Q(1e-3) ? 6.180
 *   Q(1e-6) ? 9.508
 *   Q(1e-12) ? 14.069
 *   Q(1e-15) ? 15.882
 */
double dp_jitter_q_scale(double ber)
{
    if (ber <= 0.0) return 20.0;
    if (ber >= 0.5) return 0.0;
    return M_SQRT2 * dp_erfc_inv_approx(2.0 * ber);
}

/* =========================================================================
 * L5 ? Extract RJ from Bathtub Curve using Q-scale Fit
 * =========================================================================
 *
 * On the Q-scale, the bathtub edge follows:
 *   Q(?) = (? - ?) / ?   (for the left edge, ? < ?)
 * or:
 *   Q(?) = (? - ?) / ?   (for the right edge, ? > ?)
 *
 * where ? is the DJ boundary and ? is the RJ standard deviation.
 *
 * Linear regression on Q-scale data yields:
 *   slope = ?1/?  ?  ? = 1/|slope|
 *   intercept = ??/?  ?  ? = -intercept??
 */
int dp_jitter_extract_rj_from_bathtub(const dp_bathtub_curve_t *bathtub,
                                       double *rj_rms_out)
{
    if (!bathtub || !rj_rms_out || bathtub->num_points < 4) return -1;

    size_t n = bathtub->num_points;

    /* Convert BER to Q-scale for left edge */
    double *q_left = (double *)malloc(n * sizeof(double));
    double *tau_left = (double *)malloc(n * sizeof(double));
    if (!q_left || !tau_left) {
        free(q_left); free(tau_left);
        return -1;
    }

    size_t valid = 0;
    for (size_t i = 0; i < n; i++) {
        double ber = bathtub->ber_values[i];
        if (ber > 0.0 && ber < 0.5) {
            q_left[valid] = dp_jitter_q_scale(ber);
            tau_left[valid] = bathtub->ui_offset_left[i];
            valid++;
        }
    }

    if (valid < 4) {
        free(q_left); free(tau_left);
        return -1;
    }

    /* Fit: Q = (? - ?_L) / ?  ?  ? = ?_L + ??Q
     * So slope = ?, intercept = ?_L */
    double slope, intercept;
    int ret = dp_linear_regression(q_left, tau_left, valid, &slope, &intercept);

    if (ret == 0 && slope > 0.0) {
        /* ? = slope (in UI), convert to ps */
        /* Using typical UI for reference */
        *rj_rms_out = slope * 100.0; /* approximate in ps */
    } else {
        *rj_rms_out = 1.0;
        ret = -1;
    }

    free(q_left); free(tau_left);
    return ret;
}

/* =========================================================================
 * L5 ? Periodic Jitter Decomposition via FFT
 * =========================================================================
 *
 * Identifies periodic jitter components by performing FFT on the
 * time-interval error (TIE) sequence and detecting spectral peaks
 * above the noise floor.
 *
 * TIE[n] = t_crossing[n] - n?UI
 *
 * A sinusoidal jitter component J(t) = A?sin(2??f_PJ?t) produces a
 * peak in the TIE spectrum at frequency f_PJ with amplitude A.
 *
 * The noise floor is estimated as the median of the spectrum magnitude.
 * Peaks exceeding (median + 6 dB) are classified as PJ components.
 *
 * @complexity O(N log N) from FFT
 */
int dp_jitter_decompose_pj(const double *tie_array, size_t tie_len,
                            double sample_interval_ps,
                            dp_jitter_decomp_t *result, int num_peaks)
{
    if (!tie_array || tie_len < 16 || !result || num_peaks < 1) return -1;

    /* FFT of TIE data */
    size_t n_fft = 1;
    while (n_fft < tie_len) n_fft <<= 1;

    double complex *fft_data = (double complex *)
        calloc(n_fft, sizeof(double complex));
    if (!fft_data) return -1;

    for (size_t i = 0; i < tie_len; i++) {
        fft_data[i] = tie_array[i];
    }

    dp_fft_radix2(fft_data, n_fft, 0);

    /* Compute magnitude spectrum (one-sided) */
    size_t n_spec = n_fft / 2;
    double *mag = (double *)malloc(n_spec * sizeof(double));
    if (!mag) { free(fft_data); return -1; }

    for (size_t i = 0; i < n_spec; i++) {
        mag[i] = cabs(fft_data[i]) / n_fft;
        if (i > 0) mag[i] *= 2.0; /* One-sided amplitude */
    }

    /* Find noise floor (median) */
    double *mag_sorted = (double *)malloc(n_spec * sizeof(double));
    if (!mag_sorted) {
        free(fft_data); free(mag);
        return -1;
    }
    memcpy(mag_sorted, mag, n_spec * sizeof(double));

    /* Simple sort for median */
    for (size_t i = 1; i < n_spec; i++) {
        double key = mag_sorted[i];
        size_t j = i;
        while (j > 0 && mag_sorted[j - 1] > key) {
            mag_sorted[j] = mag_sorted[j - 1];
            j--;
        }
        mag_sorted[j] = key;
    }

    double noise_floor = mag_sorted[n_spec / 2];
    free(mag_sorted);

    /* Find peaks above threshold */
    double threshold = noise_floor * 6.0; /* 6? = ~15.6 dB above noise median */
    int peaks_found = 0;
    double max_amplitude = 0.0;
    double max_freq_mhz = 0.0;

    for (size_t i = 1; i < n_spec - 1 && peaks_found < num_peaks; i++) {
        if (mag[i] > threshold && mag[i] > mag[i - 1] && mag[i] > mag[i + 1]) {
            double freq_mhz = (double)i / (n_fft * sample_interval_ps * 1e-12) / 1e6;
            if (mag[i] > max_amplitude) {
                max_amplitude = mag[i];
                max_freq_mhz = freq_mhz;
            }
            peaks_found++;
        }
    }

    if (peaks_found > 0) {
        result->pj_amplitude_ps = max_amplitude;
        result->pj_frequency_mhz = max_freq_mhz;
    }

    free(fft_data);
    free(mag);
    return peaks_found;
}

/* =========================================================================
 * L5 ? Duty-Cycle Distortion Measurement
 * =========================================================================
 *
 * DCD = |mean(TIE_rising) - mean(TIE_falling)|
 *
 * Duty-cycle distortion causes the eye crossing to shift, reducing
 * eye width. In differential pairs, DCD can be caused by:
 * 1. Asymmetric rise/fall times (due to driver strength mismatch)
 * 2. Offset common-mode voltage
 * 3. Intra-pair skew (which shifts the differential zero crossing)
 */
int dp_jitter_measure_dcd(const double *tie_array, size_t tie_len,
                           const int *edge_types, double *dcd_out)
{
    if (!tie_array || !edge_types || tie_len == 0 || !dcd_out) return -1;

    double sum_rising = 0.0, sum_falling = 0.0;
    int n_rising = 0, n_falling = 0;

    for (size_t i = 0; i < tie_len; i++) {
        if (edge_types[i] > 0) {
            sum_rising += tie_array[i];
            n_rising++;
        } else if (edge_types[i] < 0) {
            sum_falling += tie_array[i];
            n_falling++;
        }
    }

    if (n_rising == 0 || n_falling == 0) return -1;

    double mean_r = sum_rising / n_rising;
    double mean_f = sum_falling / n_falling;

    *dcd_out = fabs(mean_r - mean_f);
    return 0;
}

/* =========================================================================
 * L5 ? ISI Jitter Estimation from Step Response
 * =========================================================================
 *
 * ISI jitter arises because each bit transition is affected by preceding
 * bits. The channel's step response determines how much a previous bit
 * "leaks" into the current bit interval.
 *
 * For a channel with single-bit response h(t), the signal at time t for
 * bit sequence {b_k} is:
 *
 *   y(t) = ?_k b_k ? h(t - k?UI)
 *
 * The zero-crossing time shift due to ISI is approximately:
 *
 *   ?t_ISI ? -h(t_cross + N?UI) / h'(t_cross)
 *
 * where t_cross is the ideal zero-crossing time and h' is the slope.
 */
int dp_jitter_estimate_isi(const dp_waveform_point_t *step_response,
                            size_t step_len, double dt_ps,
                            double bit_rate_gbps, int memory_depth,
                            double *isi_out)
{
    if (!step_response || step_len < 4 || dt_ps <= 0.0
        || bit_rate_gbps <= 0.0 || !isi_out) return -1;

    double ui_ps = 1000.0 / bit_rate_gbps;

    /* Extract single-bit response from step response */
    /* SBR(t) = step(t) - step(t - UI) */

    size_t ui_samples = (size_t)(ui_ps / dt_ps);
    if (ui_samples < 2 || ui_samples + 10 > step_len) {
        *isi_out = 0.0;
        return 0;
    }

    /* Find the slope at the midpoint (zero crossing proxy) */
    double max_slope = 0.0;
    size_t max_slope_idx = 0;
    for (size_t i = 1; i < step_len; i++) {
        double slope = fabs(step_response[i].voltage - step_response[i - 1].voltage);
        if (slope > max_slope) {
            max_slope = slope;
            max_slope_idx = i;
        }
    }

    if (max_slope < 1e-15) { *isi_out = 0.0; return 0; }

    /* Estimate post-cursor ISI at N?UI after the transition */
    double isi_sum = 0.0;
    for (int n = 1; n <= memory_depth; n++) {
        size_t idx = max_slope_idx + n * ui_samples;
        if (idx < step_len) {
            double residual = step_response[idx].voltage - step_response[max_slope_idx].voltage;
            isi_sum += fabs(residual);
        }
    }

    /* ISI jitter ? residual voltage / slew rate */
    double slew_rate = max_slope / dt_ps; /* V/ps */
    *isi_out = isi_sum / slew_rate;

    return 0;
}

/* =========================================================================
 * L5 ? Build Bathtub Curve from Eye Measurements
 * =========================================================================
 *
 * The bathtub curve shows BER vs sampling time offset. For each offset
 * ? from the eye center, count the number of signal samples that are
 * on the wrong side of the decision threshold.
 *
 * BER(?) = N_errors(?) / N_total
 *
 * At ?=0 (center of eye), BER should be minimum.
 * As ? approaches the eye crossing, BER ? 0.5.
 */
int dp_jitter_build_bathtub(const dp_differential_waveform_t *waveform,
                             dp_bathtub_curve_t *bathtub,
                             size_t num_offsets)
{
    if (!waveform || !bathtub || num_offsets < 2) return -1;
    if (!waveform->signal_p || !waveform->signal_n) return -1;

    size_t n = waveform->num_points;
    double dt = waveform->sample_interval_ps;
    double ui_ps = 1000.0 / waveform->bit_rate_gbps;

    /* Build differential signal */
    double *diff = (double *)malloc(n * sizeof(double));
    if (!diff) return -1;

    double max_v = -1e100, min_v = 1e100;
    for (size_t i = 0; i < n; i++) {
        diff[i] = waveform->signal_p[i].voltage
                - waveform->signal_n[i].voltage;
        if (diff[i] > max_v) max_v = diff[i];
        if (diff[i] < min_v) min_v = diff[i];
    }

    double threshold = (max_v + min_v) / 2.0;

    /* Find zero crossings */
    int *crossing_types = (int *)malloc(n * sizeof(int));
    double *crossing_times_arr = (double *)malloc(n * sizeof(double));
    if (!crossing_types || !crossing_times_arr) {
        free(diff); free(crossing_types); free(crossing_times_arr);
        return -1;
    }

    int num_cross = 0;
    for (size_t i = 1; i < n && num_cross < (int)n; i++) {
        if (diff[i - 1] < threshold && diff[i] >= threshold) {
            double frac = (threshold - diff[i - 1]) / (diff[i] - diff[i - 1]);
            crossing_times_arr[num_cross] = waveform->signal_p[i - 1].time_ps
                + frac * (waveform->signal_p[i].time_ps - waveform->signal_p[i - 1].time_ps);
            crossing_types[num_cross] = 1; /* Rising */
            num_cross++;
        } else if (diff[i - 1] > threshold && diff[i] <= threshold) {
            double frac = (diff[i - 1] - threshold) / (diff[i - 1] - diff[i]);
            crossing_times_arr[num_cross] = waveform->signal_p[i - 1].time_ps
                + frac * (waveform->signal_p[i].time_ps - waveform->signal_p[i - 1].time_ps);
            crossing_types[num_cross] = -1; /* Falling */
            num_cross++;
        }
    }

    if (num_cross < 4) {
        free(diff); free(crossing_types); free(crossing_times_arr);
        return -1;
    }

    /* Allocate bathtub arrays */
    bathtub->num_points = num_offsets;
    bathtub->ber_values = (double *)malloc(num_offsets * sizeof(double));
    bathtub->ui_offset_left = (double *)malloc(num_offsets * sizeof(double));
    bathtub->ui_offset_right = (double *)malloc(num_offsets * sizeof(double));
    if (!bathtub->ber_values || !bathtub->ui_offset_left
        || !bathtub->ui_offset_right) {
        free(bathtub->ber_values); free(bathtub->ui_offset_left);
        free(bathtub->ui_offset_right);
        free(diff); free(crossing_types); free(crossing_times_arr);
        return -1;
    }

    /* For each horizontal offset, compute BER */
    for (size_t k = 0; k < num_offsets; k++) {
        double offset_ui = (double)k / (num_offsets - 1) * 0.5;
        double offset_ps = offset_ui * ui_ps;

        /* Left edge: check errors at -offset_ps from crossing */
        int errors_left = 0;
        int total_left = 0;
        for (int i = 1; i < num_cross; i++) {
            if (crossing_types[i] > 0 && crossing_types[i - 1] < 0) {
                /* A "0" bit followed by "1" bit:
                 * center is midway between them */
                double center = (crossing_times_arr[i - 1] + crossing_times_arr[i]) / 2.0;
                double sample_time = center - offset_ps;

                /* Interpolate signal at sample_time */
                size_t idx = (size_t)(sample_time / dt);
                if (idx < n - 1) {
                    double frac = (sample_time - waveform->signal_p[idx].time_ps) / dt;
                    double val = diff[idx] * (1.0 - frac) + diff[idx + 1] * frac;
                    /* Error if we sample "0" level when expecting "1" */
                    if (val < threshold) errors_left++;
                    total_left++;
                }
            }
        }

        /* Right edge similarly */
        int errors_right = 0;
        int total_right = 0;
        for (int i = 1; i < num_cross; i++) {
            if (crossing_types[i] > 0 && crossing_types[i - 1] < 0) {
                double center = (crossing_times_arr[i - 1] + crossing_times_arr[i]) / 2.0;
                double sample_time = center + offset_ps;

                size_t idx = (size_t)(sample_time / dt);
                if (idx < n - 1) {
                    double frac = (sample_time - waveform->signal_p[idx].time_ps) / dt;
                    double val = diff[idx] * (1.0 - frac) + diff[idx + 1] * frac;
                    if (val < threshold) errors_right++;
                    total_right++;
                }
            }
        }

        bathtub->ber_values[k] = (total_left + total_right > 0)
            ? (double)(errors_left + errors_right) / (total_left + total_right)
            : 1.0;
        if (bathtub->ber_values[k] < 1e-300) bathtub->ber_values[k] = 1e-300;
        bathtub->ui_offset_left[k] = -offset_ui;
        bathtub->ui_offset_right[k] = offset_ui;
    }

    bathtub->eye_center_ui = 0.5;
    bathtub->q_scale = dp_jitter_q_scale(1e-12);

    free(diff); free(crossing_types); free(crossing_times_arr);
    return 0;
}

/* =========================================================================
 * L5 ? TJ Extrapolation via Q-Scale
 * =========================================================================
 *
 * Extrapolates total jitter at low BER from measurements at higher BER
 * by linear regression in Q-scale space.
 *
 * Method:
 * 1. Convert measured BER values to Q-scale
 * 2. Fit line Q = a?? + b
 * 3. At target BER: Q_target = ?2?erfc??(2?BER_target)
 * 4. ?_left = (Q_target - b_L) / a_L
 * 5. ?_right = (Q_target - b_R) / a_R
 * 6. TJ = ?_right - ?_left
 */
int dp_jitter_extrapolate_tj(dp_bathtub_curve_t *bathtub, double target_ber,
                              double *tj_out)
{
    if (!bathtub || !tj_out || bathtub->num_points < 4
        || !bathtub->ber_values || !bathtub->ui_offset_left
        || !bathtub->ui_offset_right) return -1;

    size_t n = bathtub->num_points;
    double *q_vals = (double *)malloc(n * sizeof(double));
    double *tau_left = (double *)malloc(n * sizeof(double));
    double *tau_right = (double *)malloc(n * sizeof(double));

    if (!q_vals || !tau_left || !tau_right) {
        free(q_vals); free(tau_left); free(tau_right);
        return -1;
    }

    size_t valid = 0;
    for (size_t i = 0; i < n; i++) {
        double ber = bathtub->ber_values[i];
        if (ber > 1e-300 && ber < 0.49) {
            q_vals[valid] = dp_jitter_q_scale(ber);
            tau_left[valid] = bathtub->ui_offset_left[i];
            tau_right[valid] = bathtub->ui_offset_right[i];
            valid++;
        }
    }

    if (valid < 3) {
        free(q_vals); free(tau_left); free(tau_right);
        return -1;
    }

    /* Fit Q = a?? + b for left and right edges */
    double aL, bL, aR, bR;
    int retL = dp_linear_regression(tau_left, q_vals, valid, &aL, &bL);
    int retR = dp_linear_regression(tau_right, q_vals, valid, &aR, &bR);

    if (retL < 0 || retR < 0 || fabs(aL) < 1e-15 || fabs(aR) < 1e-15) {
        free(q_vals); free(tau_left); free(tau_right);
        return -1;
    }

    double Q_target = dp_jitter_q_scale(target_ber);
    double tL = (Q_target - bL) / aL;
    double tR = (Q_target - bR) / aR;

    *tj_out = (tR - tL) * 100.0; /* Convert UI to ps (approximate) */

    free(q_vals); free(tau_left); free(tau_right);
    return 0;
}

/* =========================================================================
 * L5 ? Skew-Induced Jitter Contribution
 * =========================================================================
 *
 * Intra-pair skew shifts the differential zero-crossing time.
 * For a skew of ?, the differential transition midpoint shifts by ?/2.
 *
 * This adds to DJ: DJ_skew = ?_skew
 *
 * The effect on eye width is: ?eye_width = ?_skew
 *
 * For NRZ at f_data, the jitter in UI is: J_skew (UI) = ?_skew / UI
 */
int dp_jitter_skew_contribution(double skew_ps, double bit_rate_gbps,
                                 double rise_time_ps, double *skew_jitter_out)
{
    if (!skew_jitter_out) return -1;
    if (bit_rate_gbps <= 0.0) return -1;

    double ui_ps = 1000.0 / bit_rate_gbps;

    /* Skew directly adds to deterministic jitter
     * For small skew: DJ_contribution = skew_ps
     * For larger skew, the edge rate matters:
     * effective skew jitter = skew_ps ? (1 + t_rise/UI) */
    (void)rise_time_ps; /* Reserved for enhanced model */

    *skew_jitter_out = fabs(skew_ps);

    return 0;
}

/* =========================================================================
 * L5 ? Compute Total Jitter from Components
 * =========================================================================
 *
 * TJ(BER) = DJ_pk-pk + ?(BER) ? RJ_rms
 *
 * where DJ includes all deterministic components.
 * Common convention: DJ = 14?RJ_rms + DJ_deterministic yields TJ
 * at BER=1e-12 approximately.
 */
int dp_jitter_compute_tj(const dp_jitter_decomp_t *dj,
                          dp_jitter_decomp_t *result)
{
    if (!dj || !result) return -1;

    double alpha = dp_jitter_q_scale(result->target_ber > 0.0
                                      ? result->target_ber : 1e-12);

    double dj_total = dj->dcd_ps + dj->isi_ps + dj->pj_amplitude_ps
                    + dj->buj_ps + dj->dj_pk_pk_ps;
    double rj_total = dj->rj_rms_ps;

    result->tj_at_ber = dj_total + alpha * rj_total;
    result->rj_pk_pk_ps = alpha * result->rj_rms_ps;
    result->eye_opening_at_ber = 1.0 - result->tj_at_ber / 1000.0;
    if (result->eye_opening_at_ber < 0.0) result->eye_opening_at_ber = 0.0;

    return 0;
}

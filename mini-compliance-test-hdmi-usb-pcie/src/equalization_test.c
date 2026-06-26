/**
 * @file equalization_test.c
 * @brief Equalizer analysis and compliance verification implementation
 *
 * Implements equalization algorithms: CTLE transfer function and
 * application, DFE LMS adaptation, FFE zero-forcing design, and
 * PCIe equalization compliance verification.
 *
 * Knowledge Coverage:
 *   L1 Definitions: CTLE, DFE, FFE configurations
 *   L2 Core Concepts: ISI mitigation, decision feedback
 *   L3 Math Structures: z-transform, Toeplitz matrix, bilinear transform
 *   L5 Algorithms: LMS adaptation (Widrow-Hoff), zero-forcing
 *                 equalizer design, bilinear transform filter
 *   L7 Applications: PCIe equalization preset compliance
 *
 * Reference:
 *   - Proakis & Salehi, "Digital Communications" (2008) Ch. 10
 *   - PCIe Base Spec Rev 5.0 §8.3.3
 *   - Widrow & Hoff (1960), "Adaptive Switching Circuits"
 */

#include "equalization_test.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L1: Definitions — CTLE initialization
 * ========================================================================== */

int eq_ctle_init(
    CTLEConfig *ctle,
    double dc_gain_dB,
    double peaking_gain_dB,
    double bandwidth_Hz,
    uint32_t num_stages)
{
    if (ctle == NULL) return -1;
    if (num_stages == 0 || num_stages > EQ_CTLE_MAX_STAGES) return -2;
    if (bandwidth_Hz <= 0.0) return -3;

    memset(ctle, 0, sizeof(CTLEConfig));

    ctle->num_stages = num_stages;
    ctle->dc_gain_dB = dc_gain_dB;
    ctle->peaking_gain_dB = peaking_gain_dB;
    ctle->bandwidth_Hz = bandwidth_Hz;
    ctle->adaptive = false;

    /* Design poles and zeros per stage.
     *
     * For a single-stage CTLE with peaking:
     *   H(s) = (ω_p1 · (s + ω_z)) / (ω_z · (s + ω_p2))
     *
     * where ω_z = 2π·fz, ω_p2 = 2π·fp2.
     *
     * Peaking gain at high freq = ω_p1/ω_z = 1 + (Rp/Rs) for
     * source-degenerated differential pair.
     *
     * Place zero at ~1/3 of bandwidth, pole at bandwidth for
     * wideband peaking.
     */

    double wp2 = 2.0 * M_PI * bandwidth_Hz;
    double wz_per_stage = wp2 / pow(10.0, peaking_gain_dB / (20.0 * num_stages));

    for (uint32_t i = 0; i < num_stages; i++) {
        ctle->pole_freq[i] = bandwidth_Hz;
        ctle->zero_freq[i] = wz_per_stage / (2.0 * M_PI);
    }

    return 0;
}

/* ==========================================================================
 * L3: Math Structures — CTLE frequency response
 * ========================================================================== */

double eq_ctle_magnitude(const CTLEConfig *ctle, double freq_Hz)
{
    if (ctle == NULL) return 0.0;

    double dc_gain = pow(10.0, ctle->dc_gain_dB / 20.0);
    double mag = dc_gain;
    double omega = 2.0 * M_PI * freq_Hz;

    /* Cascade magnitude of each stage:
     * |H_k(jω)| = (ω_{p,k} / ω_{z,k}) · √(ω² + ω_{z,k}²) / √(ω² + ω_{p,k}²)
     */
    for (uint32_t i = 0; i < ctle->num_stages; i++) {
        double wz = 2.0 * M_PI * ctle->zero_freq[i];
        double wp = 2.0 * M_PI * ctle->pole_freq[i];

        if (wz <= 0.0 || wp <= 0.0) continue;

        double num = sqrt(omega * omega + wz * wz);
        double den = sqrt(omega * omega + wp * wp);
        if (den > 0.0) {
            mag *= (wp / wz) * (num / den);
        }
    }

    return mag;
}

/* ==========================================================================
 * L5: Algorithms — CTLE filter application via bilinear transform
 * ========================================================================== */

int eq_ctle_apply(
    const CTLEConfig *ctle,
    const double *input,
    double *output,
    size_t num_samples,
    double sample_rate_Hz)
{
    if (ctle == NULL || input == NULL || output == NULL) return -1;
    if (num_samples == 0 || sample_rate_Hz <= 0.0) return -2;

    double fs = sample_rate_Hz;
    (void)(1.0 / fs);
    double dc_gain = pow(10.0, ctle->dc_gain_dB / 20.0);

    /* =====================================================================
     * Bilinear Transform:
     *   H(z) = H(s) | s = 2·Fs·(z-1)/(z+1)
     *
     * For a single-pole-zero stage:
     *   H(s) = (wp / wz) · (s + wz) / (s + wp)
     *
     * After bilinear transform:
     *   H(z) = (b0 + b1·z⁻¹) / (1 + a1·z⁻¹)
     *
     * where:
     *   K = 2·Fs
     *   b0 = (wp/wz) · (K + wz) / (K + wp)
     *   b1 = (wp/wz) · (wz - K) / (K + wp)
     *   a1 = (wp - K) / (K + wp)
     */

    /* Copy input to output initially, then apply each stage in cascade */
    if (input != output) {
        memcpy(output, input, num_samples * sizeof(double));
    }

    for (uint32_t stage = 0; stage < ctle->num_stages; stage++) {
        double wz = 2.0 * M_PI * ctle->zero_freq[stage];
        double wp = 2.0 * M_PI * ctle->pole_freq[stage];

        if (wz <= 0.0 || wp <= 0.0) continue;

        double K = 2.0 * fs;
        double Kpw = K + wp;
        double Kwz = K + wz;
        double w2z_K = wz - K;  /* wz - K */
        double w2p_K = wp - K;  /* wp - K */

        double gain_factor = wp / wz;

        /* Bilinear transform coefficients */
        double b0 = gain_factor * Kwz / Kpw;
        double b1 = gain_factor * w2z_K / Kpw;
        double a1 = w2p_K / Kpw;

        /* Apply biquad filter to output buffer */
        double prev_in = 0.0;
        double prev_out = 0.0;

        for (size_t n = 0; n < num_samples; n++) {
            double x = output[n];  /* Current input = previous stage output */
            double y = b0 * x + b1 * prev_in - a1 * prev_out;
            prev_in = x;
            prev_out = y;
            output[n] = y;
        }
    }

    /* Apply DC gain */
    if (dc_gain != 1.0) {
        for (size_t n = 0; n < num_samples; n++) {
            output[n] *= dc_gain;
        }
    }

    return 0;
}

/* ==========================================================================
 * L5: Algorithms — DFE LMS adaptation (Widrow-Hoff)
 * ========================================================================== */

int eq_dfe_adapt_lms(
    DFEConfig *dfe,
    const double *training_input,
    const double *training_symbols,
    size_t num_symbols)
{
    if (dfe == NULL || training_input == NULL || training_symbols == NULL) return -1;
    if (num_symbols < (size_t)dfe->num_taps) return -2;
    if (dfe->step_size <= 0.0 || dfe->step_size > 1.0) {
        dfe->step_size = 0.01;
    }

    uint32_t ntaps = dfe->num_taps;
    if (ntaps > EQ_DFE_MAX_TAPS) ntaps = EQ_DFE_MAX_TAPS;
    if (ntaps == 0) ntaps = 1;

    double mu = dfe->step_size;
    double *taps = dfe->taps;

    /* Initialize taps to zero if not preset */
    bool all_zero = true;
    for (uint32_t i = 0; i < ntaps; i++) {
        if (fabs(taps[i]) > 1e-15) all_zero = false;
    }
    if (all_zero) {
        memset(taps, 0, ntaps * sizeof(double));
    }

    /* History of decisions (ring buffer for efficiency) */
    double *decision_history = (double *)calloc((size_t)ntaps, sizeof(double));
    if (decision_history == NULL) return -3;

    uint32_t max_iter = EQ_LMS_MAX_ITERATIONS;
    double prev_mse = INFINITY;
    dfe->converged = false;

    for (uint32_t iter = 0; iter < max_iter; iter++) {
        double total_error = 0.0;
        memset(decision_history, 0, (size_t)ntaps * sizeof(double));

        for (size_t n = 0; n < num_symbols; n++) {
            double input_sample = training_input[n];

            /* Compute DFE correction */
            double dfe_correction = 0.0;
            for (uint32_t k = 0; k < ntaps; k++) {
                dfe_correction += taps[k] * decision_history[k];
            }

            /* Equalized output */
            double equalized = input_sample - dfe_correction;

            /* Decision (hard slicer) */
            double decision = (equalized >= 0.0) ? +1.0 : -1.0;

            /* Error (using training symbols during training) */
            double error = training_symbols[n] - equalized;

            total_error += error * error;

            /* LMS tap update: taps[k] += mu * error * decision_history[k] */
            for (uint32_t k = 0; k < ntaps; k++) {
                taps[k] += mu * error * decision_history[k];
            }

            /* Shift decision history */
            for (int k_i = (int)ntaps - 1; k_i >= 1; k_i--) {
                decision_history[k_i] = decision_history[k_i - 1];
            }
            decision_history[0] = decision;
        }

        double mse = total_error / (double)num_symbols;

        /* Check convergence */
        if (fabs(prev_mse - mse) < EQ_LMS_CONVERGE_EPS * prev_mse) {
            dfe->converged = true;
            dfe->iterations = iter + 1;
            dfe->final_mse = mse;
            free(decision_history);
            return 0;
        }
        prev_mse = mse;
    }

    dfe->converged = false;
    dfe->iterations = max_iter;
    dfe->final_mse = prev_mse;
    free(decision_history);

    return 0;
}

/* ==========================================================================
 * L5: Algorithms — DFE application
 * ========================================================================== */

int eq_dfe_apply(
    const DFEConfig *dfe,
    const double *input,
    double *output,
    size_t num_samples)
{
    if (dfe == NULL || input == NULL || output == NULL) return -1;
    if (num_samples == 0) return -2;

    uint32_t ntaps = dfe->num_taps;
    if (ntaps > EQ_DFE_MAX_TAPS) ntaps = EQ_DFE_MAX_TAPS;

    double *decision_history = (double *)calloc((size_t)ntaps, sizeof(double));
    if (decision_history == NULL) return -3;

    for (size_t n = 0; n < num_samples; n++) {
        double dfe_correction = 0.0;
        for (uint32_t k = 0; k < ntaps; k++) {
            dfe_correction += dfe->taps[k] * decision_history[k];
        }

        output[n] = input[n] - dfe_correction;

        /* Decision */
        double decision = (output[n] >= 0.0) ? +1.0 : -1.0;

        /* Shift history */
        for (int k_i = (int)ntaps - 1; k_i >= 1; k_i--) {
            decision_history[k_i] = decision_history[k_i - 1];
        }
        decision_history[0] = decision;
    }

    free(decision_history);
    return 0;
}

/* ==========================================================================
 * L5: Algorithms — FFE zero-forcing design
 * ========================================================================== */

/**
 * @brief Solve Toeplitz linear system using Levinson-Durbin recursion.
 *
 * Solves T·x = b where T is a symmetric Toeplitz matrix defined by
 * its first column.
 *
 * @param r       First column of Toeplitz matrix (length n)
 * @param b       Right-hand side vector (length n)
 * @param x       Solution vector (length n)
 * @param n       System dimension
 * @return        0 on success, non-zero if singular
 *
 * Complexity: O(n²)
 * Reference: Levinson (1947), Durbin (1960)
 */
static int levinson_durbin(const double *r, const double *b, double *x, int n)
{
    if (r == NULL || b == NULL || x == NULL || n <= 0) return -1;

    double *backward = (double *)calloc((size_t)n * 2, sizeof(double));
    double *forward  = (double *)calloc((size_t)n * 2, sizeof(double));
    if (backward == NULL || forward == NULL) {
        free(backward); free(forward); return -2;
    }

    /* Initialization */
    double epsilon = r[0];
    if (fabs(epsilon) < 1e-15) {
        free(backward); free(forward); return -3;
    }

    x[0] = b[0] / epsilon;
    backward[n] = 1.0;
    forward[n] = 1.0;

    for (int k = 1; k < n; k++) {
        /* Compute reflection coefficient */
        double lambda = 0.0;
        for (int j = 0; j < k; j++) {
            lambda += r[k - j] * backward[n + j];
        }
        double gamma = -lambda / epsilon;

        /* Update forward and backward prediction filters */
        for (int j = 0; j < k; j++) {
            forward[n + j]  = backward[n + j] + gamma * backward[n + k - 1 - j];
        }
        forward[n + k] = gamma;

        /* Copy forward to backward */
        for (int j = 0; j <= k; j++) {
            backward[n + j] = forward[n + k - j];
        }

        epsilon *= (1.0 - gamma * gamma);
        if (fabs(epsilon) < 1e-15) {
            free(backward); free(forward); return -3;
        }

        /* Update solution */
        double delta = 0.0;
        for (int j = 0; j <= k; j++) {
            delta += forward[n + j] * b[k - j];
        }
        double alpha = (b[k] - delta) / epsilon;

        for (int j = 0; j <= k; j++) {
            x[j] += alpha * backward[n + k - j];
        }
    }

    free(backward);
    free(forward);
    return 0;
}

int eq_ffe_zero_forcing(
    FFEConfig *ffe,
    const PulseResponse *pulse_response,
    int target_cursor)
{
    if (ffe == NULL || pulse_response == NULL || pulse_response->samples == NULL) return -1;
    if (pulse_response->length < 3) return -2;

    size_t pulse_len = pulse_response->length;
    uint32_t ntaps = ffe->num_taps;
    if (ntaps == 0) ntaps = 3;
    if (ntaps > EQ_FFE_MAX_TAPS) ntaps = EQ_FFE_MAX_TAPS;

    /* Build Toeplitz matrix from pulse response autocorrelation.
     *
     * The zero-forcing criterion: h * c = δ[target_cursor]
     * This leads to the normal equations:
     *   R_cc · c = p_target
     *
     * where R_cc is the autocorrelation matrix of the channel
     * pulse response, and p_target is the cross-correlation with
     * the desired impulse at the target cursor position.
     */

    /* Compute autocorrelation of pulse response */
    double *autocorr = (double *)calloc((size_t)ntaps, sizeof(double));
    if (autocorr == NULL) return -3;

    for (uint32_t lag = 0; lag < ntaps; lag++) {
        double sum = 0.0;
        for (size_t i = 0; i < pulse_len - (size_t)lag; i++) {
            sum += pulse_response->samples[i] * pulse_response->samples[i + (size_t)lag];
        }
        autocorr[lag] = sum;
    }

    /* Target: want output = 1 at target_cursor, 0 elsewhere */
    double *target = (double *)calloc((size_t)ntaps, sizeof(double));
    if (target == NULL) { free(autocorr); return -3; }

    /* Find the cursor position in the pulse response */
    int cursor_idx = target_cursor;
    if (cursor_idx < 0) cursor_idx = (int)(pulse_response->cursor_index) % (int)ntaps;
    if (cursor_idx >= (int)ntaps) cursor_idx = (int)ntaps - 1;

    target[cursor_idx] = 1.0;

    /* Solve Toeplitz system for FFE taps */
    int ret = levinson_durbin(autocorr, target, ffe->taps, (int)ntaps);
    if (ret != 0) {
        /* Fall back to simple tap assignment */
        for (uint32_t i = 0; i < ntaps; i++) {
            ffe->taps[i] = (i == (uint32_t)cursor_idx) ? 1.0 : 0.0;
        }
    }

    /* Normalize: ensure main tap = 1.0 */
    double main_tap = fabs(ffe->taps[cursor_idx]);
    if (main_tap > 1e-10) {
        for (uint32_t i = 0; i < ntaps; i++) {
            ffe->taps[i] /= main_tap;
        }
    }

    /* Compute de-emphasis and pre-shoot ratios */
    double post_cursor_sum = 0.0;
    double pre_cursor_sum = 0.0;
    for (uint32_t i = 0; i < ntaps; i++) {
        if ((int)i < cursor_idx) {
            pre_cursor_sum += fabs(ffe->taps[i]);
        } else if ((int)i > cursor_idx) {
            post_cursor_sum += fabs(ffe->taps[i]);
        }
    }

    if (pre_cursor_sum > 0.0) {
        ffe->pre_shoot_dB = 20.0 * log10(pre_cursor_sum);
    }
    if (post_cursor_sum > 0.0) {
        ffe->de_emphasis_dB = -20.0 * log10(post_cursor_sum);
    }

    ffe->precursor_taps = cursor_idx;
    ffe->boost_dB = ffe->de_emphasis_dB + ffe->pre_shoot_dB;

    free(autocorr);
    free(target);

    return 0;
}

/* ==========================================================================
 * L7: Applications — PCIe preset configuration
 * ========================================================================== */

int eq_ffe_pcie_preset(FFEConfig *ffe, int preset)
{
    if (ffe == NULL) return -1;
    if (preset < 0 || preset > 10) return -2;

    memset(ffe, 0, sizeof(FFEConfig));

    /* PCIe Base Spec Rev 5.0 Table 8-6 */
    switch (preset) {
        case 0:  /* P0 — Flat (no equalization) */
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = 0.0;    /* C[-1] pre-cursor */
            ffe->taps[1] = 1.0;    /* C[0]  main cursor */
            ffe->taps[2] = 0.0;    /* C[+1] post-cursor */
            ffe->de_emphasis_dB = 0.0;
            ffe->pre_shoot_dB = 0.0;
            break;

        case 4:  /* P4 — 3.5 dB de-emphasis */
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = 0.0;
            ffe->taps[1] = 1.0;
            ffe->taps[2] = -0.167;
            ffe->de_emphasis_dB = 3.5;
            ffe->pre_shoot_dB = 0.0;
            break;

        case 5:  /* P5 — 1.9 dB de-emphasis */
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = 0.0;
            ffe->taps[1] = 1.0;
            ffe->taps[2] = -0.100;
            ffe->de_emphasis_dB = 1.9;
            ffe->pre_shoot_dB = 0.0;
            break;

        case 6:  /* P6 — 2.5 dB pre-shoot */
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = -0.125;
            ffe->taps[1] = 1.0;
            ffe->taps[2] = 0.0;
            ffe->de_emphasis_dB = 0.0;
            ffe->pre_shoot_dB = 2.5;
            break;

        case 7:  /* P7 — 6.0 dB de-emphasis */
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = 0.0;
            ffe->taps[1] = 1.0;
            ffe->taps[2] = -0.250;
            ffe->de_emphasis_dB = 6.0;
            ffe->pre_shoot_dB = 0.0;
            break;

        case 8:  /* P8 — 3.5 dB de-emphasis + 2.5 dB pre-shoot */
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = -0.125;
            ffe->taps[1] = 1.0;
            ffe->taps[2] = -0.167;
            ffe->de_emphasis_dB = 3.5;
            ffe->pre_shoot_dB = 2.5;
            break;

        case 1:  /* P1 — 3.5 dB de-emphasis (alternate) */
        case 9:  /* P9 — similar to P4 */
        case 10: /* P10 — 3.5 dB de-emphasis */
        case 2:  /* P2 — Flat */
        case 3:  /* P3 — 3.5 dB de-emphasis */
        default:
            ffe->num_taps = 3;
            ffe->precursor_taps = 1;
            ffe->taps[0] = 0.0;
            ffe->taps[1] = 1.0;
            ffe->taps[2] = -0.167;
            ffe->de_emphasis_dB = 3.5;
            ffe->pre_shoot_dB = 0.0;
            break;
    }

    ffe->boost_dB = ffe->de_emphasis_dB + ffe->pre_shoot_dB;
    return 0;
}

/* ==========================================================================
 * Combined equalizer analysis
 * ========================================================================== */

double eq_combined_nyquist_boost(
    const CTLEConfig *ctle,
    const FFEConfig *ffe,
    double bit_rate)
{
    double nyquist = bit_rate * 0.5;
    double total_boost_dB = 0.0;

    if (ctle != NULL) {
        double ctle_mag = eq_ctle_magnitude(ctle, nyquist);
        double ctle_mag_dc = eq_ctle_magnitude(ctle, 0.0);
        if (ctle_mag_dc > 0.0) {
            total_boost_dB += 20.0 * log10(ctle_mag / ctle_mag_dc);
        }
    }

    if (ffe != NULL) {
        total_boost_dB += ffe->boost_dB;
    }

    return total_boost_dB;
}

/* ==========================================================================
 * L7: Applications — Equalized eye prediction
 * ========================================================================== */

int eq_predict_eye_opening(
    const PulseResponse *pulse_response,
    const CTLEConfig *ctle,
    const DFEConfig *dfe,
    const FFEConfig *ffe,
    double *eye_height,
    double *eye_width)
{
    if (pulse_response == NULL || eye_height == NULL || eye_width == NULL) return -1;
    if (pulse_response->samples == NULL || pulse_response->length == 0) return -2;

    size_t N = pulse_response->length;

    /* Combine pulse response with equalizers:
     *   h_eq[n] = h[n] * ffe[n] * ctle_response[n]
     * Then remove DFE-canceled post-cursors. */

    double *h_eq = (double *)calloc(N, sizeof(double));
    if (h_eq == NULL) return -3;

    /* Copy pulse response */
    memcpy(h_eq, pulse_response->samples, N * sizeof(double));

    /* Apply CTLE to pulse response (frequency-domain multiplication
     * equivalent to convolution). Simplified: normalize by CTLE DC gain
     * and boost high-frequency components. */
    if (ctle != NULL) {
        double ctle_dc = eq_ctle_magnitude(ctle, 0.0);
        double bit_rate = 1.0 / pulse_response->sample_period;
        double ctle_nyq = eq_ctle_magnitude(ctle, bit_rate * 0.5);

        /* Simple model: scale narrow pulse components */
        for (size_t i = 0; i < N; i++) {
            /* Closer to main cursor = wider = lower freq = less CTLE boost */
            double dist = (double)i - pulse_response->cursor_index;
            double boost = (fabs(dist) < 3.0) ? 1.0 : (ctle_nyq / ctle_dc);
            if (boost > 10.0) boost = 10.0;  /* Cap unrealistic boost */
            h_eq[i] *= boost;
        }
    }

    /* Convolve with FFE */
    if (ffe != NULL) {
        double *h_temp = (double *)calloc(N, sizeof(double));
        if (h_temp != NULL) {
            memcpy(h_temp, h_eq, N * sizeof(double));
            memset(h_eq, 0, N * sizeof(double));
            uint32_t fftaps = ffe->num_taps;
            int precursor = ffe->precursor_taps;

            for (uint32_t f = 0; f < fftaps; f++) {
                int shift = (int)f - precursor;
                for (size_t i = 0; i < N; i++) {
                    int idx = (int)i + shift;
                    if (idx >= 0 && idx < (int)N) {
                        h_eq[i] += h_temp[idx] * ffe->taps[f];
                    }
                }
            }
            free(h_temp);
        }
    }

    /* Cancel DFE post-cursors */
    if (dfe != NULL) {
        int cursor = (int)pulse_response->cursor_index;
        uint32_t dfe_taps = dfe->num_taps;
        for (uint32_t k = 0; k < dfe_taps; k++) {
            int idx = cursor + (int)k + 1;
            if (idx >= 0 && idx < (int)N) {
                h_eq[idx] = 0.0;  /* DFE cancels this post-cursor */
            }
        }
    }

    /* Estimate eye height from peak-to-peak amplitude of combined response */
    int cursor = (int)pulse_response->cursor_index;
    double main_peak = h_eq[cursor];

    /* Compute ISI from non-cursor samples */
    double isi_sum = 0.0;
    for (size_t i = 0; i < N; i++) {
        if ((int)i != cursor) {
            isi_sum += fabs(h_eq[i]);
        }
    }

    /* Eye height: main peak minus worst-case ISI */
    *eye_height = fabs(main_peak) - isi_sum;
    if (*eye_height < 0.0) *eye_height = 0.0;

    /* Normalize eye height relative to main peak */
    if (fabs(main_peak) > 1e-10) {
        *eye_height /= fabs(main_peak);
    }

    /* Eye width estimate:
     * For NRZ, eye width ≈ 1 - 2·(ISI/peak) at zero crossing */
    if (fabs(main_peak) > 1e-10) {
        *eye_width = 1.0 - isi_sum / fabs(main_peak);
    } else {
        *eye_width = 0.0;
    }
    if (*eye_width < 0.0) *eye_width = 0.0;
    if (*eye_width > 1.0) *eye_width = 1.0;

    free(h_eq);
    return 0;
}

/* ==========================================================================
 * L7: Applications — PCIe equalization compliance verification
 * ========================================================================== */

bool eq_verify_pcie_compliance(
    const EQTestResult *result,
    int gen,
    double eye_height_min,
    double eye_width_min)
{
    if (result == NULL) return false;

    bool eye_height_ok = (result->eye_height_after >= eye_height_min);
    bool eye_width_ok  = (result->eye_width_after >= eye_width_min);
    bool converged_ok  = true;

    /* PCIe Gen 3+ requires EQ convergence */
    if (gen >= 3 && result->type == EQ_TYPE_CTLE_DFE) {
        /* PCIe Base Spec §8.3.3: EQ must converge within 100 ms for Gen 3,
         * 50 ms for Gen 4, 25 ms for Gen 5 */
        uint32_t max_ms = 100;
        if (gen >= 4) max_ms = 50;
        if (gen >= 5) max_ms = 25;
        converged_ok = (result->adaptation_time_ms <= max_ms) && result->compliance_pass;
    }

    return eye_height_ok && eye_width_ok && converged_ok;
}

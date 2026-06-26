/**
 * @file dp_skew_sparam.c
 * @brief Mixed-Mode S-Parameter Analysis Implementation
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2, L3, L5
 *
 * Implements mixed-mode S-parameter transformation, skew extraction
 * from phase/frequency-domain measurements, time-domain conversion,
 * and impedance extraction.
 *
 * Core theory: Bockelman & Eisenstadt (1995) mixed-mode S-parameter
 * transformation for differential circuits.
 */

#include "dp_skew_defs.h"
#include "dp_skew_sparam.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* External functions */
extern int dp_linear_regression(const double *x, const double *y, size_t n,
                                 double *slope, double *intercept);
extern int dp_phase_unwrap(const double *phase_rad, size_t n,
                            double *unwrapped_rad);
extern int dp_fft_radix2(double complex *data, size_t n, int inverse);
extern int dp_apply_window(double *data, size_t n, dp_window_type_t window,
                            double param);

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L3 ? Mixed-Mode S-Parameter Transformation
 * =========================================================================
 *
 * Converts standard 4-port single-ended S-parameters to mixed-mode
 * representation using the transformation:
 *
 *   S_mm = M ? S_std ? M??
 *
 * The mixed-mode transformation matrix M is:
 *
 *        Port 1              Port 2
 *   M = 1/?2 [ 1  -1   0   0 ]  ? Differential port 1
 *            [ 0   0   1  -1 ]  ? Differential port 2
 *            [ 1   1   0   0 ]  ? Common port 1
 *            [ 0   0   1   1 ]  ? Common port 2
 *
 * Port numbering convention:
 *   SE Port 1 = P1, SE Port 2 = N1, SE Port 3 = P2, SE Port 4 = N2
 *   MM Port 1 = Diff1, MM Port 2 = Diff2, MM Port 3 = Comm1, MM Port 4 = Comm2
 *
 * @theorem Mixed-mode S-parameters relate differential/common stimulus/response:
 *   [b_d1]   [SDD11  SDD12  SDC11  SDC12] [a_d1]
 *   [b_d2] = [SDD21  SDD22  SDC21  SDC22] [a_d2]
 *   [b_c1]   [SCD11  SCD12  SCC11  SCC12] [a_c1]
 *   [b_c2]   [SCD21  SCD22  SCC21  SCC22] [a_c2]
 */
void dp_sparam_se_to_mixed_mode(const double complex se_sparam[16],
                                 double complex mm_sparam[16])
{
    /* M ? S_std ? transform rows */
    double complex Ms[16];

    /* Phase constant */
    const double inv_sqrt2 = 1.0 / M_SQRT2;

    /* Row-by-row computation: Ms = M * S_std
     * Ms[0][j] = inv_sqrt2 * (S[0][j] - S[1][j])
     * Ms[1][j] = inv_sqrt2 * (S[2][j] - S[3][j])
     * Ms[2][j] = inv_sqrt2 * (S[0][j] + S[1][j])
     * Ms[3][j] = inv_sqrt2 * (S[2][j] + S[3][j])
     */
    for (int j = 0; j < 4; j++) {
        Ms[0 * 4 + j] = inv_sqrt2 * (se_sparam[0 * 4 + j] - se_sparam[1 * 4 + j]);
        Ms[1 * 4 + j] = inv_sqrt2 * (se_sparam[2 * 4 + j] - se_sparam[3 * 4 + j]);
        Ms[2 * 4 + j] = inv_sqrt2 * (se_sparam[0 * 4 + j] + se_sparam[1 * 4 + j]);
        Ms[3 * 4 + j] = inv_sqrt2 * (se_sparam[2 * 4 + j] + se_sparam[3 * 4 + j]);
    }

    /* S_mm = Ms * M?? where M?? = M^T (since M is orthogonal up to scaling)
     * M?? = 1/?2 * [ 1  0  1  0 ]
     *                [-1  0  1  0 ]
     *                [ 0  1  0  1 ]
     *                [ 0 -1  0  1 ]
     *
     * S_mm[i][0] = inv_sqrt2 * (Ms[i][0] - Ms[i][1])
     * S_mm[i][1] = inv_sqrt2 * (Ms[i][2] - Ms[i][3])
     * S_mm[i][2] = inv_sqrt2 * (Ms[i][0] + Ms[i][1])
     * S_mm[i][3] = inv_sqrt2 * (Ms[i][2] + Ms[i][3])
     */
    for (int i = 0; i < 4; i++) {
        mm_sparam[i * 4 + 0] = inv_sqrt2 * (Ms[i * 4 + 0] - Ms[i * 4 + 1]);
        mm_sparam[i * 4 + 1] = inv_sqrt2 * (Ms[i * 4 + 2] - Ms[i * 4 + 3]);
        mm_sparam[i * 4 + 2] = inv_sqrt2 * (Ms[i * 4 + 0] + Ms[i * 4 + 1]);
        mm_sparam[i * 4 + 3] = inv_sqrt2 * (Ms[i * 4 + 2] + Ms[i * 4 + 3]);
    }
}

/* =========================================================================
 * L5 ? Compute SCD21 (Mode Conversion) in dB
 * =========================================================================
 *
 * SCD21 = differential stimulus at port 1 ? common response at port 2.
 * This measures how much differential signal is converted to common mode,
 * which is directly related to intra-pair skew and asymmetry.
 *
 * |SCD21|(dB) = 20 ? log10(|SCD21|)
 */
double dp_sparam_scd21_db(const double complex mm_sparam[16], double freq_ghz)
{
    (void)freq_ghz; /* Available for frequency-dependent processing */
    double complex scd21 = mm_sparam[2 * 4 + 1]; /* row 2 (common), col 1 (diff2) */
    double mag = cabs(scd21);
    if (mag <= 0.0) return -200.0;
    return 20.0 * log10(mag);
}

/* =========================================================================
 * L5 ? Extract Skew from SDD21 Phase
 * =========================================================================
 *
 * The phase of SDD21 for a differential pair with intra-pair skew ?:
 *
 *   ?(f) = -2??f??_avg - ??f??_skew + ?_0
 *
 * where ?_avg is the average propagation delay and ?_skew is the
 * difference in delay between P and N paths.
 *
 * The group delay ?_g = -1/(2?) ? d?/df = ?_avg + ?_skew/2.
 *
 * By computing ?_avg from the slope of the unwrapped phase, and comparing
 * with the expected delay from physical length, we can estimate ?_skew.
 *
 * Alternative: The phase deviation from perfectly linear phase (after
 * removing average group delay) reveals ?_skew as a sinusoidal-like
 * residual whose amplitude relates to skew magnitude.
 */
int dp_sparam_extract_skew_from_phase(const dp_sparam_matrix_t *sparam,
                                       dp_skew_result_t *result)
{
    if (!sparam || !result || sparam->num_freq_points < 4) return -1;

    size_t n = sparam->num_freq_points;

    /* Extract SDD21 phase at each frequency */
    double *phase = (double *)malloc(n * sizeof(double));
    double *freq = (double *)malloc(n * sizeof(double));
    double *unwrapped = (double *)malloc(n * sizeof(double));
    if (!phase || !freq || !unwrapped) {
        free(phase); free(freq); free(unwrapped);
        return -1;
    }

    for (size_t i = 0; i < n; i++) {
        double complex sdd21 = sparam->data[i].s_dd;
        phase[i] = carg(sdd21);
        freq[i] = sparam->freq_ghz[i];
    }

    /* Unwrap phase */
    dp_phase_unwrap(phase, n, unwrapped);

    /* Linear regression: ?(f) = -2???_g ? f + ?_0
     * So slope = -2???_g ? ?_g = -slope / (2?)
     */
    double slope, intercept;
    if (dp_linear_regression(freq, unwrapped, n, &slope, &intercept) < 0) {
        free(phase); free(freq); free(unwrapped);
        return -1;
    }

    double tau_g_ns = -slope / (2.0 * M_PI);
    double tau_g_ps = tau_g_ns * 1000.0;

    /* Compute residual phase (deviation from linear) */
    double residual_rms = 0.0;
    double max_residual = 0.0;
    for (size_t i = 0; i < n; i++) {
        double linear_phase = slope * freq[i] + intercept;
        double residual = unwrapped[i] - linear_phase;
        residual_rms += residual * residual;
        if (fabs(residual) > max_residual) max_residual = fabs(residual);
    }
    residual_rms = sqrt(residual_rms / n);

    /* Estimate skew from residual:
     * For small skew, the phase residual has amplitude ~??f_c??_skew
     * at the center frequency.
     *
     * ?_skew ? max_residual / (? ? f_center)
     */
    double f_center = (sparam->f_start_ghz + sparam->f_stop_ghz) / 2.0;
    double skew_est_ps = (max_residual / (M_PI * f_center)) * 1000.0;

    result->skew_ps = skew_est_ps;
    result->skew_type = DP_SKEW_INTRA_PAIR;
    result->measurement_method = "VNA SDD21 phase residual";
    result->velocity_factor = DP_VEL_FR4;
    result->skew_delay_mm = skew_est_ps * DP_C_LIGHT * DP_VEL_FR4 * 1e-12 * 1e3;

    double ui_ps = 1000.0 / (sparam->f_stop_ghz * 2.0);
    result->skew_percent_ui = (skew_est_ps / ui_ps) * 100.0;
    result->confidence_95pct = residual_rms / (M_PI * f_center) * 1000.0;
    result->measurement_count = (int)n;

    free(phase); free(freq); free(unwrapped);
    return 0;
}

/* =========================================================================
 * L5 ? Compute Group Delay from SDD21
 * =========================================================================
 *
 * Group delay ?_g(f) = -1/(2?) ? d(?SDD21)/df
 *
 * Uses central difference:
 *   d?/df ? (?(f+?f) - ?(f-?f)) / (2??f)
 */
int dp_sparam_group_delay(const dp_sparam_matrix_t *sparam,
                           double *group_delay)
{
    if (!sparam || !group_delay || sparam->num_freq_points < 3) return -1;

    size_t n = sparam->num_freq_points;

    double *phase = (double *)malloc(n * sizeof(double));
    double *unwrapped = (double *)malloc(n * sizeof(double));
    if (!phase || !unwrapped) {
        free(phase); free(unwrapped);
        return -1;
    }

    for (size_t i = 0; i < n; i++) {
        phase[i] = carg(sparam->data[i].s_dd);
    }
    dp_phase_unwrap(phase, n, unwrapped);

    /* First point: forward difference */
    double df = sparam->freq_ghz[1] - sparam->freq_ghz[0];
    group_delay[0] = -(unwrapped[1] - unwrapped[0]) / (2.0 * M_PI * df) * (-1.0);

    /* Interior: central difference */
    for (size_t i = 1; i < n - 1; i++) {
        double df2 = sparam->freq_ghz[i + 1] - sparam->freq_ghz[i - 1];
        group_delay[i] = -(unwrapped[i + 1] - unwrapped[i - 1])
                        / (2.0 * M_PI * df2);
    }

    /* Last point: backward difference */
    double df_last = sparam->freq_ghz[n - 1] - sparam->freq_ghz[n - 2];
    group_delay[n - 1] = -(unwrapped[n - 1] - unwrapped[n - 2])
                         / (2.0 * M_PI * df_last);

    /* Convert ns ? ps */
    for (size_t i = 0; i < n; i++) {
        group_delay[i] *= 1000.0;
    }

    free(phase); free(unwrapped);
    return 0;
}

/* =========================================================================
 * L5 ? Compute Insertion Loss (SDD21) in dB
 * =========================================================================
 *
 * IL(f) = -20 ? log10(|SDD21(f)|)
 */
int dp_sparam_insertion_loss(const dp_sparam_matrix_t *sparam, double *il_db)
{
    if (!sparam || !il_db || sparam->num_freq_points == 0) return -1;

    for (size_t i = 0; i < sparam->num_freq_points; i++) {
        double mag = cabs(sparam->data[i].s_dd);
        if (mag <= 1e-15) {
            il_db[i] = 200.0; /* Very large loss */
        } else {
            il_db[i] = -20.0 * log10(mag);
        }
    }
    return 0;
}

/* =========================================================================
 * L5 ? Compute Return Loss (SDD11) in dB
 * =========================================================================
 *
 * RL(f) = -20 ? log10(|SDD11(f)|)
 */
int dp_sparam_return_loss(const dp_sparam_matrix_t *sparam, double *rl_db)
{
    if (!sparam || !rl_db || sparam->num_freq_points == 0) return -1;

    for (size_t i = 0; i < sparam->num_freq_points; i++) {
        double complex sdd11 = sparam->data[i].s_dd;
        /* SDD11 is at position (0,0) in mixed-mode ? first row, first col */
        double mag = cabs(sdd11);
        if (mag <= 1e-15) {
            rl_db[i] = 200.0;
        } else {
            rl_db[i] = -20.0 * log10(mag);
        }
    }
    return 0;
}

/* =========================================================================
 * L5 ? Apply Frequency-Domain Window
 * =========================================================================
 *
 * Applies window to each mixed-mode S-parameter trace to reduce
 * Gibbs ringing in time-domain conversion.
 */
int dp_sparam_apply_window(dp_sparam_matrix_t *sparam,
                            dp_window_type_t window_type, double param)
{
    if (!sparam || sparam->num_freq_points == 0) return -1;

    size_t n = sparam->num_freq_points;

    /* Extract real parts of SDD21, apply window, recombine */
    double *mag = (double *)malloc(n * sizeof(double));
    if (!mag) return -1;

    for (size_t i = 0; i < n; i++) {
        mag[i] = cabs(sparam->data[i].s_dd);
    }

    dp_apply_window(mag, n, window_type, param);

    /* Scale back ? preserve phase */
    for (size_t i = 0; i < n; i++) {
        double old_mag = cabs(sparam->data[i].s_dd);
        if (old_mag > 1e-15) {
            double scale = mag[i] / old_mag;
            sparam->data[i].s_dd *= scale;
            sparam->data[i].s_cc *= scale;
            sparam->data[i].s_cd *= scale;
            sparam->data[i].s_dc *= scale;
        }
    }

    free(mag);
    return 0;
}

/* =========================================================================
 * L5 ? Convert S-Parameters to Time Domain
 * =========================================================================
 *
 * Uses IFFT to convert frequency-domain SDD21 to a time-domain
 * impulse response. Enforces Hermitian symmetry for real-valued output.
 *
 * The time-domain step response can be obtained by integrating the
 * impulse response.
 *
 * dt = 1 / (2 ? f_max) (Nyquist sampling in time domain)
 * T_max = 1 / ?f (period corresponding to frequency resolution)
 */
int dp_sparam_to_timedomain(const dp_sparam_matrix_t *sparam,
                             double *td_response, size_t td_len,
                             double *dt_ps)
{
    if (!sparam || !td_response || td_len == 0 || !dt_ps) return -1;

    /* Check if td_len is power of 2 */
    if ((td_len & (td_len - 1)) != 0) return -1;

    size_t n = sparam->num_freq_points;
    if (n * 2 > td_len) return -1; /* Need enough FFT bins */

    double complex *freq_data = (double complex *)
        calloc(td_len, sizeof(double complex));
    if (!freq_data) return -1;

    /* Place SDD21 in positive frequencies (first n bins)
     * Negative frequencies are conjugate symmetric:
     * X[N-k] = conj(X[k])
     */
    for (size_t i = 0; i < n && i < td_len / 2; i++) {
        freq_data[i] = sparam->data[i].s_dd;
        /* Conjugate at mirror position */
        if (i > 0) {
            freq_data[td_len - i] = conj(sparam->data[i].s_dd);
        }
    }
    /* DC component must be real */
    freq_data[0] = creal(freq_data[0]);

    /* Inverse FFT to time domain */
    dp_fft_radix2(freq_data, td_len, 1);

    /* Extract real part */
    for (size_t i = 0; i < td_len; i++) {
        td_response[i] = creal(freq_data[i]);
    }

    /* Time step */
    double f_max = sparam->f_stop_ghz;
    *dt_ps = 1.0 / (2.0 * f_max) * 1000.0; /* ps */

    free(freq_data);
    return 0;
}

/* =========================================================================
 * L5 ? Estimate Skew from Mode Conversion Null
 * =========================================================================
 *
 * For a differential pair with intra-pair skew ?, the mode conversion
 * (SCD21) magnitude exhibits nulls at frequencies:
 *
 *   f_null[n] = n / (2??)  for n = 1, 2, 3, ...
 *
 * The first null (n=1) gives: ? = 1 / (2 ? f_null1)
 *
 * This provides a frequency-domain method for skew measurement that
 * is complementary to time-domain methods like TDR.
 *
 * @theorem Skew-Mode Conversion Relation:
 *   A differential pair with intra-pair skew ? can be modeled as two
 *   transmission lines in parallel with delay difference ?. The transfer
 *   function for mode conversion is:
 *   H_cd(f) = (1/2) ? [e^(-j2?f??_p) - e^(-j2?f??_n)]
 *           = e^(-j2?f??_avg) ? j ? sin(??f??)
 *   |H_cd(f)| = |sin(??f??)|
 *   Nulls occur when ??f?? = n?? ? f = n/? for integer n.
 */
int dp_sparam_skew_from_mode_conversion(const dp_sparam_matrix_t *sparam,
                                         dp_skew_result_t *result)
{
    if (!sparam || !result || sparam->num_freq_points < 4) return -1;

    size_t n = sparam->num_freq_points;

    /* Compute SCD21 magnitude vs frequency and find first null */
    double min_mag = 1e100;
    double f_min_mag = 0.0;
    int null_found = 0;

    /* Search for local minimum that could be the first null */
    for (size_t i = 1; i < n - 1; i++) {
        double mag_prev = cabs(sparam->data[i - 1].s_cd);
        double mag_curr = cabs(sparam->data[i].s_cd);
        double mag_next = cabs(sparam->data[i + 1].s_cd);

        /* Local minimum: both neighbors are higher */
        if (mag_curr <= mag_prev && mag_curr <= mag_next && mag_curr < 0.5) {
            if (sparam->freq_ghz[i] > 0.01 && mag_curr < min_mag) {
                min_mag = mag_curr;
                f_min_mag = sparam->freq_ghz[i];
                null_found = 1;
            }
        }
    }

    if (!null_found) {
        /* No clear null ? mode conversion is very small or large */
        return -1;
    }

    /* ? = 1 / (2 ? f_null)  in GHz ? convert to ps */
    double tau_ns = 1.0 / (2.0 * f_min_mag);
    double tau_ps = tau_ns * 1000.0;

    result->skew_ps = tau_ps;
    result->skew_type = DP_SKEW_MODE_CONV;
    result->measurement_method = "VNA SCD21 null frequency";
    result->velocity_factor = DP_VEL_FR4;
    result->skew_delay_mm = tau_ps * DP_C_LIGHT * DP_VEL_FR4 * 1e-12 * 1e3;

    double ui_ps = 1000.0 / (sparam->f_stop_ghz * 2.0);
    result->skew_percent_ui = (tau_ps / ui_ps) * 100.0;
    result->confidence_95pct = (sparam->freq_ghz[1] - sparam->freq_ghz[0])
                               / (2.0 * f_min_mag * f_min_mag) * 1000.0;
    result->measurement_count = (int)n;

    return 0;
}

/* =========================================================================
 * L5 ? De-embed Fixture Delay
 * =========================================================================
 *
 * Removes the phase rotation caused by cables and fixturing:
 * S_deembedded = S_measured ? exp(j?2??f??_fixture)
 *
 * Each S-parameter element gets de-embedded by multiplying by
 * a frequency-dependent phase factor.
 *
 * The phase correction is:
 *   ??(f) = 2? ? f ? ?_fixture
 *
 * For a 2-port measurement, the cable delay ? must be removed from
 * both the reflection (S11, S22) and transmission (S21, S12) terms.
 */
int dp_sparam_deembed_fixture(dp_sparam_matrix_t *sparam,
                               double fixture_delay_ps)
{
    if (!sparam || sparam->num_freq_points == 0) return -1;
    if (fixture_delay_ps <= 0.0) return 0;

    double tau_ns = fixture_delay_ps / 1000.0;

    for (size_t i = 0; i < sparam->num_freq_points; i++) {
        double f = sparam->freq_ghz[i];
        /* Phase = 2??f?? (positive = advance phase) */
        double phase_rad = 2.0 * M_PI * f * tau_ns;
        double complex phase_factor = cos(phase_rad) + I * sin(phase_rad);

        /* De-embed: multiply by exp(+j?2??f??) to remove delay */
        sparam->data[i].s_dd *= phase_factor;
        sparam->data[i].s_cc *= phase_factor;
        sparam->data[i].s_cd *= phase_factor;
        sparam->data[i].s_dc *= phase_factor;
    }

    sparam->cable_delay_ps = 0.0;
    sparam->is_deembedded = true;

    return 0;
}

/* =========================================================================
 * L5 ? Extract Differential Characteristic Impedance
 * =========================================================================
 *
 * From the mixed-mode reflection coefficient SDD11:
 *
 *   Z_diff = Z_0 ? (1 + SDD11) / (1 - SDD11)
 *
 * This is evaluated at the lowest measured frequency for best accuracy
 * (since SDD11 is most accurate at low frequencies where the
 * calibration is best and fixture effects are minimal).
 */
int dp_sparam_extract_z_diff(const dp_sparam_matrix_t *sparam,
                              double *z_diff_out)
{
    if (!sparam || !z_diff_out || sparam->num_freq_points == 0) return -1;

    /* Use the lowest frequency point for best impedance extraction */
    double complex sdd11_low = sparam->data[0].s_dd;
    double re = creal(sdd11_low);
    double im = cimag(sdd11_low);

    /* Z_diff = Z_0 ? (1 + SDD11) / (1 - SDD11)
     * Use magnitude-based approximation for simplicity,
     * or handle complex properly: */
    double re_num = 1.0 + re;
    double im_num = im;
    double re_den = 1.0 - re;
    double im_den = -im;

    double num_mag = sqrt(re_num * re_num + im_num * im_num);
    double den_mag = sqrt(re_den * re_den + im_den * im_den);

    if (den_mag < 1e-15) {
        *z_diff_out = 1e6;
        return -1;
    }

    *z_diff_out = sparam->z0_diff * num_mag / den_mag;

    return 0;
}

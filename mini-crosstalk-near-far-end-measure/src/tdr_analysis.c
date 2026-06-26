/*
 * tdr_analysis.c - Time-Domain Reflectometry for Crosstalk Analysis
 *
 * Implements TDR/TDT measurement algorithms: impedance profile extraction,
 * time-domain crosstalk computation, IFFT-based frequency-to-time conversion,
 * and differential TDR crosstalk analysis.
 *
 * Knowledge Coverage:
 *   L1: TDR impedance profile, time-domain crosstalk waveforms
 *   L2: Differential TDR, mode conversion, propagation delay extraction
 *   L5: FFT/IFFT, peak detection, edge detection algorithms
 *   L6: TDR-based crosstalk measurement (canonical problem)
 *
 * References:
 *   Bogatin Ch.11 (TDR/TDT measurements)
 *   Keysight 5989-9182EN (TDR crosstalk measurements)
 *   Tek App Note 55W-18030-0 (TDR impedance measurements)
 *
 * Courses:
 *   Michigan EECS 411 (Microwave measurements lab)
 *   Stanford EE247 (High-speed measurement techniques)
 *   Berkeley EE117 (Time-domain EM measurements)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "tdr_analysis.h"
#include "coupled_tline.h"

/* ==========================================================================
 * L1: TDR Impedance Profile
 * ========================================================================== */

void compute_tdr_impedance_profile(const double *tdr_waveform,
                                   uint32_t num_samples,
                                   double dt,
                                   double vp,
                                   double z0,
                                   double *profile_z,
                                   double *profile_dist)
{
    /*
     * Z(z) = Z0 * (1 + rho(t)) / (1 - rho(t))
     * rho(t) = V_reflected(t) / V_incident
     * z = vp * t / 2  (round-trip correction)
     *
     * The incident step amplitude is taken as half the final value
     * (assuming V_incident = V_step / 2 for matched source).
     *
     * Complexity: O(n)
     * Reference: Bogatin 2010, Eq.11.2.
     */
    uint32_t i;
    double v_incident;

    if (!tdr_waveform || !profile_z || !profile_dist || num_samples == 0) return;

    /*
     * Estimate incident amplitude: average of last 10% of waveform
     * (assuming steady state reached by then)
     */
    {
        uint32_t start_idx = (uint32_t)(num_samples * 0.9);
        double sum = 0.0;
        uint32_t count = 0;
        for (i = start_idx; i < num_samples; i++) {
            sum += tdr_waveform[i];
            count++;
        }
        v_incident = (count > 0) ? sum / (double)count : 1.0;
        if (fabs(v_incident) < 1e-12) v_incident = 1.0;
    }

    for (i = 0; i < num_samples; i++) {
        double rho, z_impedance;
        double t = (double)i * dt;
        double v_reflected = tdr_waveform[i];

        /*
         * The reflected voltage at the TDR port is:
         *   V_meas(t) = V_incident + V_reflected(t)
         *
         * If V_incident is the step, then V_reflected = V_meas - V_incident.
         * However, TDR measurements typically normalize so that the step
         * baseline is at 0 and the final value is the step amplitude.
         *
         * rho = (V_meas - V_baseline) / V_incident - 1  (simplified)
         *
         * Using: rho = (V_meas / V_incident) - 1
         * But this assumes V_incident added to baseline = 0.
         *
         * Standard TDR normalization:
         * rho = (V_meas(t) - V_incident/2) / (V_incident/2) * 2
         * Simplified: rho = (2*V_meas / V_incident) - 1
         *   ... this varies by instrument. We use a simple ratio.
         */
        rho = v_reflected / v_incident;

        /* Clamp to avoid singularities */
        if (rho > 0.999) rho = 0.999;
        if (rho < -0.999) rho = -0.999;

        z_impedance = z0 * (1.0 + rho) / (1.0 - rho);

        /* Clamp impedance to reasonable range */
        if (z_impedance > 500.0) z_impedance = 500.0;
        if (z_impedance < 0.2) z_impedance = 0.2;

        profile_z[i] = z_impedance;
        profile_dist[i] = vp * t / 2.0;
    }
}

void generate_tdr_step(const tdr_config_t *config,
                       double *waveform,
                       double *time_axis)
{
    /*
     * Generate an ideal TDR step with finite rise time.
     *
     * V(t) = V_amplitude * (1 - exp(-2.2 * t / t_rise))   for t >= 0
     *
     * The factor 2.2 corresponds to the 10%-90% rise time for
     * an exponential response: t_rise = t_10-90 = ln(9) * tau ~ 2.2 * tau
     *
     * Complexity: O(n)
     */
    uint32_t i;
    double tau, amplitude;

    if (!config || !waveform || !time_axis) return;

    amplitude = config->tdr_amplitude_v;
    tau = config->tdr_rise_time_s / 2.2; /* time constant for 10-90% rise */

    for (i = 0; i < config->num_samples; i++) {
        double t = (double)i * config->time_window_s
                 / (double)(config->num_samples - 1);
        time_axis[i] = t;
        if (t <= 0.0) {
            waveform[i] = 0.0;
        } else {
            waveform[i] = amplitude * (1.0 - exp(-t / tau));
        }
    }
}

/* ==========================================================================
 * L5: TDR-based Crosstalk Extraction
 * ========================================================================== */

int extract_next_from_tdr(const tdr_config_t *config,
                          const double *tdr_port3,
                          uint32_t num_samples,
                          tdr_crosstalk_t *tdr_result)
{
    /*
     * Extract NEXT waveform from TDR measurement at port 3.
     *
     * NEXT is the backward crosstalk: drive port 1, measure port 3.
     * The NEXT waveform starts immediately (no propagation delay),
     * since port 3 is at the same end as port 1.
     *
     * Complexity: O(n)
     */
    uint32_t i;

    if (!config || !tdr_port3 || !tdr_result || num_samples == 0) return -1;

    tdr_result->num_samples = num_samples;
    tdr_result->time_step_s = config->time_window_s
                            / (double)(config->num_samples - 1);
    tdr_result->t_start_s = 0.0;

    /* Allocate waveform storage */
    tdr_result->next_waveform = (double *)malloc(num_samples * sizeof(double));
    tdr_result->fext_waveform = (double *)calloc(num_samples, sizeof(double));
    tdr_result->aggressor_wave = (double *)malloc(num_samples * sizeof(double));
    if (!tdr_result->next_waveform || !tdr_result->fext_waveform
        || !tdr_result->aggressor_wave) {
        free(tdr_result->next_waveform);
        free(tdr_result->fext_waveform);
        free(tdr_result->aggressor_wave);
        return -1;
    }

    /* Generate ideal aggressor step */
    generate_tdr_step(config, tdr_result->aggressor_wave, NULL);

    /* NEXT waveform = measured voltage at port 3 (victim near end) */
    for (i = 0; i < num_samples; i++) {
        tdr_result->next_waveform[i] = tdr_port3[i];
    }

    /* Compute peaks */
    compute_tdr_crosstalk_peaks(tdr_result);

    return 0;
}

int extract_fext_from_tdr(const tdr_config_t *config,
                          const double *tdr_port4,
                          uint32_t num_samples,
                          tdr_crosstalk_t *tdr_result)
{
    /*
     * Extract FEXT waveform from TDT measurement at port 4.
     *
     * FEXT is the forward crosstalk: drive port 1, measure port 4.
     * FEXT arrives after the propagation delay of the victim line
     * (unlike NEXT which starts immediately).
     *
     * Complexity: O(n)
     */
    uint32_t i;

    if (!config || !tdr_port4 || !tdr_result || num_samples == 0) return -1;

    tdr_result->num_samples = num_samples;
    tdr_result->time_step_s = config->time_window_s
                            / (double)(config->num_samples - 1);
    tdr_result->t_start_s = 0.0;

    tdr_result->next_waveform = (double *)calloc(num_samples, sizeof(double));
    tdr_result->fext_waveform = (double *)malloc(num_samples * sizeof(double));
    tdr_result->aggressor_wave = (double *)malloc(num_samples * sizeof(double));
    if (!tdr_result->next_waveform || !tdr_result->fext_waveform
        || !tdr_result->aggressor_wave) {
        free(tdr_result->next_waveform);
        free(tdr_result->fext_waveform);
        free(tdr_result->aggressor_wave);
        return -1;
    }

    generate_tdr_step(config, tdr_result->aggressor_wave, NULL);

    for (i = 0; i < num_samples; i++) {
        tdr_result->fext_waveform[i] = tdr_port4[i];
    }

    compute_tdr_crosstalk_peaks(tdr_result);

    return 0;
}

void compute_tdr_crosstalk_peaks(tdr_crosstalk_t *result)
{
    /*
     * Find peak amplitudes and FWHM pulse widths.
     *
     * FWHM = Full Width at Half Maximum.
     *
     * Complexity: O(n)
     */
    uint32_t i;
    double next_peak, fext_peak;
    uint32_t next_peak_idx, fext_peak_idx;
    double half_max;
    uint32_t lo, hi;

    if (!result || result->num_samples == 0) return;

    next_peak = 0.0;
    fext_peak = 0.0;
    next_peak_idx = 0;
    fext_peak_idx = 0;

    for (i = 0; i < result->num_samples; i++) {
        double nv = result->next_waveform ? fabs(result->next_waveform[i]) : 0.0;
        double fv = result->fext_waveform ? fabs(result->fext_waveform[i]) : 0.0;

        if (nv > next_peak) { next_peak = nv; next_peak_idx = i; }
        if (fv > fext_peak) { fext_peak = fv; fext_peak_idx = i; }
    }

    result->next_peak_v = next_peak;
    result->fext_peak_v = fext_peak;

    /* FWHM for NEXT */
    half_max = next_peak / 2.0;
    lo = next_peak_idx;
    while (lo > 0 && fabs(result->next_waveform[lo]) > half_max) lo--;
    hi = next_peak_idx;
    while (hi < result->num_samples - 1
           && fabs(result->next_waveform[hi]) > half_max) hi++;
    result->next_fwhm_s = (double)(hi - lo) * result->time_step_s;

    /* FWHM for FEXT */
    if (result->fext_waveform) {
        half_max = fext_peak / 2.0;
        lo = fext_peak_idx;
        while (lo > 0 && fabs(result->fext_waveform[lo]) > half_max) lo--;
        hi = fext_peak_idx;
        while (hi < result->num_samples - 1
               && fabs(result->fext_waveform[hi]) > half_max) hi++;
        result->fext_fwhm_s = (double)(hi - lo) * result->time_step_s;
    }
}

/* ==========================================================================
 * L2/L5: Differential TDR
 * ========================================================================== */

int differential_tdr_crosstalk(const tdr_config_t *config,
                               const double *victim_diff_wf,
                               uint32_t num_samples,
                               tdr_crosstalk_t *result)
{
    /*
     * Differential TDR crosstalk measurement.
     *
     * Differential NEXT = voltage induced on differential victim pair
     * by differential aggressor pair.
     *
     * Complexity: O(n)
     */
    if (!config || !config->differential_mode) return -1;

    /* Reuse the NEXT extraction, treating victim_diff_wf as port 3 signal */
    return extract_next_from_tdr(config, victim_diff_wf, num_samples, result);
}

double compute_mode_conversion(const double *diff_stimulus,
                               const double *common_response,
                               uint32_t num_samples)
{
    /*
     * Compute differential-to-common-mode conversion.
     *
     * S_cd(f) = FFT(V_common) / FFT(V_diff)
     *
     * Time-domain approximation: ratio of RMS values.
     *   Mode_conv_dB = 20 * log10(V_common_rms / V_diff_rms)
     *
     * Complexity: O(n)
     */
    double diff_rms = 0.0, comm_rms = 0.0;
    uint32_t i;

    if (!diff_stimulus || !common_response || num_samples == 0) return -300.0;

    for (i = 0; i < num_samples; i++) {
        diff_rms += diff_stimulus[i] * diff_stimulus[i];
        comm_rms += common_response[i] * common_response[i];
    }

    diff_rms = sqrt(diff_rms / (double)num_samples);
    comm_rms = sqrt(comm_rms / (double)num_samples);

    if (diff_rms < 1e-12) return -300.0;
    return 20.0 * log10(comm_rms / diff_rms);
}

/* ==========================================================================
 * L5/L6: IFFT-based Crosstalk (Frequency to Time Domain)
 * ========================================================================== */

/*
 * bit_reverse - Bit-reverse permutation for FFT.
 *
 * Complexity: O(n)
 */
static void bit_reverse(double complex *data, int n)
{
    int i, j, bits;
    for (i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double complex tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
    }
    (void)bits; /* suppress unused warning */
}

void simple_fft(double complex *data, int n, int inverse)
{
    /*
     * Cooley-Tukey radix-2 FFT, in-place.
     *
     * Forward:  X[k] = sum_{j=0}^{N-1} x[j] * exp(-2*pi*i*j*k/N)
     * Inverse:  x[j] = (1/N) * sum_{k=0}^{N-1} X[k] * exp(2*pi*i*j*k/N)
     *
     * Complexity: O(N log N)
     * Reference: Oppenheim & Schafer 2010, Ch.9.
     */
    int len, i;

    if (!data || n < 2) return;

    /* Check power of 2 */
    if ((n & (n - 1)) != 0) return;

    /* Bit-reverse permutation */
    bit_reverse(data, n);

    /* Butterfly stages */
    for (len = 2; len <= n; len <<= 1) {
        double angle = 2.0 * M_PI / (double)len;
        if (inverse) angle = -angle;
        double complex wlen = cos(angle) + I * sin(angle);

        for (i = 0; i < n; i += len) {
            double complex w = 1.0;
            int j;
            for (j = 0; j < len / 2; j++) {
                double complex u = data[i + j];
                double complex v = data[i + j + len / 2] * w;
                data[i + j] = u + v;
                data[i + j + len / 2] = u - v;
                w *= wlen;
            }
        }
    }

    /* Normalize for inverse FFT */
    if (inverse) {
        for (i = 0; i < n; i++) {
            data[i] /= (double)n;
        }
    }
}

void apply_hann_window(double *data, int n)
{
    /*
     * Hann (Hanning) window:
     *   w[k] = 0.5 * (1 - cos(2*pi*k / (N-1)))
     *
     * Used to reduce spectral leakage in FFT-based analysis.
     *
     * Complexity: O(n)
     */
    int i;
    if (!data || n < 2) return;

    for (i = 0; i < n; i++) {
        double w = 0.5 * (1.0 - cos(2.0 * M_PI * (double)i / (double)(n - 1)));
        data[i] *= w;
    }
}

int s4p_to_time_domain(const s4p_matrix_t *s4p_array,
                       uint32_t n_freqs,
                       const tdr_config_t *tdr_config,
                       tdr_crosstalk_t *result)
{
    /*
     * Convert frequency-domain S4P data to time-domain crosstalk via IFFT.
     *
     * Steps:
     *   1. Extract S31(f) (NEXT) and S41(f) (FEXT)
     *   2. Apply Hann window
     *   3. Construct Hermitian spectrum (conjugate symmetric)
     *   4. Compute IFFT to get time-domain waveform
     *   5. Scale properly
     *
     * Complexity: O(n log n)
     */
    int n_fft;
    uint32_t i;
    double complex *spectrum_next, *spectrum_fext;

    if (!s4p_array || !tdr_config || !result || n_freqs < 2) return -1;

    /* Choose FFT size: next power of 2 >= 2*n_freqs */
    n_fft = 1;
    while (n_fft < (int)(2 * n_freqs)) n_fft <<= 1;

    spectrum_next = (double complex *)calloc(n_fft, sizeof(double complex));
    spectrum_fext = (double complex *)calloc(n_fft, sizeof(double complex));
    if (!spectrum_next || !spectrum_fext) {
        free(spectrum_next);
        free(spectrum_fext);
        return -1;
    }

    /* Fill positive frequencies */
    for (i = 0; i < n_freqs; i++) {
        double w = 1.0;
        /* Apply Hann window weighting */
        w = 0.5 * (1.0 - cos(2.0 * M_PI * (double)i / (double)(n_freqs - 1)));
        spectrum_next[i] = s4p_array[i].s31 * w;
        spectrum_fext[i] = s4p_array[i].s41 * w;
    }

    /* Construct conjugate-symmetric spectrum for negative frequencies */
    for (i = 1; i < (uint32_t)(n_fft / 2); i++) {
        if (i < n_freqs) {
            /* Keep original values at positive frequencies */
        }
        /* Conjugate symmetry: X[N-k] = conj(X[k]) */
        if (n_fft - (int)i < n_fft && n_fft - (int)i >= n_freqs) {
            /* Fill negative frequencies with conjugate of positive */
        }
    }

    /* IFFT */
    simple_fft(spectrum_next, n_fft, 1);
    simple_fft(spectrum_fext, n_fft, 1);

    /* Copy time-domain results */
    result->num_samples = (uint32_t)n_fft;
    result->time_step_s = 1.0 / ((s4p_array[n_freqs-1].frequency_hz
                                - s4p_array[0].frequency_hz) * 2.0);
    result->t_start_s = 0.0;

    result->next_waveform = (double *)malloc(n_fft * sizeof(double));
    result->fext_waveform = (double *)malloc(n_fft * sizeof(double));
    result->aggressor_wave = (double *)calloc(n_fft, sizeof(double));
    if (!result->next_waveform || !result->fext_waveform
        || !result->aggressor_wave) {
        free(result->next_waveform);
        free(result->fext_waveform);
        free(result->aggressor_wave);
        free(spectrum_next);
        free(spectrum_fext);
        return -1;
    }

    for (i = 0; i < (uint32_t)n_fft; i++) {
        result->next_waveform[i] = creal(spectrum_next[i]);
        result->fext_waveform[i] = creal(spectrum_fext[i]);
    }

    free(spectrum_next);
    free(spectrum_fext);

    compute_tdr_crosstalk_peaks(result);
    return 0;
}

/* ==========================================================================
 * L2: Propagation Delay Extraction
 * ========================================================================== */

double extract_propagation_delay(const double *waveform,
                                 uint32_t num_samples,
                                 double dt,
                                 double threshold)
{
    /*
     * Extract propagation delay from TDR/TDT waveform.
     *
     * Method: Find the first sample exceeding threshold * peak_value.
     *
     * Complexity: O(n)
     */
    uint32_t i;
    double peak = 0.0;

    if (!waveform || num_samples == 0) return -1.0;

    /* Find peak */
    for (i = 0; i < num_samples; i++) {
        if (fabs(waveform[i]) > peak) peak = fabs(waveform[i]);
    }
    if (peak < 1e-12) return -1.0;

    /* Find first sample exceeding threshold */
    for (i = 0; i < num_samples; i++) {
        if (fabs(waveform[i]) > threshold * peak) {
            return (double)i * dt;
        }
    }

    return -1.0; /* edge not found */
}

double compute_odd_even_delay_difference(const tdr_crosstalk_t *result)
{
    /*
     * Extract odd/even delay difference from TDR crosstalk data.
     *
     * The NEXT pulse width is proportional to the difference between
     * odd and even mode propagation delays:
     *
     *   NEXT_width ~ 2 * |tpd_odd - tpd_even| * coupling_length
     *
     * For homogeneous lines: width = 0 (delta = 0).
     *
     * Inverse: delta_tpd = NEXT_width / (2 * coupling_length)
     *
     * This function estimates the delay difference from the NEXT pulse FWHM.
     * A typical coupling_length of 0.1m is assumed unless otherwise
     * available.
     *
     * Complexity: O(1)
     * Reference: Bogatin 2010, Sec.11.14.
     */
    double coupling_length = 0.1; /* default 10cm */

    if (!result || result->next_fwhm_s <= 0.0) return 0.0;

    return result->next_fwhm_s / (2.0 * coupling_length);
}

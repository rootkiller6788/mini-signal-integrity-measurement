/**
 * @file tdr.c
 * @brief Time-Domain Reflectometry Implementation
 *
 * Implements: IFFT-based TDR from S11, layer peeling algorithm,
 *            time gating, discontinuity detection, window functions.
 *
 * Reference: D. Pozar, "Microwave Engineering", 4th Ed, Wiley, 2012
 */

#include "tdr.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static inline double cabs2_z(complex_t z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

/**
 * @brief Radix-2 Cooley-Tukey FFT (complex-to-complex, in-place)
 *
 * N must be a power of 2.
 *
 * Complexity: O(N log N)
 *
 * Reference: Cooley & Tukey, "An Algorithm for the Machine Calculation
 *            of Complex Fourier Series", Math. Comp., 1965.
 */
static int fft_radix2(complex_t *data, int n, int inverse) {
    /* Bit-reversal permutation */
    int j = 0;
    for (int i = 0; i < n; i++) {
        if (i < j) {
            complex_t tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
        int m = n >> 1;
        while (m >= 1 && j >= m) {
            j -= m;
            m >>= 1;
        }
        j += m;
    }

    /* Danielson-Lanczos butterfly */
    for (int len = 2; len <= n; len <<= 1) {
        double angle = 2.0 * M_PI / len * (inverse ? -1.0 : 1.0);
        complex_t wlen = CMPLX(cos(angle), sin(angle));
        for (int i = 0; i < n; i += len) {
            complex_t w = CMPLX(1.0, 0.0);
            for (int k = 0; k < len / 2; k++) {
                complex_t u = data[i + k];
                complex_t v = CMPLX(
                    creal(w) * creal(data[i + k + len/2]) - cimag(w) * cimag(data[i + k + len/2]),
                    creal(w) * cimag(data[i + k + len/2]) + cimag(w) * creal(data[i + k + len/2])
                );
                data[i + k] = CMPLX(creal(u) + creal(v), cimag(u) + cimag(v));
                data[i + k + len/2] = CMPLX(creal(u) - creal(v), cimag(u) - cimag(v));
                /* Update twiddle factor */
                complex_t w_next = CMPLX(
                    creal(w) * creal(wlen) - cimag(w) * cimag(wlen),
                    creal(w) * cimag(wlen) + cimag(w) * creal(wlen)
                );
                w = w_next;
            }
        }
    }

    /* Scale for inverse transform */
    if (inverse) {
        for (int i = 0; i < n; i++) {
            data[i] = CMPLX(creal(data[i]) / n, cimag(data[i]) / n);
        }
    }

    return 0;
}

/**
 * @brief Find next power of 2 >= n
 */
static int next_pow2(int n) {
    int p = 1;
    while (p < n) p <<= 1;
    return p;
}

/* ============================================================================
 * L2: TDR from S11 via IFFT
 * ============================================================================ */

int tdr_from_s11(const sparam_dataset_t *ds,
                  const tdr_config_t *config,
                  tdr_profile_t *profile) {
    if (!ds || !config || !profile) return -1;
    if (ds->num_points < 2) return -1;

    int n_freq = ds->num_points;
    int n_fft = next_pow2(2 * n_freq);  /* Interpolate + conjugate symmetric */
    n_fft = next_pow2(n_fft);  /* Ensure power of 2 */

    /* Build frequency-domain array: S11(f) extended to DC and Nyquist */
    complex_t *freq_data = (complex_t *)calloc(n_fft, sizeof(complex_t));
    if (!freq_data) return -1;

    /* DC bin (index 0): S11(f=0) extrapolated from lowest frequency */
    double f0 = ds->freq_points[0].frequency_hz;
    double df = f0;  /* Assuming uniform spacing from DC to f0 */

    /* Extrapolate S11 to DC using linear extrapolation */
    complex_t s11_0 = ds->freq_points[0].s_matrix[0];          /* S11 at lowest freq */
    complex_t s11_1 = ds->freq_points[1].s_matrix[0];          /* S11 at next freq */
    double f1 = ds->freq_points[1].frequency_hz;

    /* Linear extrapolation: S11(0) = S11(f0) - f0*(S11(f1)-S11(f0))/(f1-f0) */
    double slope_r = (creal(s11_1) - creal(s11_0)) / (f1 - f0);
    double slope_i = (cimag(s11_1) - cimag(s11_0)) / (f1 - f0);
    freq_data[0] = CMPLX(creal(s11_0) - f0 * slope_r,
                          cimag(s11_0) - f0 * slope_i);

    /* Fill frequency data */
    for (int i = 0; i < n_freq; i++) {
        int idx = i + 1;  /* Index 0 is DC */
        if (idx < n_fft) {
            freq_data[idx] = ds->freq_points[i].s_matrix[0];
        }
    }

    /* Apply window to frequency data before IFFT */
    if (config->use_window) {
        tdr_apply_window(freq_data, n_fft, TDR_WINDOW_KAISER,
                          config->window_beta);
    }

    /* Construct Hermitian symmetric spectrum for real time-domain output */
    /* For k > N/2: X[N-k] = conj(X[k]) */
    for (int k = n_fft/2 + 1; k < n_fft; k++) {
        int mirror = n_fft - k;
        if (mirror < n_fft) {
            freq_data[k] = CMPLX(creal(freq_data[mirror]),
                                  -cimag(freq_data[mirror]));
        }
    }

    /* Compute IFFT to get rho(t): inverse FFT */
    fft_radix2(freq_data, n_fft, 1);  /* inverse = 1 */

    /* Now freq_data[] holds time-domain rho(t) (real-valued for Hermitian input) */
    /* Extract into profile */
    int n_time = fmin(profile->num_samples, n_fft);
    double dt = 1.0 / (2.0 * ds->freq_points[n_freq - 1].frequency_hz);

    for (int i = 0; i < n_time; i++) {
        double t = i * dt;
        profile->time_s[i] = t;
        profile->reflection_coeff[i] = creal(freq_data[i]);

        /* Z(t) = Z0 * (1 + rho(t)) / (1 - rho(t)) */
        double rho = profile->reflection_coeff[i];
        if (fabs(rho) > 0.999) rho = (rho > 0) ? 0.999 : -0.999;
        profile->impedance_ohm[i] = config->source_impedance *
                                     (1.0 + rho) / (1.0 - rho);
        profile->distance_m[i] = t * config->propagation_velocity / 2.0;
    }

    /* Compute summary statistics */
    double z_max = 0.0, z_min = 1e6, z_sum = 0.0;
    for (int i = 0; i < n_time; i++) {
        double z = profile->impedance_ohm[i];
        if (z > z_max) z_max = z;
        if (z < z_min) z_min = z;
        z_sum += z;
    }
    profile->peak_impedance = z_max;
    profile->min_impedance = z_min;
    profile->mean_impedance = z_sum / fmax(1, n_time);

    free(freq_data);
    return 0;
}

/* ============================================================================
 * L5: Layer Peeling Algorithm
 * ============================================================================ */

int tdr_layer_peeling(const double *tdr_waveform,
                       int num_samples, double dt_s,
                       double z0, double vp,
                       double *impedance_profile) {
    if (!tdr_waveform || !impedance_profile || num_samples < 1) return -1;

    /* Layer Peeling algorithm per Bruckstein & Kailath (1987):
     *
     * The transmission line is modeled as a cascade of impedance
     * segments. At each interface, a portion of the wave is reflected.
     *
     * rho_k = (Z_{k+1} - Z_k) / (Z_{k+1} + Z_k)
     *
     * Peeling removes each layer's contribution:
     *
     * For k = 0 to N-1:
     *   1. Get rho_k from waveform at time k*dt
     *   2. Z_{k+1} = Z_k * (1 + rho_k) / (1 - rho_k)
     *   3. Remove layer k contribution from remaining waveform
     *
     * Step 3 involves forward-scattering correction using
     * the already-determined layers.
     */

    double current_z = z0;
    impedance_profile[0] = current_z;

    /* Working copy of waveform for peeling */
    double *w = (double *)malloc(num_samples * sizeof(double));
    if (!w) return -1;
    memcpy(w, tdr_waveform, num_samples * sizeof(double));

    double dz = vp * dt_s / 2.0;  /* Spatial step (one-way) */

    for (int k = 0; k < num_samples - 1; k++) {
        /* Reflection coefficient at this interface */
        double rho_k = w[k];

        /* Clamp to prevent instability */
        if (fabs(rho_k) > 0.999) rho_k = (rho_k > 0) ? 0.999 : -0.999;

        /* Update impedance */
        current_z = current_z * (1.0 + rho_k) / (1.0 - rho_k);
        impedance_profile[k + 1] = current_z;

        /* Remove contribution of this layer from remaining waveform.
         * The transmission through the interface is:
         *   T_k = 2*Z_{k+1} / (Z_k + Z_{k+1})
         * After passing through and reflecting, the remaining signal
         * is scaled by (1 - rho_k^2) for round-trip through the interface.
         */
        double t_sq = 1.0 - rho_k * rho_k;

        for (int n = k + 1; n < num_samples; n++) {
            /* This is a simplified peeling - full algorithm requires
             * recursive deconvolution accounting for multiple reflections.
             * Here we use the Born approximation (single-scattering). */
            w[n] = w[n] / fmax(1e-10, t_sq);
        }

        /* Re-normalize to prevent numerical drift */
        double residual = 0.0;
        for (int n = k + 1; n < num_samples; n++) {
            residual += fabs(w[n]);
        }
        if (residual < 1e-10) break;
    }

    free(w);
    return 0;
}

/* ============================================================================
 * L3: Window Functions
 * ============================================================================ */

void tdr_apply_window(complex_t *freq_data, int num_freq,
                       tdr_window_type_t window_type, double beta) {
    if (!freq_data || num_freq < 1) return;

    for (int i = 0; i < num_freq; i++) {
        double w = 1.0;
        double x = (double)i / (double)(num_freq - 1);

        switch (window_type) {
            case TDR_WINDOW_HAMMING:
                w = 0.54 - 0.46 * cos(2.0 * M_PI * x);
                break;
            case TDR_WINDOW_HANN:
                w = 0.5 * (1.0 - cos(2.0 * M_PI * x));
                break;
            case TDR_WINDOW_KAISER: {
                /* Kaiser window: I0(beta*sqrt(1-(2x-1)^2)) / I0(beta) */
                double arg = beta * sqrt(1.0 - (2.0 * x - 1.0) * (2.0 * x - 1.0));
                /* Bessel I0 approximation via series (sufficient for window) */
                double i0 = 1.0;
                double term = 1.0;
                double half_arg = arg / 2.0;
                for (int k = 1; k <= 20; k++) {
                    term *= half_arg * half_arg / (double)(k * k);
                    i0 += term;
                }
                /* I0(beta) */
                double i0_beta = 1.0;
                double term_b = 1.0;
                double half_beta = beta / 2.0;
                for (int k = 1; k <= 20; k++) {
                    term_b *= half_beta * half_beta / (double)(k * k);
                    i0_beta += term_b;
                }
                w = i0 / i0_beta;
                break;
            }
            case TDR_WINDOW_BLACKMAN:
                w = 0.42 - 0.5 * cos(2.0 * M_PI * x)
                    + 0.08 * cos(4.0 * M_PI * x);
                break;
            case TDR_WINDOW_GAUSSIAN: {
                double sigma = 0.4;
                w = exp(-0.5 * ((x - 0.5) / sigma) * ((x - 0.5) / sigma));
                break;
            }
            case TDR_WINDOW_NONE:
            default:
                w = 1.0;
                break;
        }

        freq_data[i] = CMPLX(creal(freq_data[i]) * w,
                              cimag(freq_data[i]) * w);
    }
}

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

double tdr_round_trip_time(double distance_m, double propagation_velocity) {
    if (propagation_velocity <= 0.0) return INFINITY;
    return 2.0 * distance_m / propagation_velocity;
}

double tdr_time_to_distance(double time_s, double propagation_velocity) {
    return time_s * propagation_velocity / 2.0;
}

void tdr_propagation_constant(double freq_hz,
                               double r_per_m, double l_per_m,
                               double g_per_m, double c_per_m,
                               double *alpha, double *beta) {
    double omega = 2.0 * M_PI * freq_hz;

    /* gamma = sqrt((R + jwL)(G + jwC)) */
    /* gamma = alpha + j*beta */
    complex_t z_series = CMPLX(r_per_m, omega * l_per_m);
    complex_t y_shunt  = CMPLX(g_per_m, omega * c_per_m);

    complex_t gamma_sq = CMPLX(
        creal(z_series) * creal(y_shunt) - cimag(z_series) * cimag(y_shunt),
        creal(z_series) * cimag(y_shunt) + cimag(z_series) * creal(y_shunt)
    );

    /* sqrt of complex number gamma_sq = a + jb:
     * magnitude = |gamma_sq|^(1/2)
     * angle = atan2(b, a) / 2
     */
    double mag_gamma = sqrt(sqrt(cabs2_z(gamma_sq)));
    double phase_gamma = atan2(cimag(gamma_sq), creal(gamma_sq)) / 2.0;

    *alpha = mag_gamma * cos(phase_gamma);
    *beta  = mag_gamma * sin(phase_gamma);
}

complex_t tdr_characteristic_impedance_rlgc(
    double freq_hz, double r_per_m, double l_per_m,
    double g_per_m, double c_per_m) {
    double omega = 2.0 * M_PI * freq_hz;
    complex_t z_series = CMPLX(r_per_m, omega * l_per_m);
    complex_t y_shunt  = CMPLX(g_per_m, omega * c_per_m);

    /* Z0 = sqrt(Z_series / Y_shunt) */
    complex_t ratio = CMPLX(
        (creal(z_series) * creal(y_shunt) + cimag(z_series) * cimag(y_shunt)) /
            cabs2_z(y_shunt),
        (cimag(z_series) * creal(y_shunt) - creal(z_series) * cimag(y_shunt)) /
            cabs2_z(y_shunt)
    );

    /* sqrt of complex ratio */
    double mag = sqrt(sqrt(cabs2_z(ratio)));
    double phase = atan2(cimag(ratio), creal(ratio)) / 2.0;
    return CMPLX(mag * cos(phase), mag * sin(phase));
}

double tdr_effective_permittivity(double propagation_velocity) {
    if (propagation_velocity <= 0.0) return INFINITY;
    double c = 299792458.0;  /* m/s */
    double ratio = c / propagation_velocity;
    return ratio * ratio;
}

int tdr_step_response(const sparam_dataset_t *ds,
                       const tdr_config_t *config,
                       double *step_response) {
    /* H(f) = (1 + S11(f)) / 2, then IFFT for step response */
    if (!ds || !config || !step_response) return -1;

    int n_freq = ds->num_points;
    int n_fft = next_pow2(4 * n_freq);

    complex_t *freq_data = (complex_t *)calloc(n_fft, sizeof(complex_t));
    if (!freq_data) return -1;

    /* Build H(f) = (1 + S11)/2 */
    for (int i = 0; i < n_freq && (i + 1) < n_fft; i++) {
        complex_t s11 = ds->freq_points[i].s_matrix[0];
        freq_data[i + 1] = CMPLX(
            (1.0 + creal(s11)) / 2.0,
            cimag(s11) / 2.0
        );
    }
    /* DC: H(0) = 1 (step has full DC response after TDR) */
    freq_data[0] = CMPLX(1.0, 0.0);

    /* Hermitian symmetry */
    for (int k = n_fft/2 + 1; k < n_fft; k++) {
        int mirror = n_fft - k;
        freq_data[k] = CMPLX(creal(freq_data[mirror]),
                              -cimag(freq_data[mirror]));
    }

    if (config->use_window) {
        tdr_apply_window(freq_data, n_fft, TDR_WINDOW_KAISER,
                          config->window_beta);
    }

    fft_radix2(freq_data, n_fft, 1);  /* IFFT */

    double max_freq = ds->freq_points[n_freq - 1].frequency_hz;
    double dt = 1.0 / (2.0 * max_freq);
    int n_time = fmin(config->num_samples, n_fft);

    for (int i = 0; i < n_time; i++) {
        step_response[i] = creal(freq_data[i]);
    }

    free(freq_data);
    return 0;
}

int tdr_time_gating(const tdr_profile_t *profile,
                     double gate_start_m, double gate_stop_m,
                     tdr_profile_t *gated_profile) {
    if (!profile || !gated_profile) return -1;

    for (int i = 0; i < profile->num_samples && i < gated_profile->num_samples; i++) {
        double d = profile->distance_m[i];
        if (d >= gate_start_m && d <= gate_stop_m) {
            gated_profile->impedance_ohm[i] = profile->impedance_ohm[i];
            gated_profile->reflection_coeff[i] = profile->reflection_coeff[i];
        } else {
            gated_profile->impedance_ohm[i] = 0.0;
            gated_profile->reflection_coeff[i] = 0.0;
        }
        gated_profile->time_s[i] = profile->time_s[i];
        gated_profile->distance_m[i] = profile->distance_m[i];
    }
    return 0;
}

/* ============================================================================
 * L5: Discontinuity Detection
 * ============================================================================ */

int tdr_detect_discontinuities(const tdr_profile_t *profile,
                                double threshold_pct,
                                tdr_discontinuity_t *events,
                                int max_events) {
    if (!profile || !events || max_events < 1) return 0;

    int num_found = 0;

    /* First-derivative-based detection */
    double *deriv = (double *)malloc(profile->num_samples * sizeof(double));
    if (!deriv) return 0;

    /* Central difference */
    for (int i = 1; i < profile->num_samples - 1; i++) {
        deriv[i] = (profile->impedance_ohm[i + 1] -
                     profile->impedance_ohm[i - 1]) / 2.0;
    }
    deriv[0] = deriv[1];
    deriv[profile->num_samples - 1] = deriv[profile->num_samples - 2];

    /* Find where derivative crosses threshold as fraction of Z0 */
    double z0_est = profile->impedance_ohm[0];  /* Assume Z0 at t=0 */
    double threshold = fabs(z0_est * threshold_pct / 100.0);

    for (int i = 1; i < profile->num_samples - 1 && num_found < max_events; i++) {
        /* Detect sign change in derivative (peak in derivative magnitude) */
        if (fabs(deriv[i]) > threshold &&
            fabs(deriv[i]) > fabs(deriv[i - 1]) &&
            fabs(deriv[i]) > fabs(deriv[i + 1])) {

            events[num_found].distance_m = profile->distance_m[i];
            events[num_found].time_s = profile->time_s[i];
            events[num_found].impedance_before = profile->impedance_ohm[
                (i - 5 > 0) ? (i - 5) : 0];
            events[num_found].impedance_after = profile->impedance_ohm[
                (i + 5 < profile->num_samples) ? (i + 5) : (profile->num_samples - 1)];
            events[num_found].reflection_magnitude = profile->reflection_coeff[i];
            events[num_found].is_inductive = (deriv[i] > 0) ? 1 : 0;
            num_found++;
        }
    }

    free(deriv);
    return num_found;
}

double tdr_spatial_resolution(double f_max_hz,
                               double propagation_velocity) {
    if (f_max_hz <= 0.0 || propagation_velocity <= 0.0) return INFINITY;
    return propagation_velocity / (2.0 * f_max_hz);
}

double tdr_max_range(double delta_f_hz, double propagation_velocity) {
    if (delta_f_hz <= 0.0 || propagation_velocity <= 0.0) return INFINITY;
    return propagation_velocity / (2.0 * delta_f_hz);
}

/* ============================================================================
 * Memory Management
 * ============================================================================ */

tdr_profile_t *tdr_profile_alloc(int num_samples) {
    tdr_profile_t *p = (tdr_profile_t *)malloc(sizeof(tdr_profile_t));
    if (!p) return NULL;

    p->num_samples = num_samples;
    p->time_s = (double *)calloc(num_samples, sizeof(double));
    p->impedance_ohm = (double *)calloc(num_samples, sizeof(double));
    p->reflection_coeff = (double *)calloc(num_samples, sizeof(double));
    p->distance_m = (double *)calloc(num_samples, sizeof(double));

    if (!p->time_s || !p->impedance_ohm || !p->reflection_coeff || !p->distance_m) {
        tdr_profile_free(p);
        return NULL;
    }
    p->peak_impedance = 0.0;
    p->min_impedance = 0.0;
    p->mean_impedance = 0.0;
    return p;
}

void tdr_profile_free(tdr_profile_t *profile) {
    if (!profile) return;
    free(profile->time_s);
    free(profile->impedance_ohm);
    free(profile->reflection_coeff);
    free(profile->distance_m);
    free(profile);
}

void tdr_config_init(tdr_config_t *config) {
    if (!config) return;
    config->start_time_s = 0.0;
    config->stop_time_s = 10e-9;   /* 10 ns */
    config->dt_s = 1e-12;          /* 1 ps */
    config->num_samples = 10000;
    config->rise_time_s = 35e-12;  /* 35 ps (10 GHz BW) */
    config->source_impedance = 50.0;
    config->propagation_velocity = 1.5e8;  /* FR4 ~ c/2 */
    config->use_window = 1;
    config->window_beta = 6.0;
}

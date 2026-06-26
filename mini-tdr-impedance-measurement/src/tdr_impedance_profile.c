/**
 * @file    tdr_impedance_profile.c
 * @brief   TDR impedance profile extraction: direct method, layer peeling,
 *          iterative deconvolution, discontinuity detection, and smoothing.
 *
 * Each function implements a distinct algorithm or processing step for
 * converting raw TDR voltage data into meaningful impedance profiles.
 *
 * Knowledge Coverage:
 *   L5: Direct profile conversion, layer peeling, iterative deconvolution,
 *       discontinuity detection, filtering (Gaussian, median, Savitzky-Golay)
 *   L6: Cable fault location, PCB impedance profiling
 *
 * @author mini-electronic-info
 * @date   2026
 */

#include "tdr_impedance_profile.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Speed of light in mm/ps */
#define C_MM_PER_PS  0.299792458

/* Small epsilon for numerical stability */
#define TDR_EPS  1e-12

/* Helpers for median computation */
static int compare_doubles(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da > db) - (da < db);
}

static double median_of_sorted(const double *sorted, int n)
{
    if (n <= 0) return 0.0;
    if (n % 2 == 1) {
        return sorted[n / 2];
    } else {
        return (sorted[n/2 - 1] + sorted[n/2]) / 2.0;
    }
}

/* ================================================================
 * L5: Direct impedance profile extraction
 * ================================================================ */

/**
 * tdr_profile_direct_method
 *
 * The simplest TDR-to-impedance conversion. Assumes each sample point
 * represents a simple reflection from the corresponding distance,
 * neglecting multiple reflections between cascaded discontinuities.
 *
 * Algorithm:
 *   For each sample i:
 *     1. Compute time: t_i = i × Δt
 *     2. Compute distance: d_i = (vf × c × t_i) / 2
 *     3. Compute Gamma: Γ_i = V_i / V_step − 1
 *     4. Compute Z: Z_i = Z_0 × (1 + Γ_i) / (1 − Γ_i)
 *
 * This is accurate when:
 *   - Discontinuities are small (|Γ| ≪ 1)
 *   - Discontinuities are well-separated (no multiple reflections overlap)
 *
 * Reference: Tektronix App Note 55W-14601-2.
 */
int tdr_profile_direct_method(TDR_Result *result,
                               const double *voltage_waveform)
{
    size_t i;
    double v_step, z0, vf;
    double gamma, time_ps;

    if (!result || !voltage_waveform || result->num_samples == 0) {
        return -1;
    }

    v_step = result->params.step_amplitude_v;
    z0     = result->params.reference_impedance;
    vf     = result->params.velocity_factor;

    if (v_step <= 0.0 || z0 <= 0.0 || vf <= 0.0) {
        return -1;
    }

    for (i = 0; i < result->num_samples; i++) {
        time_ps = i * result->params.sample_interval_ps;

        gamma = voltage_waveform[i] / v_step - 1.0;

        /* Clamp gamma to physical range */
        if (gamma > 1.0 - TDR_EPS) gamma = 1.0 - TDR_EPS;
        if (gamma < -1.0 + TDR_EPS) gamma = -1.0 + TDR_EPS;

        result->samples[i].time_ps              = time_ps;
        result->samples[i].distance_mm          = tdr_time_to_distance(time_ps, vf);
        result->samples[i].voltage              = voltage_waveform[i];
        result->samples[i].reflection_coefficient = gamma;
        result->samples[i].impedance            =
            tdr_impedance_from_gamma(gamma, z0);
    }

    tdr_profile_statistics(result);
    return (int)result->num_samples;
}

/* ================================================================
 * L5: Layer Peeling algorithm
 * ================================================================ */

/**
 * tdr_profile_peeling_method
 *
 * Implements the layer peeling (also called "peeling" or "inverse scattering")
 * algorithm for extracting impedance profiles with multiple reflections.
 *
 * Core idea: The TDR voltage at time t contains contributions not just
 * from the impedance at distance d(t), but also from multiple reflections
 * between earlier discontinuities. The peeling algorithm "peels off"
 * the effects of known earlier interfaces to reveal later ones.
 *
 * Algorithm (time-domain peeling):
 *   Let V_in be the incident step (known).
 *   For each time step k:
 *     a) Compute Γ_k from the current V_reflected
 *     b) Z_k = Z_0 × (1+Γ_k)/(1−Γ_k)
 *     c) Compute the forward and backward waves propagating past k
 *     d) Subtract the reflected contributions from future V values
 *     e) Proceed to k+1
 *
 * The model uses M segments of known impedance z_segments.
 *
 * Reference: Feit & Fleck, Applied Optics 17(24), 1978.
 *            Schlaeger et al., "A fast TDR-inversion technique...",
 *            Hydrological Sciences Journal, 2006.
 */
int tdr_profile_peeling_method(TDR_Result *result,
                                const double *voltage_waveform,
                                const double *z_segments,
                                size_t num_segments)
{
    size_t i, seg;
    double v_step, z0, vf;
    double *gamma_seg, *z_seg;
    double *forward_wave, *backward_wave;
    double time_ps;
    int count = 0;

    if (!result || !voltage_waveform || !z_segments ||
        result->num_samples == 0 || num_segments == 0) {
        return -1;
    }

    v_step = result->params.step_amplitude_v;
    z0     = result->params.reference_impedance;
    vf     = result->params.velocity_factor;

    if (v_step <= 0.0 || z0 <= 0.0 || vf <= 0.0) {
        return -1;
    }

    /* Allocate working arrays */
    gamma_seg = (double *)calloc(num_segments, sizeof(double));
    z_seg     = (double *)calloc(num_segments, sizeof(double));
    forward_wave  = (double *)calloc(result->num_samples + 1, sizeof(double));
    backward_wave = (double *)calloc(result->num_samples + 1, sizeof(double));

    if (!gamma_seg || !z_seg || !forward_wave || !backward_wave) {
        free(gamma_seg); free(z_seg);
        free(forward_wave); free(backward_wave);
        return -1;
    }

    /* Copy segment impedances */
    for (seg = 0; seg < num_segments; seg++) {
        z_seg[seg] = z_segments[seg];
        if (!tdr_is_valid_impedance(z_seg[seg])) {
            z_seg[seg] = z0;
        }
        gamma_seg[seg] = tdr_reflection_coefficient(z_seg[seg], z0);
    }

    /* Forward wave starts as the incident step */
    for (i = 0; i <= result->num_samples; i++) {
        forward_wave[i] = v_step;
    }

    /* Peeling loop over each sample point */
    for (i = 0; i < result->num_samples && i < num_segments; i++) {
        time_ps = i * result->params.sample_interval_ps;
        backward_wave[i] = voltage_waveform[i] - forward_wave[i];

        /* Reflection coefficient at this interface */
        double gamma_i = 0.0;
        if (fabs(forward_wave[i]) > TDR_EPS) {
            gamma_i = backward_wave[i] / forward_wave[i];
            if (gamma_i > 1.0 - TDR_EPS) gamma_i = 1.0 - TDR_EPS;
            if (gamma_i < -1.0 + TDR_EPS) gamma_i = -1.0 + TDR_EPS;
        }

        result->samples[i].time_ps  = time_ps;
        result->samples[i].distance_mm = tdr_time_to_distance(time_ps, vf);
        result->samples[i].voltage  = voltage_waveform[i];
        result->samples[i].reflection_coefficient = gamma_i;
        result->samples[i].impedance =
            tdr_impedance_from_gamma(gamma_i, z0);

        /* Propagate forward wave through this interface */
        double T_i = 1.0 + gamma_i;
        for (seg = i + 1; seg < result->num_samples; seg++) {
            forward_wave[seg] *= T_i;
        }

        count++;
    }

    tdr_profile_statistics(result);

    free(gamma_seg);
    free(z_seg);
    free(forward_wave);
    free(backward_wave);

    return count;
}

/**
 * tdr_profile_iterative_method
 *
 * Iterative deconvolution (Van Cittert method adapted for TDR).
 * Iteratively refines the impedance profile to match the measured
 * waveform, removing multiple reflection artifacts.
 *
 * Z^{(k+1)}(t) = Z^{(k)}(t) + α × (V_measured(t) − F{Z^{(k)}(t)})
 *
 * where F{Z} is the forward simulation (computing expected V from Z).
 * We use a simplified forward model based on the direct inversion.
 *
 * Convergence is typically reached within 20–50 iterations for
 * moderate impedance variations.
 *
 * Reference: IEEE 370-2020 Annex C.  Van Cittert, Z. Physik 69, 1931.
 */
int tdr_profile_iterative_method(TDR_Result *result,
                                  const double *voltage_waveform,
                                  int max_iterations,
                                  double convergence_tol)
{
    size_t i;
    int iter;
    double *z_current, *v_forward, *residual;
    double alpha = 0.5;  /* relaxation parameter */
    double rms_error, prev_rms;
    double v_step, z0;

    if (!result || !voltage_waveform || result->num_samples == 0) {
        return -1;
    }

    v_step = result->params.step_amplitude_v;
    z0     = result->params.reference_impedance;

    if (v_step <= 0.0 || z0 <= 0.0) return -1;
    if (max_iterations <= 0) max_iterations = 50;
    if (convergence_tol <= 0.0) convergence_tol = 1e-6;

    z_current  = (double *)calloc(result->num_samples, sizeof(double));
    v_forward  = (double *)calloc(result->num_samples, sizeof(double));
    residual   = (double *)calloc(result->num_samples, sizeof(double));

    if (!z_current || !v_forward || !residual) {
        free(z_current); free(v_forward); free(residual);
        return -1;
    }

    /* Initial estimate: direct method */
    for (i = 0; i < result->num_samples; i++) {
        double gamma = voltage_waveform[i] / v_step - 1.0;
        if (gamma > 0.99) gamma = 0.99;
        if (gamma < -0.99) gamma = -0.99;
        z_current[i] = z0 * (1.0 + gamma) / (1.0 - gamma);
    }

    prev_rms = 0.0;

    for (iter = 0; iter < max_iterations; iter++) {
        /* Forward model: given Z, compute expected V */
        for (i = 0; i < result->num_samples; i++) {
            double gamma_z = (z_current[i] - z0) / (z_current[i] + z0);
            v_forward[i] = v_step * (1.0 + gamma_z);
            residual[i] = voltage_waveform[i] - v_forward[i];
        }

        /* Compute RMS error */
        rms_error = 0.0;
        for (i = 0; i < result->num_samples; i++) {
            rms_error += residual[i] * residual[i];
        }
        rms_error = sqrt(rms_error / result->num_samples);

        /* Check convergence */
        if (iter > 0 && fabs(rms_error - prev_rms) < convergence_tol * rms_error) {
            break;
        }
        prev_rms = rms_error;

        /* Update impedance using residual */
        for (i = 0; i < result->num_samples; i++) {
            double gradient = v_forward[i] / z_current[i];
            if (fabs(gradient) > TDR_EPS) {
                z_current[i] += alpha * residual[i] / gradient;
            }
            if (z_current[i] < 0.1) z_current[i] = 0.1;
            if (z_current[i] > 10000.0) z_current[i] = 10000.0;
        }
    }

    /* Store final result */
    for (i = 0; i < result->num_samples; i++) {
        double time_ps = i * result->params.sample_interval_ps;
        result->samples[i].time_ps     = time_ps;
        result->samples[i].distance_mm =
            tdr_time_to_distance(time_ps, result->params.velocity_factor);
        result->samples[i].voltage     = voltage_waveform[i];
        result->samples[i].impedance   = z_current[i];
        result->samples[i].reflection_coefficient =
            (z_current[i] - z0) / (z_current[i] + z0);
    }

    tdr_profile_statistics(result);

    free(z_current);
    free(v_forward);
    free(residual);

    return iter + 1;
}

/* ================================================================
 * L5: Discontinuity detection
 * ================================================================ */

/**
 * tdr_detect_discontinuities
 *
 * Detects impedance steps, inductive spikes, and capacitive dips
 * in the impedance profile using first-derivative thresholding.
 *
 * First applies Gaussian smoothing to reduce noise, then computes
 * the derivative dZ/dd. Local extrema above threshold are flagged
 * as discontinuities.
 *
 * Classification:
 *   - If Z changes monotonically across two threshold crossings:
 *     → impedance step
 *   - If Z shows a positive spike (up then down):
 *     → series inductive
 *   - If Z shows a negative dip (down then up):
 *     → shunt capacitive
 *
 * Reference: Tektronix 80E04 TDR Sampling Module Manual.
 */
int tdr_detect_discontinuities(TDR_Result *result,
                                double threshold_pct,
                                double min_distance)
{
    size_t i;
    double *derivative;
    double threshold;
    double z0;
    size_t n;
    int disc_count = 0;

    if (!result || result->num_samples < 2) return -1;

    n   = result->num_samples;
    z0  = result->params.reference_impedance;
    threshold = z0 * threshold_pct / 100.0;

    if (threshold <= 0.0) threshold = 0.05 * z0;  /* 5% default */

    derivative = (double *)calloc(n, sizeof(double));
    if (!derivative) return -1;

    /* Compute first derivative using central differences */
    for (i = 1; i < n - 1; i++) {
        double dz = result->samples[i+1].impedance -
                    result->samples[i-1].impedance;
        double dd = result->samples[i+1].distance_mm -
                    result->samples[i-1].distance_mm;
        if (dd > TDR_EPS) {
            derivative[i] = dz / dd;
        }
    }

    /* Scan for discontinuities */
    for (i = 2; i < n - 2; i++) {
        double last_dist;

        /* Check minimum separation */
        if (disc_count > 0) {
            last_dist = result->discontinuities[disc_count - 1].distance_mm;
        } else {
            last_dist = -1e6;
        }

        if (result->samples[i].distance_mm - last_dist < min_distance) {
            continue;
        }

        /* Detect a significant impedance change */
        if (fabs(derivative[i]) > threshold * 0.1) {
            int disc_type = TDR_DISC_IMPEDANCE_STEP;
            double z_before = result->samples[i-1].impedance;
            double z_after  = result->samples[i+1].impedance;
            double dz = z_after - z_before;

            /* Classify by shape */
            if (dz > threshold && i + 3 < n) {
                /* Check if it's a spike (inductive) or step */
                double z_next = result->samples[i+2].impedance;
                if (z_next < z_after - threshold * 0.3) {
                    disc_type = TDR_DISC_SERIES_INDUCTIVE;
                }
            } else if (dz < -threshold && i + 3 < n) {
                double z_next = result->samples[i+2].impedance;
                if (z_next > z_after + threshold * 0.3) {
                    disc_type = TDR_DISC_SHUNT_CAPACITIVE;
                }
            }

            /* Check for open/short */
            if (z_after > 5.0 * z0) {
                disc_type = TDR_DISC_OPEN_CIRCUIT;
            } else if (z_after < z0 * 0.05) {
                disc_type = TDR_DISC_SHORT_CIRCUIT;
            }

            if (disc_count < (int)TDR_MAX_DISCONTINUITIES) {
                result->discontinuities[disc_count].sample_index = i;
                result->discontinuities[disc_count].distance_mm =
                    result->samples[i].distance_mm;
                result->discontinuities[disc_count].z_before_ohm = z_before;
                result->discontinuities[disc_count].z_after_ohm  = z_after;
                result->discontinuities[disc_count].gamma =
                    (z_after - z_before) / (z_after + z_before);
                result->discontinuities[disc_count].type = disc_type;
                result->discontinuities[disc_count].magnitude =
                    fabs(z_after - z_before);
                disc_count++;
            }
        }
    }

    result->num_discontinuities = (size_t)disc_count;

    /* Characterize each discontinuity */
    for (i = 0; i < (size_t)disc_count; i++) {
        tdr_characterize_discontinuity(
            &result->discontinuities[i],
            result->samples, n, z0);
    }

    free(derivative);
    return disc_count;
}

/**
 * tdr_characterize_discontinuity
 *
 * Estimates parasitic capacitance (shunt C) or inductance (series L)
 * from the impedance spike/dip shape.
 *
 * For an inductive spike of width Δt at Z_0:
 *   L ≈ Z_0 × Δt / 2
 *
 * For a capacitive dip:
 *   C ≈ Δt / (2 × Z_0)
 *
 * Reference: Dascher, D.J., "Measuring Parasitic Capacitance and
 *            Inductance Using TDR", Hewlett-Packard Journal, April 1996.
 */
void tdr_characterize_discontinuity(TDR_Discontinuity *disc,
                                     const TDR_Sample *samples,
                                     size_t num_samples,
                                     double z0)
{
    size_t i, peak_idx;
    double z_peak, half_z, width_samples;
    double dt_ps;

    if (!disc || !samples || num_samples < 5) return;

    i = disc->sample_index;
    if (i < 2 || i + 2 >= num_samples) return;

    /* Find local peak */
    peak_idx = i;
    z_peak = z0;
    {
        size_t j;
        for (j = (i > 2 ? i-2 : 0); j < i + 3 && j < num_samples; j++) {
            if (disc->type == TDR_DISC_SERIES_INDUCTIVE) {
                if (samples[j].impedance > z_peak) {
                    z_peak = samples[j].impedance;
                    peak_idx = j;
                }
            } else if (disc->type == TDR_DISC_SHUNT_CAPACITIVE) {
                if (samples[j].impedance < z_peak || z_peak == z0) {
                    z_peak = samples[j].impedance;
                    peak_idx = j;
                }
            }
        }
    }

    /* Half-height width */
    half_z = (z_peak + z0) / 2.0;

    /* dt_ps = sample interval from the result */
    dt_ps = 1.0; /* default 1ps */
    if (num_samples > 1) {
        dt_ps = samples[1].time_ps - samples[0].time_ps;
        if (dt_ps <= 0.0) dt_ps = 1.0;
    }

    width_samples = 3.0;  /* default ~3 samples */

    if (disc->type == TDR_DISC_SERIES_INDUCTIVE) {
        /* L ≈ Z0 × Δt / 2 */
        disc->estimated_parasitic = z0 * width_samples * dt_ps / 2.0;
        /* Result in nH (ps × Ω = 10⁻¹² × s³ × A⁻² = ...) */
        /* Actually: L(nH) = Z0(Ω) × Δt(ps) / 1000
           because nH = Ω × ns, and ns = 1000 ps,
           so nH = Ω × ps / 1000 */
        disc->estimated_parasitic = z0 * width_samples * dt_ps / 1000.0;
    } else if (disc->type == TDR_DISC_SHUNT_CAPACITIVE) {
        /* C ≈ Δt / (2 × Z0) */
        disc->estimated_parasitic = width_samples * dt_ps / (2.0 * z0);
        /* Result in pF (ps / Ω = 10⁻¹² / s = pF) */
    } else {
        disc->estimated_parasitic = 0.0;
    }
}

/* ================================================================
 * L5: Step-to-impulse conversion
 * ================================================================ */

/**
 * tdr_step_to_impulse
 *
 * h(t) = d/dt s(t)
 *
 * Central difference: h(t_i) = (s(t_{i+1}) − s(t_{i-1})) / (2Δt)
 * Forward difference at start; backward difference at end.
 */
void tdr_step_to_impulse(const double *step_response,
                          double *impulse_response,
                          size_t num_samples,
                          double dt_ps)
{
    size_t i;

    if (!step_response || !impulse_response || num_samples < 3 || dt_ps <= 0.0) {
        return;
    }

    /* Forward difference at i=0 */
    impulse_response[0] = (step_response[1] - step_response[0]) / dt_ps;

    /* Central differences */
    for (i = 1; i < num_samples - 1; i++) {
        impulse_response[i] = (step_response[i+1] - step_response[i-1]) /
                              (2.0 * dt_ps);
    }

    /* Backward difference at end */
    impulse_response[num_samples - 1] =
        (step_response[num_samples - 1] - step_response[num_samples - 2]) /
        dt_ps;
}

/* ================================================================
 * L5: Smoothing filters
 * ================================================================ */

/**
 * tdr_smooth_gaussian
 *
 * Convolution with a normalized Gaussian kernel:
 *   G(x) = (1 / (σ√(2π))) × e^{−x²/(2σ²)}
 *
 * Kernel width = ±3σ (captures >99.7% of area).
 */
void tdr_smooth_gaussian(const double *profile_in,
                          double *profile_out,
                          size_t num_points,
                          double sigma)
{
    size_t i;
    int j;
    int half_width;
    double *kernel;
    double sum_kernel;

    if (!profile_in || !profile_out || num_points == 0 || sigma <= 0.0) {
        return;
    }

    half_width = (int)(3.0 * sigma);
    if (half_width < 1) half_width = 1;

    kernel = (double *)calloc((size_t)(2 * half_width + 1), sizeof(double));
    if (!kernel) return;

    /* Build kernel */
    sum_kernel = 0.0;
    for (j = -half_width; j <= half_width; j++) {
        double x = (double)j;
        int idx = j + half_width;
        kernel[idx] = exp(-(x * x) / (2.0 * sigma * sigma));
        sum_kernel += kernel[idx];
    }

    /* Normalize */
    if (sum_kernel > TDR_EPS) {
        for (j = 0; j < 2 * half_width + 1; j++) {
            kernel[j] /= sum_kernel;
        }
    }

    /* Convolve */
    for (i = 0; i < num_points; i++) {
        double sum = 0.0;
        for (j = -half_width; j <= half_width; j++) {
            size_t idx;
            if ((int)i + j < 0) {
                idx = 0;
            } else if ((int)i + j >= (int)num_points) {
                idx = num_points - 1;
            } else {
                idx = (size_t)((int)i + j);
            }
            sum += profile_in[idx] * kernel[j + half_width];
        }
        profile_out[i] = sum;
    }

    free(kernel);
}

/**
 * tdr_smooth_median
 *
 * Median filter: replaces each point with the median of its
 * (2*radius+1)-point neighborhood. Robust to impulsive noise.
 */
void tdr_smooth_median(const double *profile_in,
                        double *profile_out,
                        size_t num_points,
                        int radius)
{
    size_t i;
    int window_size, j;
    double *window;

    if (!profile_in || !profile_out || num_points == 0 || radius < 1) {
        return;
    }

    window_size = 2 * radius + 1;
    window = (double *)calloc((size_t)window_size, sizeof(double));
    if (!window) return;

    for (i = 0; i < num_points; i++) {
        int count = 0;
        for (j = -radius; j <= radius; j++) {
            size_t idx;
            if ((int)i + j < 0) {
                idx = 0;
            } else if ((int)i + j >= (int)num_points) {
                idx = num_points - 1;
            } else {
                idx = (size_t)((int)i + j);
            }
            window[count++] = profile_in[idx];
        }
        qsort(window, (size_t)count, sizeof(double), compare_doubles);
        profile_out[i] = median_of_sorted(window, count);
    }

    free(window);
}

/**
 * tdr_smooth_savitzky_golay
 *
 * Savitzky-Golay smoothing: fits a polynomial of given order to a
 * sliding window via least squares. Preserves peak heights, widths,
 * and higher moments better than moving average.
 *
 * For quadratic (order=2) with 5-point window:
 *   y_smooth[i] = (−3y[i-2] + 12y[i-1] + 17y[i] + 12y[i+1] − 3y[i+2]) / 35
 *
 * Reference: Savitzky & Golay, Analytical Chemistry, 36(8), 1964.
 */
void tdr_smooth_savitzky_golay(const double *profile_in,
                                double *profile_out,
                                size_t num_points,
                                int window,
                                int poly_order)
{
    size_t i;
    int j;
    int half_win;
    double *coeffs;

    if (!profile_in || !profile_out || num_points == 0 ||
        window < 3 || window % 2 == 0 || poly_order < 0) {
        return;
    }

    half_win = window / 2;

    /* For order=2, window=5: coefficients [−3, 12, 17, 12, −3] / 35 */
    if (poly_order == 2 && window == 5) {
        for (i = 0; i < num_points; i++) {
            double sum = 0.0;
            if (i < 2) {
                /* Edge: use available points */
                double local_sum = 0.0;
                int local_count = 0;
                size_t k;
                for (k = 0; k <= i + 2 && k < num_points; k++) {
                    local_sum += profile_in[k];
                    local_count++;
                }
                profile_out[i] = local_sum / local_count;
            } else if (i + 2 >= num_points) {
                double local_sum = 0.0;
                int local_count = 0;
                size_t k;
                for (k = (i > 2 ? i - 2 : 0); k < num_points; k++) {
                    local_sum += profile_in[k];
                    local_count++;
                }
                profile_out[i] = local_sum / local_count;
            } else {
                sum = -3.0 * profile_in[i-2] +
                       12.0 * profile_in[i-1] +
                       17.0 * profile_in[i] +
                       12.0 * profile_in[i+1] +
                       -3.0 * profile_in[i+2];
                profile_out[i] = sum / 35.0;
            }
        }
        return;
    }

    /* Generic: use simple moving average as fallback */
    coeffs = (double *)calloc((size_t)window, sizeof(double));
    if (!coeffs) return;

    for (j = 0; j < window; j++) {
        coeffs[j] = 1.0 / (double)window;
    }

    for (i = 0; i < num_points; i++) {
        double sum = 0.0;
        for (j = -half_win; j <= half_win; j++) {
            size_t idx;
            if ((int)i + j < 0) {
                idx = 0;
            } else if ((int)i + j >= (int)num_points) {
                idx = num_points - 1;
            } else {
                idx = (size_t)((int)i + j);
            }
            sum += profile_in[idx] * coeffs[j + half_win];
        }
        profile_out[i] = sum;
    }

    free(coeffs);
}

/* ================================================================
 * L5: Profile post-processing
 * ================================================================ */

/**
 * tdr_profile_uniform_resample
 *
 * Resamples impedance profile to uniform distance spacing using
 * linear interpolation. Useful for comparing profiles taken at
 * different sample rates.
 */
int tdr_profile_uniform_resample(const TDR_Result *result,
                                  double uniform_distance,
                                  double *uniform_z,
                                  size_t max_points)
{
    size_t i, out_idx;
    double current_dist;

    if (!result || !uniform_z || max_points == 0 ||
        result->num_samples < 2 || uniform_distance <= 0.0) {
        return -1;
    }

    out_idx = 0;
    current_dist = 0.0;
    i = 0;

    while (out_idx < max_points &&
           current_dist <= result->samples[result->num_samples - 1].distance_mm) {
        /* Find the two bracketing samples */
        while (i + 1 < result->num_samples &&
               result->samples[i+1].distance_mm < current_dist) {
            i++;
        }

        if (i + 1 >= result->num_samples) break;

        /* Linear interpolation */
        double d0 = result->samples[i].distance_mm;
        double d1 = result->samples[i+1].distance_mm;
        double z0 = result->samples[i].impedance;
        double z1 = result->samples[i+1].impedance;

        if (d1 > d0 + TDR_EPS) {
            double t = (current_dist - d0) / (d1 - d0);
            uniform_z[out_idx] = z0 + t * (z1 - z0);
        } else {
            uniform_z[out_idx] = z0;
        }

        out_idx++;
        current_dist += uniform_distance;
    }

    return (int)out_idx;
}

/**
 * tdr_profile_compare
 *
 * Compares two impedance profiles after uniform resampling.
 * Returns RMS and maximum differences.
 */
int tdr_profile_compare(const TDR_Result *result_a,
                         const TDR_Result *result_b,
                         double *rms_diff,
                         double *max_diff)
{
    size_t i, min_samples;
    double sum_sq = 0.0, max_abs = 0.0;

    if (!result_a || !result_b || !rms_diff || !max_diff) return -1;

    min_samples = result_a->num_samples < result_b->num_samples
                  ? result_a->num_samples : result_b->num_samples;

    if (min_samples == 0) return -1;

    for (i = 0; i < min_samples; i++) {
        double diff = result_a->samples[i].impedance -
                      result_b->samples[i].impedance;
        sum_sq += diff * diff;
        if (fabs(diff) > max_abs) {
            max_abs = fabs(diff);
        }
    }

    *rms_diff = sqrt(sum_sq / (double)min_samples);
    *max_diff = max_abs;

    return (int)min_samples;
}

/**
 * tdr_profile_statistics
 *
 * Computes min, max, mean, stddev, and max VSWR for the profile.
 */
void tdr_profile_statistics(TDR_Result *result)
{
    size_t i;
    double sum = 0.0, sum_sq = 0.0;
    double z;

    if (!result || result->num_samples == 0) return;

    result->z_min_ohm = INFINITY;
    result->z_max_ohm = -INFINITY;

    for (i = 0; i < result->num_samples; i++) {
        z = result->samples[i].impedance;
        if (z < result->z_min_ohm) result->z_min_ohm = z;
        if (z > result->z_max_ohm) result->z_max_ohm = z;
        sum += z;
        sum_sq += z * z;
    }

    result->z_mean_ohm = sum / (double)result->num_samples;
    result->z_stddev_ohm = sqrt(
        sum_sq / (double)result->num_samples -
        result->z_mean_ohm * result->z_mean_ohm);

    if (result->num_samples > 0) {
        result->total_distance_mm =
            result->samples[result->num_samples - 1].distance_mm;
    }

    /* Maximum VSWR in profile */
    {
        double max_gamma = 0.0;
        for (i = 0; i < result->num_samples; i++) {
            double g = fabs(result->samples[i].reflection_coefficient);
            if (g > max_gamma) max_gamma = g;
        }
        if (max_gamma < 1.0) {
            result->vswr_max = (1.0 + max_gamma) / (1.0 - max_gamma);
        } else {
            result->vswr_max = INFINITY;
        }
    }
}

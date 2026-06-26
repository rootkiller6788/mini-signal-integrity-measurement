/**
 * @file    eye_diagram.c
 * @brief   Eye Diagram Measurement — Implementation
 *
 * Implements eye diagram construction, metric extraction, and mask testing.
 *
 * Reference:
 *   - Agilent Application Note 1550-15: "Understanding Eye Diagram Measurements"
 *   - Tektronix "Fundamentals of Eye Diagrams" (2020)
 *   - Derickson & Muller "Digital Communications Test and Measurement" (2008)
 *   - Proakis & Salehi "Digital Communications" (2008), Chap 4
 */

#include "eye_diagram.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

/* ─── Internal helpers ──────────────────────────────────────────────────── */

/** Compare two doubles for sorting (ascending). */
static int compare_double_asc(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

/**
 * @brief Compute mean and standard deviation of an array.
 *
 * mean = (1/N) · Σ x[i]
 * sigma = √[(1/(N-1)) · Σ (x[i] - mean)²]
 *
 * Complexity: O(N)
 */
static void compute_mean_sigma(const double *arr, size_t n,
                                double *mean, double *sigma) {
    double sum = 0.0, sum_sq = 0.0;
    size_t i;

    if (n < 2) {
        *mean = (n == 1) ? arr[0] : 0.0;
        *sigma = 0.0;
        return;
    }

    for (i = 0; i < n; i++) {
        sum += arr[i];
        sum_sq += arr[i] * arr[i];
    }
    *mean = sum / (double)n;
    double var = (sum_sq - sum * sum / (double)n) / ((double)n - 1.0);
    *sigma = (var > 0.0) ? sqrt(var) : 0.0;
}

/**
 * @brief Find index of a value in a sorted edge array (bin search).
 *
 * Complexity: O(log N)
 */
static int find_bin(const double *edges, int num_edges, double value) {
    if (value <= edges[0]) return 0;
    if (value >= edges[num_edges]) return num_edges - 1;

    int lo = 0, hi = num_edges;
    while (lo < hi - 1) {
        int mid = (lo + hi) / 2;
        if (edges[mid] <= value) lo = mid;
        else hi = mid;
    }
    return lo;
}

/* ─── L2: Configuration and Histogram ───────────────────────────────────── */

void eye_diagram_config_init(eye_diagram_config_t *config) {
    if (!config) return;
    memset(config, 0, sizeof(*config));
    config->bit_period_ps        = EYE_DEFAULT_BIT_PERIOD_PS;
    config->samples_per_ui       = 64.0;
    config->trigger_level_mv     = 0.0;
    config->voltage_scale_mv     = 1000.0;
    config->histogram_bins_x     = EYE_HISTOGRAM_BINS_X;
    config->histogram_bins_y     = EYE_HISTOGRAM_BINS_Y;
    config->histogram_v_min_mv   = -500.0;
    config->histogram_v_max_mv   = 500.0;
    config->accumulate_count     = EYE_DEFAULT_SAMPLE_COUNT;
}

void eye_diagram_histogram_init(eye_diagram_histogram_t *hist,
                                 const eye_diagram_config_t *config) {
    if (!hist || !config) return;
    memset(hist, 0, sizeof(*hist));

    int nx = config->histogram_bins_x;
    int ny = config->histogram_bins_y;
    if (nx > EYE_HISTOGRAM_BINS_X) nx = EYE_HISTOGRAM_BINS_X;
    if (ny > EYE_HISTOGRAM_BINS_Y) ny = EYE_HISTOGRAM_BINS_Y;

    hist->nx = nx;
    hist->ny = ny;

    /* Set up time bin edges: uniformly spaced over [0, 1) UI */
    for (int i = 0; i <= nx; i++) {
        hist->x_edges[i] = (double)i / (double)nx;
    }

    /* Set up voltage bin edges: uniformly spaced over [v_min, v_max] */
    double v_range = config->histogram_v_max_mv - config->histogram_v_min_mv;
    for (int i = 0; i <= ny; i++) {
        hist->y_edges[i] = config->histogram_v_min_mv
                         + v_range * (double)i / (double)ny;
    }

    hist->total_samples = 0;
}

void eye_diagram_histogram_add_sample(eye_diagram_histogram_t *hist,
                                       double time_offset_ui,
                                       double voltage_mv) {
    if (!hist || hist->nx == 0 || hist->ny == 0) return;

    /* Normalize time to [0, 1) range */
    double t = fmod(time_offset_ui, 1.0);
    if (t < 0.0) t += 1.0;

    int ix = find_bin(hist->x_edges, hist->nx, t);
    int iy = find_bin(hist->y_edges, hist->ny, voltage_mv);

    if (ix >= 0 && ix < hist->nx && iy >= 0 && iy < hist->ny) {
        hist->bins[ix][iy]++;
        hist->total_samples++;
    }
}

/* ─── L2: Full Eye Diagram Computation ──────────────────────────────────── */

void eye_diagram_compute(const double *samples, size_t num_samples,
                          double samples_per_ui,
                          const eye_diagram_config_t *config,
                          eye_diagram_result_t *result) {
    if (!samples || num_samples < 100 || !config || !result) {
        if (result) memset(result, 0, sizeof(*result));
        return;
    }

    memset(result, 0, sizeof(*result));

    /* Build a histogram first */
    eye_diagram_histogram_t hist;
    eye_diagram_histogram_init(&hist, config);

    size_t max_samples = config->accumulate_count;
    if (max_samples > num_samples) max_samples = num_samples;

    for (size_t i = 0; i < max_samples; i++) {
        double t_ui = (double)i / samples_per_ui;
        eye_diagram_histogram_add_sample(&hist, t_ui, samples[i]);
    }

    /* Extract results from histogram */
    eye_diagram_compute_from_histogram(&hist, config, result);
}

void eye_diagram_compute_from_histogram(const eye_diagram_histogram_t *hist,
                                         const eye_diagram_config_t *config,
                                         eye_diagram_result_t *result) {
    if (!hist || !config || !result) return;
    if (hist->total_samples < 100) {
        memset(result, 0, sizeof(*result));
        return;
    }

    memset(result, 0, sizeof(*result));

    double ui_ps = config->bit_period_ps;

    /* ── Find vertical distribution at eye center (t ≈ 0.5 UI) ── */
    int center_x = hist->nx / 2;  /* ~0.5 UI */

    /* Accumulate voltage samples at eye center */
    /* Allocate enough space for all samples (worst case) */
    size_t alloc_size = hist->total_samples;
    if (alloc_size < 100) alloc_size = 100;
    double *v_center = malloc(alloc_size * sizeof(double));
    if (!v_center) return;
    size_t v_center_count = 0;
    size_t total_count = 0;

    for (int iy = 0; iy < hist->ny; iy++) {
        /* Width of 10% around center for statistics */
        for (int ix = center_x - hist->nx / 20; ix <= center_x + hist->nx / 20; ix++) {
            int ii = (ix + hist->nx) % hist->nx;
            uint64_t count = hist->bins[ii][iy];
            for (uint64_t k = 0; k < count && v_center_count < alloc_size; k++) {
                v_center[v_center_count++] = (hist->y_edges[iy] + hist->y_edges[iy + 1]) / 2.0;
            }
            total_count += count;
        }
    }

    if (v_center_count < 10) {
        free(v_center);
        /* Not enough data at center */
        return;
    }

    /* Sort voltages to find level separation */
    double *v_sorted = malloc(v_center_count * sizeof(double));
    if (!v_sorted) { free(v_center); return; }
    memcpy(v_sorted, v_center, v_center_count * sizeof(double));
    qsort(v_sorted, v_center_count, sizeof(double), compare_double_asc);

    /* Find the midpoint between low and high levels
     * Use K-means-like approach: split at median */
    double v_min = v_sorted[0];
    double v_max = v_sorted[v_center_count - 1];
    double v_mid = (v_min + v_max) / 2.0;

    /* Compute statistics for each level */
    double *level1 = malloc(v_center_count * sizeof(double));
    double *level0 = malloc(v_center_count * sizeof(double));
    if (!level1 || !level0) {
        free(level1); free(level0); free(v_sorted); free(v_center);
        return;
    }
    size_t n1 = 0, n0 = 0;

    for (size_t i = 0; i < v_center_count; i++) {
        if (v_center[i] > v_mid) level1[n1++] = v_center[i];
        else level0[n0++] = v_center[i];
    }

    free(v_center);
    free(v_sorted);

    /* Compute level statistics */
    double mu1 = 0.0, sigma1 = 0.0;
    double mu0 = 0.0, sigma0 = 0.0;

    if (n1 >= 2) compute_mean_sigma(level1, n1, &mu1, &sigma1);
    if (n0 >= 2) compute_mean_sigma(level0, n0, &mu0, &sigma0);

    free(level1);
    free(level0);

    /* ── Eye Amplitude ── */
    result->eye_amplitude_mv = mu1 - mu0;
    if (result->eye_amplitude_mv < 0.0) {
        /* Swap if levels reversed */
        double tmp;
        tmp = mu1; mu1 = mu0; mu0 = tmp;
        tmp = sigma1; sigma1 = sigma0; sigma0 = tmp;
        result->eye_amplitude_mv = mu1 - mu0;
    }

    /* ── Eye Height (at center, 3-sigma margin) ── */
    result->eye_height_mv = (mu1 - 3.0 * sigma1) - (mu0 + 3.0 * sigma0);
    if (result->eye_height_mv < 0.0) result->eye_height_mv = 0.0;

    /* ── Level means and sigmas ── */
    result->level_one_mean_mv  = mu1;
    result->level_zero_mean_mv = mu0;
    result->level_one_sigma_mv  = sigma1;
    result->level_zero_sigma_mv = sigma0;

    /* ── Q-factor: Q = (μ₁ - μ₀) / (σ₁ + σ₀) ── */
    if ((sigma1 + sigma0) > 1e-15) {
        result->q_factor = (mu1 - mu0) / (sigma1 + sigma0);
    }

    /* ── SNR: SNR_dB = 10·log10(eye_height²/(σ₁²+σ₀²)) ── */
    double noise_power = sigma1 * sigma1 + sigma0 * sigma0;
    if (noise_power > 1e-15 && result->eye_height_mv > 0.0) {
        result->snr_db = 10.0 * log10(result->eye_height_mv
                                       * result->eye_height_mv / noise_power);
    }

    /* ── Extinction Ratio ── */
    if (mu0 > 1e-15) {
        result->extinction_ratio_lin = mu1 / mu0;
        result->extinction_ratio_db  = 10.0 * log10(mu1 / mu0);
    }

    /* ── Vertical Closure ── */
    if (result->eye_amplitude_mv > 1e-15) {
        result->vertical_closure_pct = 100.0
            * (1.0 - result->eye_height_mv / result->eye_amplitude_mv);
    }

    /* ── Eye Width: find time points where voltage at crossing is open ── */
    double v_cross = (mu1 + mu0) / 2.0;  /* 50% crossing level */
    int iy_cross = find_bin(hist->y_edges, hist->ny, v_cross);

    /* Scan columns at crossing voltage to find open region */
    int left_open = -1, right_open = -1;
    uint64_t threshold_count = hist->total_samples / 100;  /* 1% threshold */

    /* Color/persistence data at crossing — find the "open" bins */
    for (int ix = 0; ix < hist->nx; ix++) {
        uint64_t count = hist->bins[ix][iy_cross];
        if (count < threshold_count) {
            if (left_open < 0) left_open = ix;
            right_open = ix;
        }
    }

    if (left_open >= 0 && right_open >= 0 && right_open >= left_open) {
        result->eye_width_ui = (double)(right_open - left_open) / (double)hist->nx;
        result->eye_width_ps = result->eye_width_ui * ui_ps;
        result->horizontal_closure_pct = 100.0 * (1.0 - result->eye_width_ui);
    }

    /* ── Jitter at crossing ── */
    result->rms_jitter_at_crossing_ps =
        eye_diagram_jitter_estimate(hist, config);

    result->eye_height_db = (result->eye_amplitude_mv > 0.0)
        ? 20.0 * log10(result->eye_amplitude_mv / 1.0)
        : 0.0;
}

/* ─── L2: Individual Eye Metrics ────────────────────────────────────────── */

double eye_diagram_eye_height(const eye_sample_t *samples, size_t num_samples,
                               const eye_diagram_config_t *config) {
    if (!samples || num_samples < 10 || !config) return -1.0;

    double *v_center = malloc(num_samples * sizeof(double));
    if (!v_center) return -1.0;
    size_t n = 0;

    /* Collect samples near center of UI (0.4 to 0.6 UI) */
    for (size_t i = 0; i < num_samples; i++) {
        double t_ui = fmod(samples[i].time_offset_ps / config->bit_period_ps, 1.0);
        if (t_ui < 0.0) t_ui += 1.0;
        if (t_ui > 0.4 && t_ui < 0.6) {
            v_center[n++] = samples[i].voltage_mv;
        }
    }

    if (n < 10) { free(v_center); return -1.0; }

    /* Sort and find split point */
    qsort(v_center, n, sizeof(double), compare_double_asc);
    double v_mid = (v_center[0] + v_center[n - 1]) / 2.0;

    /* Split into 1 and 0 levels */
    double *level1 = malloc(n * sizeof(double));
    double *level0 = malloc(n * sizeof(double));
    size_t n1 = 0, n0 = 0;

    for (size_t i = 0; i < n; i++) {
        if (v_center[i] > v_mid) level1[n1++] = v_center[i];
        else level0[n0++] = v_center[i];
    }
    free(v_center);

    double mu1, sigma1, mu0, sigma0;
    compute_mean_sigma(level1, n1, &mu1, &sigma1);
    compute_mean_sigma(level0, n0, &mu0, &sigma0);
    free(level1); free(level0);

    /* Eye height = (μ₁ - 3σ₁) - (μ₀ + 3σ₀) */
    double height = (mu1 - 3.0 * sigma1) - (mu0 + 3.0 * sigma0);
    return (height > 0.0) ? height : 0.0;
}

double eye_diagram_eye_width(const eye_sample_t *samples, size_t num_samples,
                              const eye_diagram_config_t *config) {
    if (!samples || num_samples < 100 || !config) return 0.0;

    double ui_ps = config->bit_period_ps;
    double v_mid = config->trigger_level_mv;

    /* Determine crossing voltage if not set */
    if (v_mid == 0.0) {
        double sum = 0.0;
        for (size_t i = 0; i < num_samples; i++) sum += samples[i].voltage_mv;
        v_mid = sum / (double)num_samples;
    }

    /* Collect crossing times */
    double *cross_times = malloc(num_samples * sizeof(double));
    if (!cross_times) return 0.0;
    size_t nc = 0;

    for (size_t i = 1; i < num_samples; i++) {
        double v0 = samples[i - 1].voltage_mv;
        double v1 = samples[i].voltage_mv;
        /* Detect crossing of v_mid */
        if ((v0 - v_mid) * (v1 - v_mid) < 0.0) {
            double t0_ui = fmod(samples[i - 1].time_offset_ps / ui_ps, 1.0);
            double t1_ui = fmod(samples[i].time_offset_ps / ui_ps, 1.0);
            if (t0_ui < 0.0) t0_ui += 1.0;
            if (t1_ui < 0.0) t1_ui += 1.0;
            /* Linear interpolation for crossing time */
            double frac = (v_mid - v0) / (v1 - v0);
            double t_cross = t0_ui + frac * (t1_ui - t0_ui);
            if (t_cross >= 0.0 && t_cross <= 1.0) {
                cross_times[nc++] = t_cross;
            }
        }
    }

    if (nc < 20) { free(cross_times); return 0.0; }

    /* The eye width is 1.0 UI minus the peak-to-peak crossing jitter */
    qsort(cross_times, nc, sizeof(double), compare_double_asc);
    double min_t = cross_times[0];
    double max_t = cross_times[nc - 1];

    /* For NRZ, crossings occur at ~0 UI and ~1 UI */
    /* Width = 1 - (max - min) if crossings clustered near 0 and 1 */
    double spread = max_t - min_t;
    double eye_width = 1.0 - spread;
    if (eye_width < 0.0) eye_width = 0.0;

    free(cross_times);
    return eye_width;
}

double eye_diagram_rise_time(const eye_sample_t *samples, size_t num_samples,
                              double bit_period_ps, double amplitude_mv) {
    (void)bit_period_ps; /* Reserved for future UI-based windowing */
    if (!samples || num_samples < 10 || amplitude_mv <= 0.0) return 0.0;

    double lo_thresh = 0.20 * amplitude_mv;
    double hi_thresh = 0.80 * amplitude_mv;
    double total_rise = 0.0;
    int n_rise = 0;

    for (size_t i = 1; i < num_samples; i++) {
        double v0 = samples[i - 1].voltage_mv;
        double v1 = samples[i].voltage_mv;

        /* Rising edge: from low to high */
        if (v1 > v0 && v0 < lo_thresh && v1 > hi_thresh) {
            /* Linear interpolation for 20% and 80% crossing */
            double t0_ps = samples[i - 1].time_offset_ps;
            double t1_ps = samples[i].time_offset_ps;
            double dt = t1_ps - t0_ps;
            double dv = v1 - v0;

            double t_lo = t0_ps + (lo_thresh - v0) * dt / dv;
            double t_hi = t0_ps + (hi_thresh - v0) * dt / dv;

            total_rise += (t_hi - t_lo);
            n_rise++;
        }
    }

    return (n_rise > 0) ? total_rise / (double)n_rise : 0.0;
}

double eye_diagram_fall_time(const eye_sample_t *samples, size_t num_samples,
                              double bit_period_ps, double amplitude_mv) {
    (void)bit_period_ps; /* Reserved for future UI-based windowing */
    if (!samples || num_samples < 10 || amplitude_mv <= 0.0) return 0.0;

    double hi_thresh = 0.80 * amplitude_mv;
    double lo_thresh = 0.20 * amplitude_mv;
    double total_fall = 0.0;
    int n_fall = 0;

    for (size_t i = 1; i < num_samples; i++) {
        double v0 = samples[i - 1].voltage_mv;
        double v1 = samples[i].voltage_mv;

        /* Falling edge: from high to low */
        if (v1 < v0 && v0 > hi_thresh && v1 < lo_thresh) {
            double t0_ps = samples[i - 1].time_offset_ps;
            double t1_ps = samples[i].time_offset_ps;
            double dt = t1_ps - t0_ps;
            double dv = v1 - v0;

            double t_hi = t0_ps + (hi_thresh - v0) * dt / dv;
            double t_lo = t0_ps + (lo_thresh - v0) * dt / dv;

            total_fall += (t_lo - t_hi);
            n_fall++;
        }
    }

    return (n_fall > 0) ? total_fall / (double)n_fall : 0.0;
}

double eye_diagram_crossing_percent(const eye_sample_t *samples,
                                     size_t num_samples,
                                     double level_one_mv,
                                     double level_zero_mv) {
    if (!samples || num_samples < 10) return 50.0;

    double amplitude = level_one_mv - level_zero_mv;
    if (amplitude <= 0.0) return 50.0;

    /* Find average crossing voltage */
    double sum_cross = 0.0;
    int n_cross = 0;

    for (size_t i = 1; i < num_samples; i++) {
        double v0 = samples[i - 1].voltage_mv;
        double v1 = samples[i].voltage_mv;
        /* Detect any zero-crossing type transition */
        if ((v0 - level_zero_mv) * (v1 - level_zero_mv) < 0.0
            || (v0 - level_one_mv) * (v1 - level_one_mv) < 0.0) {
            /* Use the actual voltage at crossing (approximate) */
            sum_cross += (v0 + v1) / 2.0;
            n_cross++;
        }
    }

    if (n_cross == 0) return 50.0;

    double v_cross_mean = sum_cross / (double)n_cross;
    double pct = 100.0 * (v_cross_mean - level_zero_mv) / amplitude;
    return pct;
}

double eye_diagram_q_factor(const eye_sample_t *samples, size_t num_samples,
                             const eye_diagram_config_t *config) {
    if (!samples || num_samples < 100 || !config) return 0.0;

    double ui_ps = config->bit_period_ps;
    double *v1 = malloc(num_samples * sizeof(double));
    double *v0 = malloc(num_samples * sizeof(double));
    if (!v1 || !v0) { free(v1); free(v0); return 0.0; }
    size_t n1 = 0, n0 = 0;

    /* Collect samples at eye center */
    for (size_t i = 0; i < num_samples; i++) {
        double t_ui = fmod(samples[i].time_offset_ps / ui_ps, 1.0);
        if (t_ui < 0.0) t_ui += 1.0;
        if (t_ui > 0.4 && t_ui < 0.6) {
            /* Simple threshold at 0 mV */
            if (samples[i].voltage_mv > 0.0) {
                v1[n1++] = samples[i].voltage_mv;
            } else {
                v0[n0++] = samples[i].voltage_mv;
            }
        }
    }

    if (n1 < 10 || n0 < 10) { free(v1); free(v0); return 0.0; }

    double mu1, sigma1, mu0, sigma0;
    compute_mean_sigma(v1, n1, &mu1, &sigma1);
    compute_mean_sigma(v0, n0, &mu0, &sigma0);
    free(v1); free(v0);

    if ((sigma1 + sigma0) < 1e-15) return 1000.0; /* Infinite Q */
    return (mu1 - mu0) / (sigma1 + sigma0);
}

double eye_diagram_extinction_ratio(const eye_sample_t *samples,
                                     size_t num_samples,
                                     const eye_diagram_config_t *config) {
    if (!samples || num_samples < 100 || !config) return 0.0;

    double ui_ps = config->bit_period_ps;
    double sum1 = 0.0, sum0 = 0.0;
    size_t n1 = 0, n0 = 0;

    for (size_t i = 0; i < num_samples; i++) {
        double t_ui = fmod(samples[i].time_offset_ps / ui_ps, 1.0);
        if (t_ui < 0.0) t_ui += 1.0;
        if (t_ui > 0.4 && t_ui < 0.6) {
            if (samples[i].voltage_mv > 0.0) {
                sum1 += samples[i].voltage_mv;
                n1++;
            } else {
                sum0 += samples[i].voltage_mv;
                n0++;
            }
        }
    }

    if (n1 == 0 || n0 == 0) return 0.0;
    double p1 = sum1 / (double)n1;
    double p0 = sum0 / (double)n0;
    if (p0 < 1e-15) return 100.0; /* Very high ER */
    return 10.0 * log10(p1 / p0);
}

double eye_diagram_snr(const eye_diagram_result_t *result) {
    if (!result) return 0.0;
    double noise = result->level_one_sigma_mv * result->level_one_sigma_mv
                 + result->level_zero_sigma_mv * result->level_zero_sigma_mv;
    if (noise < 1e-15) return 100.0;
    return 10.0 * log10(result->eye_amplitude_mv * result->eye_amplitude_mv
                          / noise);
}

/* ─── L5: Eye Mask Testing (Ray-Casting Algorithm) ──────────────────────── */

int eye_diagram_mask_test(const eye_diagram_histogram_t *hist,
                           const eye_mask_t *mask,
                           double margin_mv) {
    if (!hist || !mask || mask->num_vertices < 3) return 1; /* No mask = pass */

    /* Check each histogram bin — if any occupied bin falls inside the mask
     * polygon (with margin), it's a violation. */
    for (int ix = 0; ix < hist->nx; ix++) {
        for (int iy = 0; iy < hist->ny; iy++) {
            if (hist->bins[ix][iy] == 0) continue;

            double x = (hist->x_edges[ix] + hist->x_edges[ix + 1]) / 2.0;
            double y = (hist->y_edges[iy] + hist->y_edges[iy + 1]) / 2.0;

            /* Ray-casting point-in-polygon test */
            int inside = 0;
            for (int j = 0; j < mask->num_vertices; j++) {
                int k = (j + 1) % mask->num_vertices;
                double xj = mask->vertices[j].time_ui;
                double yj = mask->vertices[j].voltage_mv;
                double xk = mask->vertices[k].time_ui;
                double yk = mask->vertices[k].voltage_mv;

                /* Expand mask by margin (shrink forbidden region) */
                /* For simplicity, check if point is inside polygon */
                if (((yj > y) != (yk > y))
                    && (x < (xk - xj) * (y - yj) / (yk - yj) + xj)) {
                    inside = !inside;
                }
            }

            if (inside) {
                /* Check margin: is the point deep inside? */
                /* Simple check: distance from polygon edge */
                int margin_ok = 1;
                for (int j = 0; j < mask->num_vertices; j++) {
                    int k = (j + 1) % mask->num_vertices;
                    double dx = mask->vertices[k].time_ui
                               - mask->vertices[j].time_ui;
                    double dy = mask->vertices[k].voltage_mv
                               - mask->vertices[j].voltage_mv;
                    double len = sqrt(dx * dx + dy * dy);
                    if (len > 1e-15) {
                        /* Distance from point to line segment */
                        double cross = fabs((x - mask->vertices[j].time_ui) * dy
                                           - (y - mask->vertices[j].voltage_mv) * dx);
                        double dist = cross / len;
                        /* Convert time distance to approximate voltage equivalent */
                        if (dist * 500.0 < margin_mv) {
                            margin_ok = 0;
                            break;
                        }
                    }
                }
                if (margin_ok) return 0; /* Violation */
            }
        }
    }
    return 1; /* Pass */
}

/* ─── L6: Standard Mask Definitions ─────────────────────────────────────── */

int eye_diagram_mask_create(const char *standard_name,
                             double bit_rate_gbps,
                             eye_mask_t *mask) {
    if (!standard_name || !mask) return -1;
    memset(mask, 0, sizeof(*mask));
    strncpy(mask->standard, standard_name, sizeof(mask->standard) - 1);
    mask->bit_rate_gbps = bit_rate_gbps;

    /* PCI Express 3.0 mask (8 GT/s) */
    if (strcmp(standard_name, "PCIe3") == 0) {
        /* Simplifed PCIe 3.0 eye mask (hexagonal forbidden region) */
        /* Forbidden region at center */
        mask->vertices[0].time_ui = 0.30; mask->vertices[0].voltage_mv = -75.0;
        mask->vertices[1].time_ui = 0.70; mask->vertices[1].voltage_mv = -75.0;
        mask->vertices[2].time_ui = 0.70; mask->vertices[2].voltage_mv =  75.0;
        mask->vertices[3].time_ui = 0.30; mask->vertices[3].voltage_mv =  75.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 10.0;
        return 0;
    }

    /* USB 3.2 Gen 1 (5 Gbps) */
    if (strcmp(standard_name, "USB3") == 0) {
        mask->vertices[0].time_ui = 0.35; mask->vertices[0].voltage_mv = -100.0;
        mask->vertices[1].time_ui = 0.65; mask->vertices[1].voltage_mv = -100.0;
        mask->vertices[2].time_ui = 0.65; mask->vertices[2].voltage_mv =  100.0;
        mask->vertices[3].time_ui = 0.35; mask->vertices[3].voltage_mv =  100.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 15.0;
        return 0;
    }

    /* 10G Ethernet (10GBASE-KR) */
    if (strcmp(standard_name, "10Ge") == 0) {
        mask->vertices[0].time_ui = 0.25; mask->vertices[0].voltage_mv = -150.0;
        mask->vertices[1].time_ui = 0.75; mask->vertices[1].voltage_mv = -150.0;
        mask->vertices[2].time_ui = 0.75; mask->vertices[2].voltage_mv =  150.0;
        mask->vertices[3].time_ui = 0.25; mask->vertices[3].voltage_mv =  150.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 10.0;
        return 0;
    }

    /* 25G Ethernet */
    if (strcmp(standard_name, "25Ge") == 0) {
        mask->vertices[0].time_ui = 0.30; mask->vertices[0].voltage_mv = -60.0;
        mask->vertices[1].time_ui = 0.70; mask->vertices[1].voltage_mv = -60.0;
        mask->vertices[2].time_ui = 0.70; mask->vertices[2].voltage_mv =  60.0;
        mask->vertices[3].time_ui = 0.30; mask->vertices[3].voltage_mv =  60.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 10.0;
        return 0;
    }

    /* PCI Express 4.0 (16 GT/s) */
    if (strcmp(standard_name, "PCIe4") == 0) {
        mask->vertices[0].time_ui = 0.35; mask->vertices[0].voltage_mv = -50.0;
        mask->vertices[1].time_ui = 0.65; mask->vertices[1].voltage_mv = -50.0;
        mask->vertices[2].time_ui = 0.65; mask->vertices[2].voltage_mv =  50.0;
        mask->vertices[3].time_ui = 0.35; mask->vertices[3].voltage_mv =  50.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 5.0;
        return 0;
    }

    /* USB4 (20 Gbps) */
    if (strcmp(standard_name, "USB4") == 0) {
        mask->vertices[0].time_ui = 0.30; mask->vertices[0].voltage_mv = -40.0;
        mask->vertices[1].time_ui = 0.70; mask->vertices[1].voltage_mv = -40.0;
        mask->vertices[2].time_ui = 0.70; mask->vertices[2].voltage_mv =  40.0;
        mask->vertices[3].time_ui = 0.30; mask->vertices[3].voltage_mv =  40.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 10.0;
        return 0;
    }

    /* 100G Ethernet (100GBASE-CR4/KR4) */
    if (strcmp(standard_name, "100Ge") == 0) {
        mask->vertices[0].time_ui = 0.35; mask->vertices[0].voltage_mv = -30.0;
        mask->vertices[1].time_ui = 0.65; mask->vertices[1].voltage_mv = -30.0;
        mask->vertices[2].time_ui = 0.65; mask->vertices[2].voltage_mv =  30.0;
        mask->vertices[3].time_ui = 0.35; mask->vertices[3].voltage_mv =  30.0;
        mask->num_vertices = 4;
        mask->mask_margin_pct = 5.0;
        return 0;
    }

    return -1; /* Standard not recognized */
}

/* ─── L5: Jitter and Noise Estimation from Histogram ────────────────────── */

double eye_diagram_jitter_estimate(const eye_diagram_histogram_t *hist,
                                    const eye_diagram_config_t *config) {
    if (!hist || !config || hist->total_samples < 100) return 0.0;

    /* At the 50% crossing voltage, the histogram width gives jitter estimate.
     * We scan the middle voltage bin to find the time spread. */
    double v_mid = (config->histogram_v_min_mv + config->histogram_v_max_mv)
                   / 2.0;
    int iy_mid = find_bin(hist->y_edges, hist->ny, v_mid);

    /* Find non-zero bins near crossing voltage */
    int first_ix = hist->nx, last_ix = -1;
    uint64_t threshold = hist->total_samples / 500; /* 0.2% threshold */

    for (int ix = 0; ix < hist->nx; ix++) {
        uint64_t total_near_cross = 0;
        /* Sum bins near the crossing voltage */
        for (int dy = -5; dy <= 5; dy++) {
            int iy = iy_mid + dy;
            if (iy >= 0 && iy < hist->ny) {
                total_near_cross += hist->bins[ix][iy];
            }
        }
        if (total_near_cross > threshold) {
            if (first_ix == hist->nx) first_ix = ix;
            last_ix = ix;
        }
    }

    if (first_ix >= last_ix) return 0.0;

    double width_ui = (double)(last_ix - first_ix) / (double)hist->nx;
    double rms_jitter_ps = width_ui * config->bit_period_ps / 6.0; /* ±3σ rule */
    return rms_jitter_ps;
}

double eye_diagram_vertical_closure(const eye_diagram_result_t *result) {
    if (!result || result->eye_amplitude_mv <= 0.0) return 100.0;
    return 100.0 * (1.0 - result->eye_height_mv / result->eye_amplitude_mv);
}

double eye_diagram_horizontal_closure(const eye_diagram_result_t *result) {
    if (!result) return 100.0;
    return result->horizontal_closure_pct;
}

/* ─── Report Generation ─────────────────────────────────────────────────── */

int eye_diagram_report(const eye_diagram_result_t *result,
                        const eye_mask_t *mask, int mask_pass,
                        char *buffer, size_t buf_size) {
    if (!result || !buffer || buf_size == 0) return 0;

    return snprintf(buffer, buf_size,
        "══════ Eye Diagram Report ══════\n"
        "  Eye Amplitude:       %8.2f mV\n"
        "  Eye Height (3σ):     %8.2f mV\n"
        "  Eye Width:           %8.2f ps (%6.2f%% UI)\n"
        "  Level 1 (mean ± σ):  %8.2f ± %6.2f mV\n"
        "  Level 0 (mean ± σ):  %8.2f ± %6.2f mV\n"
        "  Q-Factor:            %8.2f\n"
        "  SNR:                 %8.2f dB\n"
        "  Extinction Ratio:    %8.2f dB\n"
        "  Crossing %%:           %8.2f %%\n"
        "  RMS Rise Time:       %8.2f ps\n"
        "  RMS Fall Time:       %8.2f ps\n"
        "  Vert. Closure:       %8.2f %%\n"
        "  Horiz. Closure:      %8.2f %%\n"
        "  Jitter at Crossing:  %8.2f ps RMS\n"
        "%s"
        "  Mask Test:           %s\n"
        "════════════════════════════════\n",
        result->eye_amplitude_mv,
        result->eye_height_mv,
        result->eye_width_ps, result->eye_width_ui * 100.0,
        result->level_one_mean_mv, result->level_one_sigma_mv,
        result->level_zero_mean_mv, result->level_zero_sigma_mv,
        result->q_factor,
        result->snr_db,
        result->extinction_ratio_db,
        result->crossing_percent,
        result->rise_time_ps,
        result->fall_time_ps,
        result->vertical_closure_pct,
        result->horizontal_closure_pct,
        result->rms_jitter_at_crossing_ps,
        mask ? "" : "  Mask:                not specified\n",
        mask_pass ? "PASS ✅" : "FAIL ❌"
    );
}

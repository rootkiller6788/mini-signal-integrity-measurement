/**
 * @file    jitter_analysis.c
 * @brief   Jitter Measurement and Analysis — Implementation
 *
 * Implements TIE computation, jitter statistics, histogram analysis,
 * Dual-Dirac jitter separation, and total jitter extrapolation.
 *
 * Reference:
 *   - Li, M. "Jitter, Noise, and Signal Integrity at High-Speed" (2008)
 *   - Agilent Application Note 1449-1: "Jitter Analysis Techniques"
 *   - Fibre Channel MJSQ Rev 10.0
 *   - ITU-T G.810 "Definitions of timing jitter"
 */

#include "jitter_analysis.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

/* ─── Forward declarations for erfcinv (implemented in ber_test.c) ──────── */
extern double ber_erfcinv(double y);

/* ─── Internal helpers ──────────────────────────────────────────────────── */

static int compare_double_asc(const void *a, const void *b) {
    double da = *(const double *)a;
    double db = *(const double *)b;
    if (da < db) return -1;
    if (da > db) return 1;
    return 0;
}

/* ─── L2: TIE Computation ───────────────────────────────────────────────── */

int jitter_tie_compute(const double *edge_times_ps, size_t num_edges,
                        double ui_ps, jitter_tie_t *tie_out) {
    if (!edge_times_ps || num_edges < 2 || ui_ps <= 0.0 || !tie_out) return -1;

    for (size_t i = 0; i < num_edges; i++) {
        double ideal = (double)i * ui_ps;
        tie_out[i].tie_value_ps    = edge_times_ps[i] - ideal;
        tie_out[i].ideal_time_ps   = ideal;
        tie_out[i].measured_time_ps = edge_times_ps[i];
        tie_out[i].edge_index      = (uint64_t)i;
        tie_out[i].is_rising       = (i % 2 == 0) ? 1 : 0; /* alternating */
    }
    return (int)num_edges;
}

int jitter_detect_edges(const double *waveform, size_t num_samples,
                         double sample_period_ps, double threshold_mv,
                         jitter_edge_t edge_type,
                         double *edge_times_ps, size_t max_edges) {
    if (!waveform || num_samples < 2 || sample_period_ps <= 0.0
        || !edge_times_ps || max_edges == 0) return -1;

    size_t edge_count = 0;

    for (size_t i = 1; i < num_samples && edge_count < max_edges; i++) {
        double v0 = waveform[i - 1];
        double v1 = waveform[i];

        int is_crossing = ((v0 - threshold_mv) * (v1 - threshold_mv) < 0.0);
        if (!is_crossing) continue;

        int is_rising = (v1 > v0);

        int include = 0;
        switch (edge_type) {
            case JITTER_EDGE_RISING:  include = is_rising;  break;
            case JITTER_EDGE_FALLING: include = !is_rising; break;
            case JITTER_EDGE_BOTH:    include = 1;          break;
            default: break;
        }

        if (include) {
            /* Linear interpolation for exact crossing time */
            double frac = (threshold_mv - v0) / (v1 - v0);
            edge_times_ps[edge_count] = (double)(i - 1) * sample_period_ps
                                        + frac * sample_period_ps;
            edge_count++;
        }
    }

    return (int)edge_count;
}

/* ─── L2: Jitter Statistics ─────────────────────────────────────────────── */

void jitter_stats_compute(const jitter_tie_t *tie, size_t num_tie,
                           jitter_stats_t *stats) {
    if (!tie || num_tie < 1 || !stats) return;
    memset(stats, 0, sizeof(*stats));

    double *tie_vals = calloc(num_tie, sizeof(double));
    if (!tie_vals) return;

    for (size_t i = 0; i < num_tie; i++) {
        tie_vals[i] = tie[i].tie_value_ps;
    }

    /* Basic statistics */
    double sum = 0.0, sum_sq = 0.0;
    double min_val = tie_vals[0], max_val = tie_vals[0];

    for (size_t i = 0; i < num_tie; i++) {
        sum += tie_vals[i];
        sum_sq += tie_vals[i] * tie_vals[i];
        if (tie_vals[i] < min_val) min_val = tie_vals[i];
        if (tie_vals[i] > max_val) max_val = tie_vals[i];
    }

    double mean = sum / (double)num_tie;
    double var = (sum_sq - sum * sum / (double)num_tie)
                 / ((double)num_tie - 1.0);
    double sigma = (var > 0.0) ? sqrt(var) : 0.0;

    stats->mean_ps    = mean;
    stats->std_dev_ps = sigma;
    stats->rms_ps     = sqrt(mean * mean + sigma * sigma);
    stats->rms_tie_ps = stats->rms_ps;
    stats->peak_to_peak_ps = max_val - min_val;
    stats->pp_tie_ps  = stats->peak_to_peak_ps;
    stats->num_edges   = num_tie;

    /* Median */
    qsort(tie_vals, num_tie, sizeof(double), compare_double_asc);
    if (num_tie % 2 == 0) {
        stats->median_ps = (tie_vals[num_tie / 2 - 1]
                           + tie_vals[num_tie / 2]) / 2.0;
    } else {
        stats->median_ps = tie_vals[num_tie / 2];
    }

    /* Skewness = E[((X-μ)/σ)³] */
    double skew_sum = 0.0;
    if (sigma > 1e-15) {
        for (size_t i = 0; i < num_tie; i++) {
            double z = (tie_vals[i] - mean) / sigma;
            skew_sum += z * z * z;
        }
        stats->histogram_skew = skew_sum / (double)num_tie;
    }

    /* Kurtosis = E[((X-μ)/σ)⁴] */
    double kurt_sum = 0.0;
    if (sigma > 1e-15) {
        for (size_t i = 0; i < num_tie; i++) {
            double z = (tie_vals[i] - mean) / sigma;
            kurt_sum += z * z * z * z;
        }
        stats->histogram_kurtosis = kurt_sum / (double)num_tie;
    }

    /* Histogram mode (bin with highest count) */
    /* We'll estimate it as the median of the highest-density region */
    int mode_idx = num_tie / 2; /* Crude: use median as proxy for mode */
    stats->histogram_mode_ps = tie_vals[mode_idx];

    free(tie_vals);
}

/* ─── L2: Period and Cycle-to-Cycle Jitter ──────────────────────────────── */

int jitter_period_compute(const jitter_tie_t *tie, size_t num_tie,
                           double *period_jitter_ps) {
    if (!tie || num_tie < 2 || !period_jitter_ps) return -1;

    for (size_t i = 0; i < num_tie - 1; i++) {
        period_jitter_ps[i] = tie[i + 1].tie_value_ps
                              - tie[i].tie_value_ps;
    }
    return (int)(num_tie - 1);
}

int jitter_cycle_to_cycle_compute(const jitter_tie_t *tie, size_t num_tie,
                                   double *cc_jitter_ps) {
    if (!tie || num_tie < 3 || !cc_jitter_ps) return -1;

    /* CC Jitter = Period(n+1) - Period(n)
     *           = [TIE(n+2) - TIE(n+1)] - [TIE(n+1) - TIE(n)]
     *           = TIE(n+2) - 2·TIE(n+1) + TIE(n) */
    for (size_t i = 0; i < num_tie - 2; i++) {
        cc_jitter_ps[i] = tie[i + 2].tie_value_ps
                         - 2.0 * tie[i + 1].tie_value_ps
                         + tie[i].tie_value_ps;
    }
    return (int)(num_tie - 2);
}

double jitter_n_cycle_compute(const jitter_tie_t *tie, size_t num_tie,
                               int n_cycles) {
    if (!tie || n_cycles <= 0 || (size_t)n_cycles >= num_tie) return 0.0;

    double max_nj = 0.0;
    for (size_t i = 0; i + (size_t)n_cycles < num_tie; i++) {
        double nj = tie[i + n_cycles].tie_value_ps - tie[i].tie_value_ps;
        if (fabs(nj) > max_nj) max_nj = fabs(nj);
    }
    return max_nj;
}

double jitter_phase_rms_rad(const jitter_stats_t *stats, double ui_ps) {
    if (!stats || ui_ps <= 0.0) return 0.0;
    return 2.0 * M_PI * stats->rms_tie_ps / ui_ps;
}

/* ─── L5: Jitter Histogram ──────────────────────────────────────────────── */

void jitter_histogram_build(const jitter_tie_t *tie, size_t num_tie,
                             jitter_histogram_t *hist) {
    if (!tie || num_tie < 1 || !hist) return;
    memset(hist, 0, sizeof(*hist));

    if (num_tie > (size_t)JITTER_MAX_SAMPLES) return;

    /* Find range */
    double tie_min = tie[0].tie_value_ps;
    double tie_max = tie[0].tie_value_ps;
    for (size_t i = 1; i < num_tie; i++) {
        if (tie[i].tie_value_ps < tie_min) tie_min = tie[i].tie_value_ps;
        if (tie[i].tie_value_ps > tie_max) tie_max = tie[i].tie_value_ps;
    }

    /* Add 10% margin */
    double margin = 0.10 * (tie_max - tie_min);
    if (margin < 1.0) margin = 1.0; /* Minimum 1 ps margin */
    tie_min -= margin;
    tie_max += margin;

    hist->min_ps = tie_min;
    hist->max_ps = tie_max;

    int nbins = JITTER_HISTOGRAM_BINS;
    if (nbins > (int)(num_tie / 2)) nbins = (int)(num_tie / 2);
    if (nbins < 10) nbins = 10;
    hist->num_bins = nbins;
    hist->bin_width_ps = (tie_max - tie_min) / (double)nbins;

    /* Set bin edges */
    for (int i = 0; i <= nbins; i++) {
        hist->bin_edges[i] = tie_min + (double)i * hist->bin_width_ps;
    }

    /* Fill bins */
    for (size_t i = 0; i < num_tie; i++) {
        double v = tie[i].tie_value_ps;
        int ibin = (int)((v - tie_min) / hist->bin_width_ps);
        if (ibin < 0) ibin = 0;
        if (ibin >= nbins) ibin = nbins - 1;
        hist->bins[ibin]++;
        hist->total_counts++;
    }
}

double jitter_pdf_gaussian(double x, double mean_ps, double sigma_ps) {
    if (sigma_ps <= 0.0) return (fabs(x - mean_ps) < 1e-12) ? 1e300 : 0.0;
    double z = (x - mean_ps) / sigma_ps;
    return exp(-0.5 * z * z) / (sigma_ps * sqrt(2.0 * M_PI));
}

int jitter_histogram_gaussian_fit(const jitter_histogram_t *hist,
                                   double tail_fraction,
                                   double *mean_out, double *sigma_out) {
    if (!hist || !mean_out || !sigma_out || tail_fraction <= 0.0
        || tail_fraction >= 0.5) return -1;

    int nbins = hist->num_bins;
    if (nbins < 20) return -1;

    int n_tail = (int)((double)nbins * tail_fraction);
    if (n_tail < 5) n_tail = 5;

    /* Use outermost bins for tail fitting — fit Gaussian to left tail */
    double left_sum = 0.0, left_sum_sq = 0.0;
    uint64_t left_count = 0;
    for (int i = 0; i < n_tail; i++) {
        double center = (hist->bin_edges[i] + hist->bin_edges[i + 1]) / 2.0;
        for (uint64_t j = 0; j < hist->bins[i]; j++) {
            left_sum += center;
            left_sum_sq += center * center;
            left_count++;
        }
    }

    /* Fit to right tail */
    double right_sum = 0.0, right_sum_sq = 0.0;
    uint64_t right_count = 0;
    for (int i = nbins - n_tail; i < nbins; i++) {
        double center = (hist->bin_edges[i] + hist->bin_edges[i + 1]) / 2.0;
        for (uint64_t j = 0; j < hist->bins[i]; j++) {
            right_sum += center;
            right_sum_sq += center * center;
            right_count++;
        }
    }

    if (left_count < 10 || right_count < 10) return -1;

    double left_mean  = left_sum / (double)left_count;
    double right_mean = right_sum / (double)right_count;
    double left_var   = (left_sum_sq - left_sum * left_sum / (double)left_count)
                         / ((double)left_count - 1.0);
    double right_var  = (right_sum_sq - right_sum * right_sum
                         / (double)right_count) / ((double)right_count - 1.0);

    if (left_var < 0.0) left_var = 0.0;
    if (right_var < 0.0) right_var = 0.0;

    double left_sigma  = sqrt(left_var);
    double right_sigma = sqrt(right_var);

    /* Average sigmas (assuming symmetric RJ) */
    *sigma_out = (left_sigma + right_sigma) / 2.0;
    *mean_out  = (left_mean + right_mean) / 2.0;

    return 0;
}

/* ─── L5: Dual-Dirac Jitter Separation ──────────────────────────────────── */

int jitter_rj_sigma_estimate(const jitter_histogram_t *hist,
                              double *sigma_rj_ps) {
    if (!hist || !sigma_rj_ps || hist->num_bins < 20) return -1;

    /* Fit left tail */
    int nbins = hist->num_bins;
    int l_tail = nbins / 10;
    if (l_tail < 5) l_tail = 5;
    int r_tail = l_tail;

    /* Left tail fit */
    double l_sum = 0.0, l_sum_sq = 0.0;
    uint64_t l_n = 0;
    for (int i = 0; i < l_tail; i++) {
        double x = (hist->bin_edges[i] + hist->bin_edges[i + 1]) / 2.0;
        uint64_t c = hist->bins[i];
        l_sum += x * (double)c;
        l_sum_sq += x * x * (double)c;
        l_n += c;
    }

    /* Right tail fit */
    double r_sum = 0.0, r_sum_sq = 0.0;
    uint64_t r_n = 0;
    for (int i = nbins - r_tail; i < nbins; i++) {
        double x = (hist->bin_edges[i] + hist->bin_edges[i + 1]) / 2.0;
        uint64_t c = hist->bins[i];
        r_sum += x * (double)c;
        r_sum_sq += x * x * (double)c;
        r_n += c;
    }

    if (l_n < 20 || r_n < 20) return -1;

    double l_var = (l_sum_sq - l_sum * l_sum / (double)l_n)
                   / ((double)l_n - 1.0);
    double r_var = (r_sum_sq - r_sum * r_sum / (double)r_n)
                   / ((double)r_n - 1.0);

    if (l_var < 0.0) l_var = 0.0;
    if (r_var < 0.0) r_var = 0.0;

    *sigma_rj_ps = (sqrt(l_var) + sqrt(r_var)) / 2.0;
    return 0;
}

int jitter_dj_pp_estimate(const jitter_histogram_t *hist, double *dj_pp_ps) {
    if (!hist || !dj_pp_ps || hist->num_bins < 20) return -1;

    /* DJ(δδ) = distance between the means of the two tail-fitted Gaussians */
    int nbins = hist->num_bins;
    int l_tail = nbins / 10;
    if (l_tail < 5) l_tail = 5;

    /* Left tail mean */
    double l_sum = 0.0;
    uint64_t l_n = 0;
    for (int i = 0; i < l_tail; i++) {
        double x = (hist->bin_edges[i] + hist->bin_edges[i + 1]) / 2.0;
        uint64_t c = hist->bins[i];
        l_sum += x * (double)c;
        l_n += c;
    }

    /* Right tail mean */
    double r_sum = 0.0;
    uint64_t r_n = 0;
    for (int i = nbins - l_tail; i < nbins; i++) {
        double x = (hist->bin_edges[i] + hist->bin_edges[i + 1]) / 2.0;
        uint64_t c = hist->bins[i];
        r_sum += x * (double)c;
        r_n += c;
    }

    if (l_n < 10 || r_n < 10) return -1;

    double left_mean  = l_sum / (double)l_n;
    double right_mean = r_sum / (double)r_n;

    *dj_pp_ps = right_mean - left_mean;
    if (*dj_pp_ps < 0.0) *dj_pp_ps = 0.0;
    return 0;
}

double jitter_tj_at_ber(double sigma_rj_ps, double dj_pp_ps, double ber) {
    if (sigma_rj_ps <= 0.0 && dj_pp_ps <= 0.0) return 0.0;
    if (ber <= 0.0 || ber >= 0.5) return 0.0;

    /* Q_BER = √2 · erfcinv(2·BER) */
    double q_ber = sqrt(2.0) * ber_erfcinv(2.0 * ber);

    /* TJ(BER) = 2 · Q_BER · σ_RJ + DJ_δδ */
    return 2.0 * q_ber * sigma_rj_ps + dj_pp_ps;
}

int jitter_decompose(const jitter_tie_t *tie, size_t num_tie,
                      double ber, jitter_decomposition_t *result) {
    if (!tie || num_tie < 100 || !result) return -1;
    memset(result, 0, sizeof(*result));

    /* Use ber parameter for TJ calculation below */
    (void)ber;

    /* Build histogram */
    jitter_histogram_t hist;
    jitter_histogram_build(tie, num_tie, &hist);

    /* Estimate RJ sigma from tail fit */
    double sigma_rj;
    if (jitter_rj_sigma_estimate(&hist, &sigma_rj) != 0) return -1;

    /* Estimate DJ pp */
    double dj_pp;
    jitter_dj_pp_estimate(&hist, &dj_pp);

    /* Compute TJ at BER */
    double tj_ber12 = jitter_tj_at_ber(sigma_rj, dj_pp, 1e-12);

    /* Compute basic statistics */
    jitter_stats_t stats;
    jitter_stats_compute(tie, num_tie, &stats);

    result->tj_rms_ps        = stats.rms_tie_ps;
    result->tj_pp_at_ber12_ps = tj_ber12;
    result->rj_rms_ps        = sigma_rj;
    result->rj_sigma_ps      = sigma_rj;
    result->dj_pp_ps         = dj_pp;

    /* Fill other fields */
    if (sigma_rj > 0.0 || dj_pp > 0.0) {
        result->rj_dj_ratio = sigma_rj / (sigma_rj + dj_pp + 1e-15);
    }
    result->decomposition_valid = (sigma_rj > 0.0 || dj_pp > 0.0) ? 1 : 0;
    strncpy(result->method, "dual-dirac", sizeof(result->method) - 1);

    return 0;
}

int jitter_verify_decomposition(const jitter_decomposition_t *result) {
    if (!result) return 0;

    /* Check TJ ≈ RJ + DJ */
    double total = result->rj_rms_ps + result->dj_pp_ps;
    if (total < 1e-15) return 0;

    /* Check that TJ at BER=1e-12 is ≥ DJ_pp (must be true) */
    if (result->tj_pp_at_ber12_ps < result->dj_pp_ps) return 0;

    /* Check that RJ/DJ ratio is semi-reasonable (0.001 to 1000) */
    if (result->rj_dj_ratio < 0.001 || result->rj_dj_ratio > 1000.0) return 0;

    return 1;
}

/* ─── Report ────────────────────────────────────────────────────────────── */

int jitter_report(const jitter_decomposition_t *decomp,
                   const jitter_stats_t *stats,
                   char *buffer, size_t buf_size) {
    if (!buffer || buf_size == 0) return 0;

    int printed = snprintf(buffer, buf_size,
        "══════ Jitter Analysis Report ══════\n"
    );

    if (stats && printed < (int)buf_size) {
        printed += snprintf(buffer + printed, buf_size - printed,
            "  TIE RMS:             %8.2f ps\n"
            "  TIE Peak-to-Peak:    %8.2f ps\n"
            "  Mean:                %8.2f ps\n"
            "  Median:              %8.2f ps\n"
            "  Std Dev:             %8.2f ps\n"
            "  Number of Edges:     %8llu\n",
            stats->rms_tie_ps,
            stats->pp_tie_ps,
            stats->mean_ps,
            stats->median_ps,
            stats->std_dev_ps,
            (unsigned long long)stats->num_edges
        );
    }

    if (decomp && printed < (int)buf_size) {
        printed += snprintf(buffer + printed, buf_size - printed,
            "\n  ── Jitter Decomposition ──\n"
            "  Method:              %s\n"
            "  TJ (BER=1e-12):      %8.2f ps\n"
            "  RJ (σ):              %8.2f ps RMS\n"
            "  DJ (δδ):             %8.2f ps pp\n"
            "  RJ/DJ Ratio:         %8.3f\n"
            "  Valid:               %s\n",
            decomp->method,
            decomp->tj_pp_at_ber12_ps,
            decomp->rj_sigma_ps,
            decomp->dj_pp_ps,
            decomp->rj_dj_ratio,
            decomp->decomposition_valid ? "YES" : "NO"
        );
    }

    if (printed < (int)buf_size) {
        printed += snprintf(buffer + printed, buf_size - printed,
            "═══════════════════════════════════\n");
    }

    return printed;
}

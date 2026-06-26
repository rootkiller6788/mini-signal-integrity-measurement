/* jitter_decomposition.c ¡ª Jitter Separation & Decomposition (L5-L6) */
/* TJ = DJ + alpha*RJ. Methods: tail-fit, spectral, autocorrelation, hybrid. */
#include "clock_jitter_types.h"
#include "jitter_measurement.h"
#include "jitter_decomposition.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

int jitter_decompose_tailfit(const double *tie, int n, ber_level_t ber,
                              jitter_decomposition_t *d) {
    if (!tie || !d || n < 100) return -1;
    memset(d, 0, sizeof(*d));
    jitter_histogram_t hist;
    jitter_histogram_build(tie, n, &hist);
    int ret = jitter_tail_decompose(&hist, ber, d);
    if (ret == 0) d->conversion_confidence = 0.85;
    return ret;
}

int jitter_decompose_spectral(const jitter_spectrum_t *spec, double fs,
                               jitter_decomposition_t *d) {
    if (!spec || !d || !spec->spectrum) return -1;
    memset(d, 0, sizeof(*d));
    /* White noise floor = RJ, tonal peaks = PJ */
    double floor_sum = 0.0; int floor_cnt = 0;
    for (int i = spec->n_fft/4; i < spec->n_fft; i++) {
        floor_sum += spec->spectrum[i]; floor_cnt++;
    }
    double noise_floor = (floor_cnt > 0) ? (floor_sum / floor_cnt) : 0.0;
    d->rj_rms_s = noise_floor;
    d->conversion_confidence = 0.75;
    return 0;
}

int jitter_decompose_hybrid(const double *tie, int n, double fs,
                             ber_level_t ber, jitter_decomposition_t *d) {
    if (!tie || !d || n < 100) return -1;
    memset(d, 0, sizeof(*d));
    jitter_histogram_t hist;
    jitter_histogram_build(tie, n, &hist);
    /* Tail-fit for RJ/DJ */
    jitter_tail_decompose(&hist, ber, d);
    /* Spectral for PJ */
    jitter_spectrum_t spec;
    jitter_spectrum_compute(tie, n, fs, &spec);
    double pj_freq, pj_rms;
    jitter_pj_from_spectrum(&spec, d->rj_rms_s * 3.0, &pj_freq, &pj_rms);
    d->pj_rms_s = pj_rms;
    d->pj_freq_hz = pj_freq;
    jitter_spectrum_free(&spec);
    d->conversion_confidence = 0.90;
    return 0;
}

int jitter_extract_pj(const double *tie, int n, double fs,
                      double *pj_rms, double *pj_freq) {
    if (!tie || !pj_rms || !pj_freq || n < 256) return -1;
    jitter_spectrum_t spec;
    jitter_spectrum_compute(tie, n, fs, &spec);
    double threshold = 0.0;
    for (int i = spec.n_fft/4; i < spec.n_fft; i++)
        threshold += spec.spectrum[i];
    threshold = (spec.n_fft > 0) ? (threshold * 3.0 / spec.n_fft) : 1e-12;
    jitter_pj_from_spectrum(&spec, threshold, pj_freq, pj_rms);
    jitter_spectrum_free(&spec);
    return (*pj_rms > 0.0) ? 0 : 1;
}

int jitter_extract_ddj(const double *tie, int n, int pat_len, double *ddj_pp) {
    if (!tie || !ddj_pp || n < pat_len * 10 || pat_len < 2) return -1;
    double *pat_avg = calloc(pat_len, sizeof(double));
    int *pat_cnt = calloc(pat_len, sizeof(int));
    if (!pat_avg || !pat_cnt) { free(pat_avg); free(pat_cnt); return -1; }
    for (int i = 0; i < n; i++) {
        int pos = i % pat_len;
        pat_avg[pos] += tie[i]; pat_cnt[pos]++;
    }
    for (int i = 0; i < pat_len; i++)
        if (pat_cnt[i] > 0) pat_avg[i] /= pat_cnt[i];
    double mn = pat_avg[0], mx = pat_avg[0];
    for (int i = 1; i < pat_len; i++) {
        if (pat_avg[i] < mn) mn = pat_avg[i];
        if (pat_avg[i] > mx) mx = pat_avg[i];
    }
    *ddj_pp = mx - mn;
    free(pat_avg); free(pat_cnt);
    return 0;
}

int jitter_extract_dcd(const double *tie, int n, double T_nom, double *dcd_pp) {
    if (!tie || !dcd_pp || n < 10 || T_nom <= 0.0) return -1;
    double sum_even = 0.0, sum_odd = 0.0;
    int cnt_even = 0, cnt_odd = 0;
    for (int i = 0; i < n-1; i++) {
        double period = tie[i+1] - tie[i] + T_nom;
        if (i % 2 == 0) { sum_even += period; cnt_even++; }
        else { sum_odd += period; cnt_odd++; }
    }
    double avg_even = cnt_even > 0 ? sum_even / cnt_even : T_nom;
    double avg_odd  = cnt_odd  > 0 ? sum_odd  / cnt_odd  : T_nom;
    *dcd_pp = fabs(avg_even - avg_odd);
    return 0;
}

int jitter_extract_buj(const double *tie, int n,
                        const jitter_decomposition_t *partial, double *buj_pp) {
    if (!tie || !partial || !buj_pp || n < 100) return -1;
    double rms, pkpk, mean, sigma;
    jitter_statistics(tie, n, &rms, &pkpk, &mean, &sigma);
    double residual = pkpk - partial->rj_rms_s * jitter_crest_factor(partial->ber)
                     - partial->pj_rms_s * 6.0 - partial->ddj_pp_s - partial->dcd_pp_s;
    *buj_pp = (residual > 0.0) ? residual : 0.0;
    return 0;
}
double jitter_total_jitter(const jitter_decomposition_t *d, ber_level_t ber) {
    if (!d) return 0.0;
    double q = jitter_crest_factor(ber);
    return d->dj_pp_s + d->pj_rms_s * q + d->ddj_pp_s + d->dcd_pp_s + d->buj_pp_s + d->rj_rms_s * q;
}

void jitter_decomp_validate(const jitter_decomposition_t *d, double *confidence) {
    if (!d || !confidence) return;
    *confidence = d->conversion_confidence;
    /* Penalize if sigma estimates are unreliable */
    if (d->left_tail_sigma_s <= 0.0 || d->right_tail_sigma_s <= 0.0) *confidence *= 0.5;
    if (d->rj_rms_s <= 0.0) *confidence *= 0.3;
    if (*confidence > 1.0) *confidence = 1.0;
}

int jitter_decomp_autocorr_method(const double *tie, int n, double fs,
                                   jitter_decomposition_t *d) {
    if (!tie || !d || n < 100) return -1;
    memset(d, 0, sizeof(*d));
    /* Compute autocorrelation of TIE to identify periodic components */
    int max_lag = n / 10;
    if (max_lag < 10) max_lag = 10;
    double *acorr = calloc(max_lag, sizeof(double));
    if (!acorr) return -1;
    double mean_tie = 0.0;
    for (int i = 0; i < n; i++) mean_tie += tie[i];
    mean_tie /= n;
    for (int lag = 0; lag < max_lag; lag++) {
        double sum = 0.0; int cnt = 0;
        for (int i = 0; i < n - lag; i++) {
            sum += (tie[i] - mean_tie) * (tie[i+lag] - mean_tie);
            cnt++;
        }
        acorr[lag] = cnt > 0 ? sum / cnt : 0.0;
    }
    /* Find strongest periodic component from autocorrelation peaks */
    double max_peak = 0.0; int peak_lag = 0;
    for (int lag = 1; lag < max_lag; lag++) {
        if (acorr[lag] > acorr[lag-1] && acorr[lag] > acorr[lag+1]) {
            if (acorr[lag] > max_peak) { max_peak = acorr[lag]; peak_lag = lag; }
        }
    }
    if (peak_lag > 0) {
        d->pj_freq_hz = fs / peak_lag;
        d->pj_rms_s = sqrt(fabs(acorr[0]) / n);
    }
    free(acorr);
    d->conversion_confidence = 0.70;
    return 0;
}

void jitter_separate_rj_dj_histogram(const jitter_histogram_t *h,
                                      double *rj_sigma, double *dj_pp) {
    if (!h || !rj_sigma || !dj_pp) return;
    jitter_tail_fit_t fit;
    jitter_tail_fit(h, 0.20, &fit);
    *rj_sigma = (fit.sigma_left + fit.sigma_right) * 0.5;
    *dj_pp = fabs(h->max_val_s - h->min_val_s) - 6.0 * (*rj_sigma);
    if (*dj_pp < 0.0) *dj_pp = 0.0;
    jitter_tail_fit_free(&fit);
}

double jitter_isi_from_pattern(const double *edge_times, int n,
                                const int *bit_pattern, int pat_len, double ui) {
    if (!edge_times || !bit_pattern || n < pat_len * 2 || pat_len < 2 || ui <= 0.0)
        return 0.0;
    double *avg_pos = calloc(pat_len, sizeof(double));
    int *cnt_pos = calloc(pat_len, sizeof(int));
    if (!avg_pos || !cnt_pos) { free(avg_pos); free(cnt_pos); return 0.0; }
    for (int i = 0; i < n; i++) {
        int pos = i % pat_len;
        double ideal = i * ui;
        avg_pos[pos] += edge_times[i] - ideal; cnt_pos[pos]++;
    }
    for (int i = 0; i < pat_len; i++)
        if (cnt_pos[i] > 0) avg_pos[i] /= cnt_pos[i];
    double mn = avg_pos[0], mx = avg_pos[0];
    for (int i = 1; i < pat_len; i++) {
        if (avg_pos[i] < mn) mn = avg_pos[i];
        if (avg_pos[i] > mx) mx = avg_pos[i];
    }
    free(avg_pos); free(cnt_pos);
    return mx - mn;
}/* Additional jitter decomposition analysis functions */

/* Knowledge point: Q-scale transformation for Gaussian jitter visualization.
 * The Q-scale maps CDF values to Q_ber, linearizing Gaussian tails.
 * Q(y) = sqrt(2) * erfcinv(2*y) for y=(1-CDF). */
void jitter_q_scale_transform(const jitter_histogram_t *h,
                               double *q_left, double *q_right) {
    if (!h || !q_left || !q_right || h->num_bins <= 0) return;
    double *cdf = (double *)malloc((h->num_bins + 1) * sizeof(double));
    if (!cdf) return;
    jitter_histogram_to_cdf(h, cdf);
    double q_l = 0.0, q_r = 0.0;
    int cnt_l = 0, cnt_r = 0;
    for (int i = 0; i < h->num_bins; i++) {
        double p = cdf[i];
        if (p < 0.15 && p > 1e-12) {
            q_l += sqrt(2.0) * (-log10(p));
            cnt_l++;
        }
        if (p > 0.85 && p < 1.0 - 1e-12) {
            q_r += sqrt(2.0) * (-log10(1.0 - p));
            cnt_r++;
        }
    }
    *q_left  = cnt_l > 0 ? q_l / cnt_l : 0.0;
    *q_right = cnt_r > 0 ? q_r / cnt_r : 0.0;
    free(cdf);
}

/* Knowledge point: Jitter PDF convolution for TJ estimation.
 * PDF_TJ = PDF_RJ * PDF_DJ (convolution).
 * For Dual-Dirac: PDF_DJ = 0.5*delta(t+Dj/2) + 0.5*delta(t-Dj/2).
 * The convolution with Gaussian produces two shifted Gaussians. */
double jitter_pdf_dual_dirac(double t, double rj_sigma, double dj_pp) {
    double sigma = rj_sigma;
    double d = dj_pp * 0.5;
    double g1 = exp(-0.5 * pow((t + d) / sigma, 2.0)) / (sigma * sqrt(2.0 * JITTER_PI));
    double g2 = exp(-0.5 * pow((t - d) / sigma, 2.0)) / (sigma * sqrt(2.0 * JITTER_PI));
    return 0.5 * (g1 + g2);
}

/* Knowledge point: BER contour estimation from bathtub curve.
 * Finds the eye opening at a given BER from the bathtub curve.
 * Eye opening = UI - TJ_left - TJ_right. */
double jitter_eye_opening_at_ber(const bathtub_curve_t *c, double target_ber) {
    if (!c || !c->ber_levels || !c->tj_values || c->n_points < 2)
        return 0.0;
    for (int i = 0; i < c->n_points - 1; i++) {
        if (c->ber_levels[i] >= target_ber &&
            c->ber_levels[i+1] <= target_ber) {
            double frac = (log10(target_ber) - log10(c->ber_levels[i])) /
                         (log10(c->ber_levels[i+1]) - log10(c->ber_levels[i]));
            return c->tj_values[i] + frac * (c->tj_values[i+1] - c->tj_values[i]);
        }
    }
    return c->tj_values[c->n_points - 1];
}

/* Knowledge point: Jitter correlation length analysis.
 * For correlated jitter, the correlation length indicates
 * how many UI apart jitter samples remain correlated. */
int jitter_correlation_length(const double *tie, int n, double threshold) {
    if (!tie || n < 100) return 1;
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += tie[i];
    mean /= n;
    double var = 0.0;
    for (int i = 0; i < n; i++) {
        double d = tie[i] - mean;
        var += d * d;
    }
    var /= n;
    if (var <= 0.0) return 1;
    int max_lag = n / 10;
    for (int lag = 1; lag < max_lag; lag++) {
        double cov = 0.0; int cnt = 0;
        for (int i = 0; i < n - lag; i++) {
            cov += (tie[i] - mean) * (tie[i+lag] - mean);
            cnt++;
        }
        cov /= cnt;
        if (fabs(cov / var) < threshold) return lag;
    }
    return max_lag;
}
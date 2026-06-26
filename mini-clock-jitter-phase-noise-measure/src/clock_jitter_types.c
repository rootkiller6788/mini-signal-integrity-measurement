/**
 * clock_jitter_types.c -- Core Jitter Type Operations (L1-L2)
 * Implements erfc/erfcinv (Abramowitz & Stegun 7.1.26),
 * period/TIE/c2c conversions (ITU-T G.810 Sec 6.1),
 * statistics (two-pass variance), histograms (Scott rule),
 * PDF/CDF, and Dual-Dirac TJ at BER (MJSQ Sec 5.2).
 */
#include "clock_jitter_types.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

static double erfc_approx(double x) {
    if (x < 0.0) return 2.0 - erfc_approx(-x);
    const double p = 0.3275911;
    const double a1 = 0.254829592, a2 = -0.284496736;
    const double a3 = 1.421413741, a4 = -1.453152027, a5 = 1.061405429;
    double t = 1.0 / (1.0 + p * x);
    double poly = t * (a1 + t * (a2 + t * (a3 + t * (a4 + t * a5))));
    return poly * exp(-x * x);
}

static double erfcinv_approx(double y) {
    if (y >= 2.0) return -HUGE_VAL;
    if (y <= 0.0) return  HUGE_VAL;
    double w = -log(y * (2.0 - y)), p;
    if (w < 5.0) {
        w -= 2.5;
        p =  2.81022636e-08;  p =  3.43273939e-07 + p * w;
        p = -3.5233877e-06  + p * w;  p = -4.39150654e-06 + p * w;
        p =  0.00021858087  + p * w;  p = -0.00125372503  + p * w;
        p = -0.00417768164  + p * w;  p =  0.246640727   + p * w;
        p =  1.50140941     + p * w;
    } else {
        w = sqrt(w) - 3.0;
        p = -0.000200214257;  p =  0.000100950558 + p * w;
        p =  0.00134934322   + p * w;  p = -0.00367342844  + p * w;
        p =  0.00573950773   + p * w;  p = -0.0076224613   + p * w;
        p =  0.00943887047   + p * w;  p =  1.00167406     + p * w;
        p =  2.83297682      + p * w;
    }
    return p * (1.0 - y);
}

static double q_from_ber(ber_level_t b) {
    static const double q[] = {3.290527, 4.753424, 5.997807, 7.034484, 7.941345, 8.722741};
    return (b >= BER_1E3 && b <= BER_1E18) ? q[(int)b] : 7.034484;
}

void jitter_config_init(jitter_meas_config_t *c, double f) {
    if (!c) return;
    memset(c, 0, sizeof(*c));
    c->type = JITTER_TYPE_PERIOD;
    c->nominal_freq_hz = f;
    c->nominal_period_s = (f > 0.0) ? (1.0 / f) : 0.0;
    c->sample_rate_hz = f;
    c->num_samples = 100000;
    c->num_periods_n = 1;
    c->trigger_hysteresis_v = 0.1;
    c->outlier_sigma = 5.0;
    c->instrument = INST_REAL_TIME_SCOPE;
}

void pn_config_init(pn_meas_config_t *c, double fc, double fs, double fe, int np) {
    if (!c) return;
    memset(c, 0, sizeof(*c));
    c->type = PHASE_NOISE_SSB;
    c->carrier_freq_hz = fc;
    c->start_offset_hz = fs;
    c->stop_offset_hz = fe;
    c->num_points = (np > 0 && np <= PHASE_NOISE_MAX_POINTS) ? np : 100;
    c->log_spacing = true;
    c->rbw_hz = 100.0;
    c->vbw_hz = 10.0;
    c->averaging = 10;
    c->instrument = INST_PHASE_NOISE_ANA;
}

double jitter_crest_factor(ber_level_t b) {
    return 2.0 * q_from_ber(b);
}

double jitter_q_to_ber(double q) {
    if (q <= 0.0) return 0.5;
    return 0.5 * erfc_approx(q / JITTER_SQRT2);
}

void jitter_period_to_tie(const double *p, int n, double *tie) {
    if (!p || !tie || n <= 0) return;
    double acc = 0.0;
    for (int i = 0; i < n; i++) { acc += p[i]; tie[i] = acc; }
}

void jitter_tie_to_period(const double *tie, int n, double *p) {
    if (!tie || !p || n <= 0) return;
    p[0] = tie[0];
    for (int i = 1; i < n; i++) p[i] = tie[i] - tie[i - 1];
}

void jitter_tie_to_cycle_to_cycle(const double *tie, int n, double *c2c) {
    if (!tie || !c2c || n < 2) return;
    c2c[0] = 0.0;
    double prev = tie[0];
    for (int i = 1; i < n; i++) {
        double curr = tie[i] - tie[i - 1];
        c2c[i] = curr - prev;
        prev = curr;
    }
}

int jitter_n_period(const double *p, int N, int n, double *o) {
    if (!p || !o || N <= 0 || n <= 0 || n > N) return 0;
    int valid = N - n + 1;
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += p[i];
    o[0] = sum;
    for (int k = 1; k < valid; k++) {
        sum = sum - p[k - 1] + p[k + n - 1];
        o[k] = sum;
    }
    return valid;
}

void jitter_statistics(const double *x, int n,
                       double *rms, double *pkpk, double *mean, double *sigma) {
    if (!x || n <= 0) {
        if (rms) *rms = 0.0; if (pkpk) *pkpk = 0.0;
        if (mean) *mean = 0.0; if (sigma) *sigma = 0.0;
        return;
    }
    double mn = x[0], mx = x[0], s = 0.0, s2 = 0.0;
    for (int i = 0; i < n; i++) {
        double v = x[i]; s += v; s2 += v * v;
        if (v < mn) mn = v; if (v > mx) mx = v;
    }
    double m = s / n;
    double var = (n > 1) ? (s2 - s * s / n) / (n - 1) : 0.0;
    if (rms)   *rms   = sqrt(s2 / n);
    if (pkpk)  *pkpk  = mx - mn;
    if (mean)  *mean  = m;
    if (sigma) *sigma = (var > 0.0) ? sqrt(var) : 0.0;
}

void jitter_histogram_build(const double *x, int n, jitter_histogram_t *h) {
    if (!x || !h || n <= 0) return;
    memset(h, 0, sizeof(*h));
    double mn = x[0], mx = x[0], su = 0.0, s2 = 0.0;
    for (int i = 0; i < n; i++) {
        double v = x[i]; su += v; s2 += v * v;
        if (v < mn) mn = v; if (v > mx) mx = v;
    }
    double sg = (n > 1) ? sqrt((s2 - su * su / n) / (n - 1)) : 1e-12;
    if (sg <= 0.0) sg = 1e-12;
    double bw = 3.5 * sg / pow((double)n, 1.0 / 3.0);
    double range = mx - mn;
    if (range <= 0.0) range = 1e-12;
    double margin = range * 0.1;
    double dmin = mn - margin, dmax = mx + margin;
    int nb = (int)ceil((dmax - dmin) / bw);
    if (nb < 10) nb = 10;
    if (nb > JITTER_HIST_MAX_BINS) nb = JITTER_HIST_MAX_BINS;
    h->num_bins = nb;
    h->bin_width_s = (dmax - dmin) / nb;
    h->min_val_s = dmin;
    h->max_val_s = dmax;
    h->data_mean_s = su / n;
    h->data_sigma_s = sg;
    h->total_count = n;
    for (int i = 0; i <= nb; i++)
        h->bin_edges[i] = dmin + i * h->bin_width_s;
    for (int i = 0; i < n; i++) {
        int b = (int)((x[i] - dmin) / h->bin_width_s);
        if (b < 0) b = 0;
        if (b >= nb) b = nb - 1;
        h->bin_counts[b]++;
    }
}

void jitter_histogram_to_pdf(const jitter_histogram_t *h, double *pdf) {
    if (!h || !pdf || h->num_bins <= 0 || h->total_count <= 0) return;
    double nn = 1.0 / ((double)h->total_count * h->bin_width_s);
    for (int i = 0; i < h->num_bins; i++)
        pdf[i] = (double)h->bin_counts[i] * nn;
}

void jitter_histogram_to_cdf(const jitter_histogram_t *h, double *cdf) {
    if (!h || !cdf || h->num_bins <= 0 || h->total_count <= 0) return;
    cdf[0] = 0.0;
    double cum = 0.0, inv = 1.0 / (double)h->total_count;
    for (int i = 0; i < h->num_bins; i++) {
        cum += (double)h->bin_counts[i] * inv;
        cdf[i + 1] = cum;
    }
    cdf[h->num_bins] = 1.0;
}

double jitter_tj_at_ber(double rj_rms, double dj_pp, ber_level_t ber) {
    return dj_pp + jitter_crest_factor(ber) * rj_rms;
}

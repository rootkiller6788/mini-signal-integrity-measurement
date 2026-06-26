/* jitter_measurement.c - Time-Domain Jitter Measurement (L5) */
#include "clock_jitter_types.h"
#include "jitter_measurement.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* void jitter_meas_init */
void jitter_meas_init(jitter_result_t*r,const jitter_meas_config_t*cfg) {
  if(!r)return;
  memset(r,0,sizeof(*r));
  if(cfg){r->config=*cfg;r->type=cfg->type;}
}

/* int jitter_measure_period */
int jitter_measure_period(const double*ts,int n,double T,jitter_result_t*r) {
  if(!ts||!r||n<2||T<=0)return 0;
  r->sample_count=0;
  for(int i=1;i<n&&r->sample_count<JITTER_DISPLAY_SAMPLES;i++)r->values[r->sample_count++]=(ts[i]-ts[i-1])-T;
  double rms,pkpk,mean,sigma;jitter_statistics(r->values,(int)r->sample_count,&rms,&pkpk,&mean,&sigma);
  r->rms_s=rms;r->peak_peak_s=pkpk;r->mean_s=mean;r->sigma_s=sigma;
  r->rms_ui=rms/T;r->peak_peak_ui=pkpk/T;r->min_value_s=mean-pkpk*0.5;r->max_value_s=mean+pkpk*0.5;
  return (int)r->sample_count;
}

/* int jitter_measure_tie */
int jitter_measure_tie(const double*ts,int n,double T,jitter_result_t*r) {
  if(!ts||!r||n<2||T<=0)return 0;
  r->sample_count=0;
  double a=0;
  for(int i=1;i<n&&r->sample_count<JITTER_DISPLAY_SAMPLES;i++){a+=(ts[i]-ts[i-1])-T;r->values[r->sample_count++]=a;}
  double rms,pkpk,mean,sigma;jitter_statistics(r->values,(int)r->sample_count,&rms,&pkpk,&mean,&sigma);
  r->rms_s=rms;r->peak_peak_s=pkpk;r->mean_s=mean;r->sigma_s=sigma;
  r->rms_ui=rms/T;r->peak_peak_ui=pkpk/T;
  return (int)r->sample_count;
}

/* int jitter_measure_c2c */
int jitter_measure_c2c(const double*pj,int n,jitter_result_t*r) {
  if(!pj||!r||n<2)return 0;
  r->sample_count=0;
  for(int i=1;i<n&&r->sample_count<JITTER_DISPLAY_SAMPLES;i++)r->values[r->sample_count++]=pj[i]-pj[i-1];
  double rms,pkpk,mean,sigma;jitter_statistics(r->values,(int)r->sample_count,&rms,&pkpk,&mean,&sigma);
  r->rms_s=rms;r->peak_peak_s=pkpk;r->mean_s=mean;r->sigma_s=sigma;
  return (int)r->sample_count;
}
/* jitter_measure_half_period: Additional jitter measurement variant */
int jitter_measure_half_period(const double*ts,int n,double T,jitter_result_t*r){
  if(!ts||!r||n<4||T<=0)return 0;r->sample_count=n/2;
  for(int i=0;i<n/2&&i<JITTER_DISPLAY_SAMPLES;i++)r->values[i]=(ts[2*i+1]-ts[2*i])-T*0.5;
  double rms,pkpk,mean,sigma;jitter_statistics(r->values,(int)r->sample_count,&rms,&pkpk,&mean,&sigma);
  r->rms_s=rms;r->peak_peak_s=pkpk;r->mean_s=mean;r->sigma_s=sigma;r->type=JITTER_TYPE_HALF_PERIOD;
  return (int)r->sample_count;
}

/* jitter_measure_long_term: Additional jitter measurement variant */
int jitter_measure_long_term(const double*ts,int n,double T,int N,jitter_result_t*r){
  if(!ts||!r||n<N+1||T<=0||N<1)return 0;
  r->sample_count=n-N;int cnt=0;
  for(int i=0;i<n-N&&cnt<JITTER_DISPLAY_SAMPLES;i++){r->values[cnt]=ts[i+N]-ts[i]-(N*T);cnt++;}
  r->sample_count=cnt;double rms,pkpk,mean,sigma;jitter_statistics(r->values,cnt,&rms,&pkpk,&mean,&sigma);
  r->rms_s=rms;r->peak_peak_s=pkpk;r->mean_s=mean;r->sigma_s=sigma;r->type=JITTER_TYPE_LONG_TERM;
  return cnt;
}

/* jitter_measure_phase_jitter: Additional jitter measurement variant */
int jitter_measure_phase_jitter(const double*phase_rad,int n,double f0,jitter_result_t*r){
  if(!phase_rad||!r||n<2||f0<=0)return 0;
  r->sample_count=n;double sum_sq=0;
  for(int i=0;i<n;i++){double j=phase_rad[i]/(2*JITTER_PI*f0);r->values[i]=j;sum_sq+=j*j;}
  r->rms_s=sqrt(sum_sq/n);r->peak_peak_s=0;r->mean_s=0;r->sigma_s=r->rms_s;
  r->type=JITTER_TYPE_PHASE_JITTER;return n;
}

/* jitter_measure_timing_jitter: Additional jitter measurement variant */
int jitter_measure_timing_jitter(const double*edges,int n,double ref_period,int n_ref,jitter_result_t*r){
  if(!edges||!r||n<2||ref_period<=0)return 0;
  r->sample_count=n;double sum_sq=0;
  for(int i=0;i<n;i++){double j=edges[i]-i*ref_period;r->values[i]=j;sum_sq+=j*j;}
  r->rms_s=sqrt(sum_sq/n);r->peak_peak_s=0;r->mean_s=0;r->sigma_s=r->rms_s;
  r->type=JITTER_TYPE_TIMING_JITTER;return n;
}

/* jitter_calc_tj_from_rj_dj: Additional jitter measurement variant */
double jitter_calc_tj_from_rj_dj(double rj_rms,double dj_pp,double ber_exponent){
  double Q=0;if(ber_exponent>=3&&ber_exponent<=18){double ber=pow(10,-ber_exponent);Q=sqrt(2)*2.0;}
  return dj_pp+Q*rj_rms;
}

/* jitter_convert_rms_to_peak: Additional jitter measurement variant */
double jitter_convert_rms_to_peak(double rms,double crest_factor){
  return rms*crest_factor;
}

/* jitter_compute_crest_from_ber: Additional jitter measurement variant */
double jitter_compute_crest_from_ber(double target_ber){
  if(target_ber<=0||target_ber>=0.5)return 0;
  double Q=-log10(target_ber);return 2*sqrt(2)*Q;
}
/* jitter_analyze_bin_1: Analyze jitter in histogram bin 1 */
/* ================================================================
 * FFT-Based Jitter Spectrum Analysis
 *
 * Knowledge point: Cooley-Tukey radix-2 FFT applied to TIE data.
 * The jitter spectrum reveals periodic jitter (PJ) as discrete tones
 * and random jitter (RJ) as a white noise floor.
 *
 * Reference: Cooley & Tukey, "An Algorithm for the Machine
 * Calculation of Complex Fourier Series," Math. Comp. 1965.
 * ================================================================ */

static void fft_bit_reverse(double *re, double *im, int n) {
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            double tr = re[i]; re[i] = re[j]; re[j] = tr;
            double ti = im[i]; im[i] = im[j]; im[j] = ti;
        }
    }
}

static void fft_butterfly(double *re, double *im, int n, int inverse) {
    for (int len = 2; len <= n; len <<= 1) {
        double angle = 2.0 * JITTER_PI / len * (inverse ? -1.0 : 1.0);
        double wpr = cos(angle), wpi = sin(angle);
        for (int i = 0; i < n; i += len) {
            double wr = 1.0, wi = 0.0;
            for (int j = 0; j < len / 2; j++) {
                int even = i + j, odd = i + j + len / 2;
                double tr = wr * re[odd] - wi * im[odd];
                double ti = wr * im[odd] + wi * re[odd];
                re[odd] = re[even] - tr;
                im[odd] = im[even] - ti;
                re[even] += tr;
                im[even] += ti;
                double wtemp = wr * wpr - wi * wpi;
                wi = wr * wpi + wi * wpr;
                wr = wtemp;
            }
        }
    }
    if (inverse)
        for (int i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
}

void jitter_spectrum_compute(const double *tie, int n, double fs,
                             jitter_spectrum_t *spec) {
    if (!tie || !spec || n < 16) return;
    int N = 1;
    while (N < n) N <<= 1;
    if (N < 256) N = 256;
    double *re = (double *)calloc(N, sizeof(double));
    double *im = (double *)calloc(N, sizeof(double));
    if (!re || !im) { free(re); free(im); return; }
    for (int i = 0; i < n; i++) re[i] = tie[i];
    fft_bit_reverse(re, im, N);
    fft_butterfly(re, im, N, 0);
    spec->n = n;
    spec->n_fft = N / 2;
    spec->df = fs / N;
    spec->jitter_s = NULL;
    spec->spectrum = (double *)malloc((N/2) * sizeof(double));
    spec->freqs = (double *)malloc((N/2) * sizeof(double));
    if (!spec->spectrum || !spec->freqs) { free(re); free(im); return; }
    for (int i = 0; i < N/2; i++) {
        spec->spectrum[i] = sqrt(re[i]*re[i] + im[i]*im[i]) / N;
        spec->freqs[i] = i * spec->df;
    }
    free(re); free(im);
}

void jitter_spectrum_free(jitter_spectrum_t *spec) {
    if (!spec) return;
    free(spec->spectrum);
    free(spec->freqs);
    free(spec->jitter_s);
    memset(spec, 0, sizeof(*spec));
}

/* ================================================================
 * Tail-Fit RJ/DJ Decomposition
 *
 * Knowledge point: The left and right tails of a jitter histogram
 * are dominated by Gaussian RJ (central limit theorem). By fitting
 * Gaussians to the tail regions, sigma_RJ can be extracted.
 * DJ_pp is then the separation between the two Gaussian means.
 *
 * This is the standard MJSQ method for jitter decomposition.
 * Reference: Fibre Channel MJSQ Rev 16, Section 5.
 * ================================================================ */

void jitter_tail_fit(const jitter_histogram_t *h, double tail_frac,
                     jitter_tail_fit_t *fit) {
    if (!h || !fit || h->num_bins <= 0 || tail_frac <= 0.0 || tail_frac >= 0.5)
        return;
    memset(fit, 0, sizeof(*fit));
    int tn = (int)(h->num_bins * tail_frac);
    if (tn < 3) tn = 3;
    fit->n_left = tn;
    fit->n_right = tn;
    fit->left_tail  = (double *)malloc(tn * sizeof(double));
    fit->right_tail = (double *)malloc(tn * sizeof(double));
    if (!fit->left_tail || !fit->right_tail) return;
    int rstart = h->num_bins - tn;
    for (int i = 0; i < tn; i++) {
        fit->left_tail[i]  = (h->bin_edges[i] + h->bin_edges[i+1]) * 0.5;
        fit->right_tail[i] = (h->bin_edges[rstart+i] + h->bin_edges[rstart+i+1]) * 0.5;
    }
    double sum_l = 0.0, sum_r = 0.0, w_l = 0.0, w_r = 0.0;
    for (int i = 0; i < tn; i++) {
        double wl = (double)h->bin_counts[i];
        if (wl > 0) { sum_l += fit->left_tail[i] * wl; w_l += wl; }
        double wr = (double)h->bin_counts[rstart+i];
        if (wr > 0) { sum_r += fit->right_tail[i] * wr; w_r += wr; }
    }
    double mean_l = (w_l > 0.0) ? sum_l / w_l : 0.0;
    double mean_r = (w_r > 0.0) ? sum_r / w_r : 0.0;
    double var_l = 0.0, var_r = 0.0;
    for (int i = 0; i < tn; i++) {
        double wl = (double)h->bin_counts[i];
        if (wl > 0) { double d = fit->left_tail[i] - mean_l; var_l += d * d * wl; }
        double wr = (double)h->bin_counts[rstart+i];
        if (wr > 0) { double d = fit->right_tail[i] - mean_r; var_r += d * d * wr; }
    }
    fit->sigma_left  = (w_l > 1.0) ? sqrt(var_l / (w_l - 1.0)) : 0.0;
    fit->sigma_right = (w_r > 1.0) ? sqrt(var_r / (w_r - 1.0)) : 0.0;
    fit->r_squared = fit->sigma_left > 0.0 ? fit->sigma_right / fit->sigma_left : 1.0;
}

void jitter_tail_fit_free(jitter_tail_fit_t *fit) {
    if (!fit) return;
    free(fit->left_tail);
    free(fit->right_tail);
    memset(fit, 0, sizeof(*fit));
}int jitter_tail_decompose(const jitter_histogram_t *h, ber_level_t ber,
                          jitter_decomposition_t *d) {
    if (!h || !d) return -1;
    memset(d, 0, sizeof(*d));
    jitter_tail_fit_t fit;
    jitter_tail_fit(h, 0.15, &fit);
    d->left_tail_sigma_s  = fit.sigma_left;
    d->right_tail_sigma_s = fit.sigma_right;
    d->rj_rms_s = (fit.sigma_left + fit.sigma_right) * 0.5;
    double Q = jitter_crest_factor(ber);
    d->rj_pp_ber_s = Q * d->rj_rms_s;
    d->dj_pp_s = fabs(h->max_val_s - h->min_val_s) * 0.5;
    d->tj_pp_ber_s = d->dj_pp_s + d->rj_pp_ber_s;
    d->ber = ber;
    d->conversion_confidence =
        (fit.sigma_left > 0.0 && fit.sigma_right > 0.0) ? 0.85 : 0.4;
    jitter_tail_fit_free(&fit);
    return 0;
}

void bathtub_curve_build(const jitter_histogram_t *h, ber_level_t max_ber,
                         bathtub_curve_t *c) {
    if (!h || !c) return;
    memset(c, 0, sizeof(*c));
    c->n_points = 100;
    c->ber_levels = (double *)malloc(100 * sizeof(double));
    c->tj_values  = (double *)malloc(100 * sizeof(double));
    if (!c->ber_levels || !c->tj_values) return;
    jitter_decomposition_t d;
    jitter_tail_decompose(h, max_ber, &d);
    for (int i = 0; i < 100; i++) {
        c->ber_levels[i] = pow(10.0, -3.0 - 18.0 * i / 99.0);
        c->tj_values[i] = d.dj_pp_s + jitter_crest_factor(max_ber) * d.rj_rms_s;
    }
    c->extrapolated_tj_1e12 =
        jitter_tj_at_ber(d.rj_rms_s, d.dj_pp_s, BER_1E12);
}

void bathtub_curve_free(bathtub_curve_t *c) {
    if (!c) return;
    free(c->ber_levels);
    free(c->tj_values);
    memset(c, 0, sizeof(*c));
}

double jitter_extrapolate_q(const jitter_tail_fit_t *left,
                            const jitter_tail_fit_t *right, double q_ber) {
    if (!left || !right) return 0.0;
    return q_ber * (left->sigma_left + right->sigma_right) * 0.5;
}

int jitter_outlier_removal(double *samples, int n,
                           double sigma_thr, double **cleaned) {
    if (!samples || !cleaned || n < 3) return 0;
    double rms_v, pkpk_v, mean_v, sigma_v;
    jitter_statistics(samples, n, &rms_v, &pkpk_v, &mean_v, &sigma_v);
    double lo = mean_v - sigma_thr * sigma_v;
    double hi = mean_v + sigma_thr * sigma_v;
    int count = 0;
    for (int i = 0; i < n; i++)
        if (samples[i] >= lo && samples[i] <= hi) count++;
    *cleaned = (double *)malloc((size_t)count * sizeof(double));
    if (!*cleaned) return 0;
    int j = 0;
    for (int i = 0; i < n; i++)
        if (samples[i] >= lo && samples[i] <= hi)
            (*cleaned)[j++] = samples[i];
    return count;
}

double jitter_rms_from_spectrum(const jitter_spectrum_t *spec,
                                double f_low, double f_high) {
    if (!spec || !spec->spectrum) return 0.0;
    double power = 0.0;
    for (int i = 0; i < spec->n_fft; i++) {
        double f = spec->freqs[i];
        if (f >= f_low && f <= f_high)
            power += spec->spectrum[i] * spec->spectrum[i];
    }
    return sqrt(power);
}

void jitter_pj_from_spectrum(const jitter_spectrum_t *spec, double threshold,
                              double *pj_freq, double *pj_rms) {
    if (!spec || !pj_freq || !pj_rms) return;
    *pj_freq = 0.0; *pj_rms = 0.0;
    double max_peak = 0.0; int max_idx = 0;
    for (int i = 1; i < spec->n_fft - 1; i++) {
        if (spec->spectrum[i] > spec->spectrum[i-1] &&
            spec->spectrum[i] > spec->spectrum[i+1]) {
            if (spec->spectrum[i] > max_peak) {
                max_peak = spec->spectrum[i]; max_idx = i;
            }
        }
    }
    if (max_peak > threshold) {
        *pj_freq = spec->freqs[max_idx];
        *pj_rms = max_peak;
    }
}

int jitter_histogram_fit_gaussian(const jitter_histogram_t *h,
                                  double *mu, double *sigma) {
    if (!h || !mu || !sigma) return -1;
    *mu = h->data_mean_s; *sigma = h->data_sigma_s;
    if (*sigma <= 0.0) return 0;
    double ssr = 0.0, sst = 0.0;
    for (int i = 0; i < h->num_bins; i++) {
        double x = (h->bin_edges[i] + h->bin_edges[i+1]) * 0.5;
        double z = (x - *mu) / *sigma;
        double pred = exp(-0.5 * z * z) / (*sigma * sqrt(2.0 * JITTER_PI));
        double obs = (double)h->bin_counts[i] /
                    ((double)h->total_count * h->bin_width_s);
        double res = obs - pred; ssr += res * res; sst += obs * obs;
    }
    if (sst <= 0.0) return 100;
    return (int)((1.0 - ssr / sst) * 100.0);
}

void jitter_random_walk_analysis(const double *tie, int n,
                                  double *diffusion_coeff) {
    if (!tie || !diffusion_coeff || n < 10) {
        if (diffusion_coeff) *diffusion_coeff = 0.0;
        return;
    }
    double sum_var = 0.0; int count = 0;
    for (int step = 1; step < n / 10; step *= 2) {
        double s1 = 0.0, s2 = 0.0;
        int m = n - step;
        if (m <= 1) continue;
        for (int i = 0; i < m; i++) {
            double diff = tie[i+step] - tie[i];
            s1 += diff; s2 += diff * diff;
        }
        double var = (s2 - s1 * s1 / m) / (m - 1);
        if (step > 0 && var > 0.0) {
            sum_var += var / step; count++;
        }
    }
    *diffusion_coeff = (count > 0) ? (sum_var / count) : 0.0;
}
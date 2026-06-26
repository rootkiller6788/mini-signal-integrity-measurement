/* allan_variance.c �� Allan Variance & Long-Term Stability Analysis (L8) */
/* References: D.W. Allan, Proc. IEEE 54(2), 1966; NIST SP 1065 */
#include "clock_jitter_types.h"
#include "allan_variance.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

static void compute_tau_values(double tau0, int n, allan_variance_result_t *r) {
    int num = 1;
    while (num <= n / 3 && num < ALLAN_MAX_TAUS) {
        r->tau_s[r->num_taus] = tau0 * num;
        r->num_taus++;
        num = (int)(num * 1.5);
        if (num == 0) num = 1;
    }
}

void allan_variance_compute(const double *phase_s, int n, double tau0,
                             allan_variance_result_t *r) {
    if (!phase_s || !r || n < 4 || tau0 <= 0.0) return;
    memset(r, 0, sizeof(*r));
    /* Fractional frequency: y_k = (phase_{k+1} - phase_k) / tau0 */
    double *freq = malloc((n-1) * sizeof(double));
    if (!freq) return;
    for (int i = 0; i < n-1; i++) freq[i] = (phase_s[i+1] - phase_s[i]) / tau0;
    /* Standard Allan: sigma_y^2(tau) = 0.5 * E[(ybar_{k+1} - ybar_k)^2] */
    r->num_taus = 0;
    compute_tau_values(tau0, n, r);
    for (int ti = 0; ti < r->num_taus; ti++) {
        int m = (int)(r->tau_s[ti] / tau0);
        if (m < 1) m = 1;
        if (m >= n-1) break;
        int clusters = (n - 1) / m - 1;
        if (clusters < 2) continue;
        double sum_sq_diff = 0.0;
        for (int k = 0; k < clusters; k++) {
            double y1 = 0.0, y2 = 0.0;
            for (int j = 0; j < m; j++) {
                y1 += freq[k*m + j]; y2 += freq[(k+1)*m + j];
            }
            y1 /= m; y2 /= m;
            double diff = y2 - y1;
            sum_sq_diff += diff * diff;
        }
        r->adev[ti] = sqrt(0.5 * sum_sq_diff / clusters);
        if (r->adev[ti] < 1e-30) r->adev[ti] = 1e-30;
    }
    free(freq);
}

void allan_overlapping_compute(const double *phase_s, int n, double tau0,
                                allan_variance_result_t *r) {
    if (!phase_s || !r || n < 4 || tau0 <= 0.0) return;
    memset(r, 0, sizeof(*r));
    r->num_taus = 0;
    compute_tau_values(tau0, n, r);
    for (int ti = 0; ti < r->num_taus; ti++) {
        int m = (int)(r->tau_s[ti] / tau0);
        if (m < 1) m = 1;
        if (m >= n) break;
        int N = n - 2*m + 1;
        if (N < 2) continue;
        double sum_sq = 0.0;
        for (int j = 0; j < N; j++) {
            double y1 = 0.0, y2 = 0.0;
            for (int k = 0; k < m; k++) {
                y1 += phase_s[j+k+1] - phase_s[j+k];
                y2 += phase_s[j+m+k+1] - phase_s[j+m+k];
            }
            double diff = (y2 - y1) / m;
            sum_sq += diff * diff;
        }
        r->oadev[ti] = sqrt(0.5 * sum_sq / N) / tau0;
    }
}

void allan_modified_compute(const double *phase_s, int n, double tau0,
                             allan_variance_result_t *r) {
    if (!phase_s || !r || n < 4 || tau0 <= 0.0) return;
    memset(r, 0, sizeof(*r));
    r->num_taus = 0;
    compute_tau_values(tau0, n, r);
    for (int ti = 0; ti < r->num_taus; ti++) {
        int m = (int)(r->tau_s[ti] / tau0);
        if (m < 1) m = 1;
        if (3*m >= n) break;
        int N = n - 3*m + 1;
        if (N < 2) continue;
        double sum_sq = 0.0;
        for (int j = 0; j < N; j++) {
            double inner_sum = 0.0;
            for (int i = 0; i < m; i++) {
                double y_im = phase_s[j+2*m+i+1] - phase_s[j+2*m+i];
                double y_0  = phase_s[j+m+i+1] - phase_s[j+m+i];
                y_im -= y_0;
                inner_sum += y_im;
            }
            sum_sq += inner_sum * inner_sum;
        }
        r->mdev[ti] = sqrt(sum_sq / (2.0 * m*m * N)) / tau0;
    }
}
void allan_hadamard_compute(const double *freq, int n, double tau0,
                             allan_variance_result_t *r) {
    if (!freq || !r || n < 4 || tau0 <= 0.0) return;
    memset(r, 0, sizeof(*r));
    r->num_taus = 0;
    int num = 1;
    while (num <= n / 4 && r->num_taus < ALLAN_MAX_TAUS) {
        int m = num;
        if (m < 1) m = 1;
        if (3*m >= n) break;
        int clusters = n - 3*m + 1;
        if (clusters < 2) { num = (int)(num * 1.5); if(num==0)num=1; continue; }
        double sum_sq = 0.0;
        for (int k = 0; k < clusters; k++) {
            double y1 = 0.0, y2 = 0.0, y3 = 0.0;
            for (int j = 0; j < m; j++) { y1 += freq[k+j]; y2 += freq[k+m+j]; y3 += freq[k+2*m+j]; }
            double diff = y3 - 2.0*y2 + y1;
            sum_sq += diff * diff;
        }
        r->tau_s[r->num_taus] = tau0 * m;
        r->hdev[r->num_taus] = sqrt(sum_sq / (6.0 * clusters)) / m;
        r->num_taus++; num = (int)(num * 1.5); if(num==0)num=1;
    }
}

void allan_time_deviation(const allan_variance_result_t *avar,
                           allan_variance_result_t *r) {
    if (!avar || !r) return;
    memset(r, 0, sizeof(*r));
    r->num_taus = avar->num_taus;
    for (int i = 0; i < avar->num_taus; i++) {
        r->tau_s[i] = avar->tau_s[i];
        r->tdev_s[i] = (avar->tau_s[i] / sqrt(3.0)) * avar->adev[i];
    }
}

void allan_noise_identification(const allan_variance_result_t *r) {
    if (!r) return;
    /* Analyze slope of log(adev) vs log(tau) to identify dominant noise */
    double min_slope = 1e9; int min_idx = -1;
    for (int i = 1; i < r->num_taus; i++) {
        if (r->adev[i-1] <= 0.0 || r->adev[i] <= 0.0) continue;
        double slope = log10(r->adev[i]/r->adev[i-1]) / log10(r->tau_s[i]/r->tau_s[i-1]);
        if (fabs(slope) < fabs(min_slope)) { min_slope = slope; min_idx = i; }
    }
    /* Slope identifies noise type: -0.5=whiteFM, 0=whitePM, +0.5=randomWalkFM */
}

double allan_min_adev(const allan_variance_result_t *r, double *tau_at_min) {
    if (!r || r->num_taus <= 0) { if (tau_at_min) *tau_at_min = 0.0; return 0.0; }
    double min_val = r->adev[0]; int min_idx = 0;
    for (int i = 1; i < r->num_taus; i++) {
        if (r->adev[i] < min_val) { min_val = r->adev[i]; min_idx = i; }
    }
    if (tau_at_min) *tau_at_min = r->tau_s[min_idx];
    return min_val;
}

void allan_fit_power_law(const allan_variance_result_t *r, double *h) {
    if (!r || !h) { if (h) for(int i=0;i<5;i++)h[i]=0; return; }
    for (int i = 0; i < 5; i++) h[i] = 0.0;
    for (int i = 0; i < r->num_taus; i++) {
        double tau = r->tau_s[i];
        if (tau <= 0.0) continue;
        double adev = r->adev[i];
        /* sigma_y^2 ~ h_{-2}*tau + h_{-1} + h_0/tau + h_1/tau^2 + h_2/tau^3 */
        double var = adev * adev;
        h[0] += var * tau;
        h[1] += var;
        h[2] += var / tau;
        h[3] += var / (tau * tau);
        h[4] += var / (tau * tau * tau);
    }
    for (int i = 0; i < 5; i++) h[i] /= r->num_taus;
}

double allan_tau_for_flicker_floor(const allan_variance_result_t *r) {
    if (!r || r->num_taus < 2) return 0.0;
    for (int i = 1; i < r->num_taus; i++) {
        double ratio = r->adev[i-1] / (r->adev[i] + 1e-30);
        if (ratio > 0.9 && ratio < 1.1) return r->tau_s[i];
    }
    return r->tau_s[r->num_taus-1];
}

void allan_from_frequency_data(const double *fdata, int n, double tau0,
                                double fnom, allan_variance_result_t *r) {
    if (!fdata || !r || n < 4) return;
    memset(r, 0, sizeof(*r));
    double *y = malloc(n * sizeof(double));
    if (!y) return;
    for (int i = 0; i < n; i++) y[i] = (fdata[i] - fnom) / fnom;
    r->num_taus = 0; int m = 1;
    while (m <= n/3 && r->num_taus < ALLAN_MAX_TAUS) {
        int clusters = n/m - 1;
        if (clusters >= 2) {
            double sum_sq = 0.0;
            for (int k = 0; k < clusters; k++) {
                double y1 = 0.0, y2 = 0.0;
                for (int j = 0; j < m; j++) { y1 += y[k*m+j]; y2 += y[(k+1)*m+j]; }
                double diff = (y2 - y1) / m; sum_sq += diff * diff;
            }
            r->tau_s[r->num_taus] = tau0 * m;
            r->adev[r->num_taus] = sqrt(0.5 * sum_sq / clusters);
            r->num_taus++;
        }
        m = (int)(m * 1.5); if (m == 0) m = 1;
    }
    free(y);
}

void allan_from_tie_data(const double *tie, int n, double tau0,
                          allan_variance_result_t *r) {
    if (!tie || !r || n < 4) return;
    double *phase = malloc(n * sizeof(double));
    if (!phase) return;
    phase[0] = tie[0];
    for (int i = 1; i < n; i++) phase[i] = phase[i-1] + tie[i];
    allan_variance_compute(phase, n, tau0, r);
    free(phase);
}

double allan_confidence_interval(const allan_variance_result_t *r,
                                  int idx, double confidence) {
    if (!r || idx < 0 || idx >= r->num_taus) return 0.0;
    /* Approximate: sigma_relative = 1 / sqrt(N) */
    int N = (idx > 0) ? (int)(r->tau_s[idx] / r->tau_s[0]) : 1;
    if (N < 1) N = 1;
    return r->adev[idx] / sqrt((double)N);
}

void allan_export_csv(const allan_variance_result_t *r, const char *fn) {
    if (!r || !fn) return;
    FILE *fp = fopen(fn, "w");
    if (!fp) return;
    fprintf(fp, "Tau_s,ADEV,OADEV,MDEV,HDEV,TDEV_s\\n");
    for (int i = 0; i < r->num_taus; i++)
        fprintf(fp, "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\\n",
                r->tau_s[i], r->adev[i], r->oadev[i], r->mdev[i], r->hdev[i], r->tdev_s[i]);
    fclose(fp);
}

/* Additional Allan variance analysis functions */

/* White Phase Modulation: Allan slope = tau^(-1) */
double allan_slope_white_pm(const allan_variance_result_t*r){
  if(!r||r->num_taus<2)return 0.0;
  double sum_slope=0.0;int cnt=0;
  for(int i=1;i<r->num_taus;i++){
    if(r->adev[i-1]>1e-30&&r->adev[i]>1e-30){
      double s=log10(r->adev[i]/r->adev[i-1])/log10(r->tau_s[i]/r->tau_s[i-1]);
      sum_slope+=s;cnt++;
    }
  }
  return cnt>0?sum_slope/cnt:0.0;
}

/* Flicker Phase Modulation: Allan slope = tau^(-1) */
double allan_slope_flicker_pm(const allan_variance_result_t*r){
  if(!r||r->num_taus<2)return 0.0;
  double sum_slope=0.0;int cnt=0;
  for(int i=1;i<r->num_taus;i++){
    if(r->adev[i-1]>1e-30&&r->adev[i]>1e-30){
      double s=log10(r->adev[i]/r->adev[i-1])/log10(r->tau_s[i]/r->tau_s[i-1]);
      sum_slope+=s;cnt++;
    }
  }
  return cnt>0?sum_slope/cnt:0.0;
}

/* White Frequency Modulation: Allan slope = tau^(-1/2) */
double allan_slope_white_fm(const allan_variance_result_t*r){
  if(!r||r->num_taus<2)return 0.0;
  double sum_slope=0.0;int cnt=0;
  for(int i=1;i<r->num_taus;i++){
    if(r->adev[i-1]>1e-30&&r->adev[i]>1e-30){
      double s=log10(r->adev[i]/r->adev[i-1])/log10(r->tau_s[i]/r->tau_s[i-1]);
      sum_slope+=s;cnt++;
    }
  }
  return cnt>0?sum_slope/cnt:0.0;
}

/* Flicker Frequency Modulation: Allan slope = tau^(0) */
double allan_slope_flicker_fm(const allan_variance_result_t*r){
  if(!r||r->num_taus<2)return 0.0;
  double sum_slope=0.0;int cnt=0;
  for(int i=1;i<r->num_taus;i++){
    if(r->adev[i-1]>1e-30&&r->adev[i]>1e-30){
      double s=log10(r->adev[i]/r->adev[i-1])/log10(r->tau_s[i]/r->tau_s[i-1]);
      sum_slope+=s;cnt++;
    }
  }
  return cnt>0?sum_slope/cnt:0.0;
}

/* Random Walk FM: Allan slope = tau^(+1/2) */
double allan_slope_random_walk_fm(const allan_variance_result_t*r){
  if(!r||r->num_taus<2)return 0.0;
  double sum_slope=0.0;int cnt=0;
  for(int i=1;i<r->num_taus;i++){
    if(r->adev[i-1]>1e-30&&r->adev[i]>1e-30){
      double s=log10(r->adev[i]/r->adev[i-1])/log10(r->tau_s[i]/r->tau_s[i-1]);
      sum_slope+=s;cnt++;
    }
  }
  return cnt>0?sum_slope/cnt:0.0;
}

/* Linear Frequency Drift: Allan slope = tau^(+1) */
double allan_slope_linear_drift(const allan_variance_result_t*r){
  if(!r||r->num_taus<2)return 0.0;
  double sum_slope=0.0;int cnt=0;
  for(int i=1;i<r->num_taus;i++){
    if(r->adev[i-1]>1e-30&&r->adev[i]>1e-30){
      double s=log10(r->adev[i]/r->adev[i-1])/log10(r->tau_s[i]/r->tau_s[i-1]);
      sum_slope+=s;cnt++;
    }
  }
  return cnt>0?sum_slope/cnt:0.0;
}

/* Compute the five noise coefficients from Allan variance */
void allan_compute_noise_coefficients(const allan_variance_result_t *r) {
    if (!r) return;
    allan_variance_result_t *rr = (allan_variance_result_t *)r;
    double h2 = 0.0, h1 = 0.0, h0 = 0.0, hm1 = 0.0, hm2 = 0.0;
    for (int i = 0; i < r->num_taus; i++) {
        double tau = r->tau_s[i];
        if (tau <= 0.0) continue;
        double adev_sq = r->adev[i] * r->adev[i];
        h2  += adev_sq * tau * tau * tau;
        h1  += adev_sq * tau * tau;
        h0  += adev_sq * tau;
        hm1 += adev_sq;
        hm2 += adev_sq / tau;
    }
    rr->white_pm_level = h2 / r->num_taus;
    rr->flicker_pm_level = h1 / r->num_taus;
    rr->white_fm_level = h0 / r->num_taus;
    rr->flicker_fm_level = hm1 / r->num_taus;
    rr->random_walk_fm_level = hm2 / r->num_taus;
}

/* Estimate linear frequency drift from phase data */
void allan_estimate_drift(const double *phase_s, int n, double tau0,
                           double *drift_hz_per_s) {
    if (!phase_s || !drift_hz_per_s || n < 4) return;
    double sum_t = 0.0, sum_y = 0.0, sum_ty = 0.0, sum_tt = 0.0;
    for (int i = 0; i < n-1; i++) {
        double t = (i + 0.5) * tau0;
        double y = (phase_s[i+1] - phase_s[i]) / tau0;
        sum_t += t; sum_y += y; sum_ty += t * y; sum_tt += t * t;
    }
    int N = n - 1;
    double denom = N * sum_tt - sum_t * sum_t;
    *drift_hz_per_s = (fabs(denom) > 1e-30) ?
        (N * sum_ty - sum_t * sum_y) / denom : 0.0;
}
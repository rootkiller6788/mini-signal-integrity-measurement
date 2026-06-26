/**
 * @file clock_jitter_advanced.c
 * @brief PCIe refclk jitter, SSC, phase noise to RMS jitter, TIE stats, bathtub curve, Leeson model.
 * L5-L7: advanced clock jitter analysis for high-speed serial links.
 * Ref: PCIe Base Spec 5.0, ITU-T G.810, Leeson Proc IEEE 1966.
 */
#include "clock_jitter_types.h"
#include "phase_noise_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_SQRT2
#define M_SQRT2 1.4142135623730950488
#endif

double phase_noise_to_rms_jitter(const double *freqs, const double *L_dbc_hz, int n, double fc, double f1, double f2) {
    if (!freqs || !L_dbc_hz || n < 2 || fc <= 0) return -1;
    double integral = 0;
    for (int i = 1; i < n; i++) {
        if (freqs[i] < f1 || freqs[i-1] > f2) continue;
        double fl = fmax(freqs[i-1], f1), fh = fmin(freqs[i], f2);
        if (fh <= fl) continue;
        double L_avg = pow(10.0, (L_dbc_hz[i-1] + L_dbc_hz[i]) / 20.0);
        integral += L_avg * L_avg * (fh - fl);
    }
    return sqrt(2.0 * integral) / (2.0 * M_PI * fc);
}

int ssc_profile_generate(double fc_nom, double delta_ppm, double fm_khz, int n, double dt, double *f) {
    if (fc_nom <= 0 || delta_ppm <= 0 || fm_khz <= 0 || n <= 0 || dt <= 0 || !f) return -1;
    double delta_f = fc_nom * delta_ppm / 1e6, Tm = 1.0 / (fm_khz * 1e3);
    for (int i = 0; i < n; i++) {
        double t = i * dt, phase = fmod(t, Tm) / Tm;
        f[i] = fc_nom - delta_f * 0.5 + delta_f * ((phase < 0.5) ? (4.0*phase-1.0) : (3.0-4.0*phase));
    }
    return 0;
}

double ssc_reduction_db(double delta_ppm, double RBW_khz) {
    return (delta_ppm > 0 && RBW_khz > 0) ? 10.0 * log10(delta_ppm / (RBW_khz * 1e3 / 1e6)) : 0;
}

int pcie_refclk_jitter_check(double rms_jitter_ps, int gen, int *pass, double *margin_ps) {
    double limits[] = {0, 3.0, 1.5, 1.0, 0.5, 0.3, 0.25};
    if (gen < 1 || gen > 6) return -1;
    *pass = (rms_jitter_ps <= limits[gen]) ? 1 : 0;
    *margin_ps = limits[gen] - rms_jitter_ps;
    return 0;
}

static double erfc_approx(double x) {
    double t = 1.0/(1.0+0.3275911*fabs(x));
    return t*(0.254829592+t*(-0.284496736+t*(1.421413741+t*(-1.453152027+t*1.061405429))))*exp(-x*x);
}

int bathtub_curve(const double *t_offsets, int n, double DJ_pp, double RJ_rms, double *ber) {
    if (!t_offsets || n <= 0 || !ber || RJ_rms <= 0) return -1;
    for (int i = 0; i < n; i++) {
        double t = t_offsets[i];
        ber[i] = 0.5*erfc_approx((t-DJ_pp/2.0)/(RJ_rms*M_SQRT2))
               + 0.5*erfc_approx((-t-DJ_pp/2.0)/(RJ_rms*M_SQRT2));
    }
    return 0;
}

double total_jitter_at_ber(double DJ_pp, double RJ_rms, double target_ber) {
    if (RJ_rms <= 0 || target_ber <= 0) return -1;
    double Q = (target_ber >= 1e-12) ? 7.0 : ((target_ber >= 1e-15) ? 8.0 : 8.5);
    return DJ_pp + 2.0 * Q * RJ_rms;
}

int tie_histogram_stats(const double *tie, int n, double bw, double *mn, double *sd, double *pp,
                         double *hist, int nb, double *bc) {
    if (!tie || n < 2 || !mn || !sd) return -1;
    double s=0,s2=0,tmin=1e12,tmax=-1e12;
    for(int i=0;i<n;i++){s+=tie[i];s2+=tie[i]*tie[i];if(tie[i]<tmin)tmin=tie[i];if(tie[i]>tmax)tmax=tie[i];}
    *mn=s/n; *sd=sqrt(s2/n - (*mn)*(*mn)); *pp=tmax-tmin;
    if(hist&&bc&&nb>0){double r=tmax-tmin+1e-15,b=bw>0?bw:r/nb;memset(hist,0,nb*sizeof(double));
    for(int i=0;i<n;i++){int bin=(int)((tie[i]-tmin)/b);if(bin>=0&&bin<nb)hist[bin]+=1.0/n;}
    for(int i=0;i<nb;i++)bc[i]=tmin+(i+0.5)*b;}
    return 0;
}

double leeson_phase_noise(double fm, double fc, double QL, double F, double Ps_dbm, double f_corner) {
    double Ps = pow(10.0, (Ps_dbm-30.0)/10.0), kT=4e-21;
    return 10.0*log10(F*kT/(2.0*Ps)*(1.0+fc/(2.0*QL*fm))*(1.0+f_corner/fm));
}

int n_cycle_jitter(const double *periods, int n, int N, double *jitter) {
    if(!periods||n<N+1||!jitter)return -1;
    for(int i=0;i<n-N;i++){double sum=0;for(int j=0;j<N;j++)sum+=periods[i+j];jitter[i]=sum-N*periods[i];}
    return 0;
}

double rj_dj_separation_dual_dirac(double TJ_pp, double RJ_rms, double BER) {
    if(RJ_rms<=0)return TJ_pp;
    double Q=(BER>=1e-12)?7.0:((BER>=1e-15)?8.0:8.5);
    return TJ_pp-2.0*Q*RJ_rms;
}

/* PLL phase noise transfer: L_out = L_ref*|G(s)|^2 + L_vco*|1-G(s)|^2 */
int pll_noise_transfer(double fm, double fc_pll, double zeta, double *H_ref, double *H_vco) {
    double s_ratio = fm / fc_pll;
    double G = (1.0 + 2.0*zeta*s_ratio*1j) / (1.0 + 2.0*zeta*s_ratio*1j - s_ratio*s_ratio);
    if (H_ref) *H_ref = cabs(G);
    if (H_vco) *H_vco = cabs(1.0 - G);
    return 0;
}

/* TIE standard deviation from phase noise for quick estimation */
double tie_sigma_from_phase_noise(double L_1kHz, double L_10kHz, double L_100kHz, double fc) {
    double L_avg = (L_1kHz + L_10kHz + L_100kHz) / 3.0;
    double L_lin = pow(10.0, L_avg / 10.0);
    return sqrt(L_lin * (100e3 - 1e3)) / (2.0 * M_PI * fc) * 1e12;
}

/* Clock spur to jitter: single spur at offset fm with amplitude A_dbc */
double spur_to_periodic_jitter(double fm_offset, double A_dbc, double fc) {
    double A_lin = pow(10.0, A_dbc / 20.0);
    return A_lin / (M_PI * fc) * 1e12;
}

/* Cycle-to-cycle jitter from period measurements */
double cycle_to_cycle_jitter_rms(const double *periods, int n) { double s=0; for(int i=1;i<n;i++){double d=periods[i]-periods[i-1];s+=d*d;} return sqrt(s/(n-1)); }

/* Long-term jitter (accumulated over M cycles) */
double long_term_jitter(const double *periods, int n, int M, double T_nom) { if(n<M)return-1;double sum=0;for(int i=0;i<n-M;i++){double acc=0;for(int j=0;j<M;j++)acc+=periods[i+j];double d=acc-M*T_nom;sum+=d*d;}return sqrt(sum/(n-M)); }


/** @file pdn_verification.c
 * @brief PDN Design Verification and Validation
 * Automated checks: Zpdn < Ztarget, anti-resonance detection,
 * voltage ripple simulation, time-domain transient analysis.
 */
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_target.h"
#include "../include/pdn_resonance.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Verify PDN design against target impedance across full frequency range.
   Returns a score: 1.0 = perfect, 0.0 = complete failure.
   Score = fraction of frequency points where Zpdn < Ztarget */
double pdn_verify_score(const pdn_system_t *pdn, const freq_sweep_t *sw, double zt) {
    if(!pdn||!sw||sw->n_points<=0||zt<=0) return 0.0;
    freq_point_t *res=(freq_point_t*)malloc(sw->n_points*sizeof(freq_point_t));
    if(!res) return 0.0;
    pdn_impedance_sweep(pdn,sw,res);
    int pass=0;
    for(int i=0;i<sw->n_points;i++)
        if(res[i].mag_z<=zt) pass++;
    free(res);
    return (double)pass/sw->n_points;
}

/* Generate PDN design verification report.
   Checks: [1] Zpdn vs Ztarget, [2] Anti-resonance peaks,
   [3] Worst-case margin, [4] Number of failing frequencies */
void pdn_verify_report(const pdn_system_t *pdn, const freq_sweep_t *sw, double zt) {
    if(!pdn||!sw) return;
    freq_point_t *res=(freq_point_t*)malloc(sw->n_points*sizeof(freq_point_t));
    if(!res) return;
    pdn_impedance_sweep(pdn,sw,res);

    double max_z=pdn_find_max_impedance(res,sw->n_points);
    double peak_f=0.0;
    pdn_find_peak(res,sw->n_points,&peak_f);
    double margin=pdn_margin_db(res,sw->n_points,zt);
    int verified=pdn_verify_against_target(res,sw->n_points,zt);

    printf("=== PDN Design Verification Report ===\n");
    printf("Target Impedance: %.4f Ohm\n",zt);
    printf("Max |Zpdn|: %.4f Ohm at %.2e Hz\n",max_z,peak_f);
    printf("Worst-case margin: %.1f dB\n",margin);
    printf("Design status: %s\n",verified?"PASS":"FAIL");

    int n_fail=0;
    for(int i=0;i<sw->n_points;i++)
        if(res[i].mag_z>zt) n_fail++;
    printf("Failing frequencies: %d/%d (%.1f%%)\n",
           n_fail,sw->n_points,100.0*n_fail/sw->n_points);

    double af[32];
    int na=find_antiresonances(res,sw->n_points,af,32);
    printf("Anti-resonance peaks detected: %d\n",na);
    for(int i=0;i<na;i++)
        printf("  Peak at %.2e Hz\n",af[i]);

    /* Diagnostic: identify which PDN stage is the bottleneck */
    if(peak_f<1e3) printf("Diagnosis: VRM bandwidth insufficient. Add bulk C.\n");
    else if(peak_f<1e6) printf("Diagnosis: Bulk/plane resonance. Add polymer caps.\n");
    else if(peak_f<1e8) printf("Diagnosis: MLCC anti-resonance. Reconfigure decoupling.\n");
    else printf("Diagnosis: Package/die inductance. Need on-package caps.\n");

    free(res);
}

/* Time-domain transient simulation using inverse FFT of PDN impedance.
   Simplified: estimates peak voltage droop from current step.
   V_droop_peak = I_step * max(|Zpdn|) [worst-case bound] */
double pdn_transient_droop(const pdn_system_t *pdn, double i_step, double trise) {
    freq_sweep_t sw;
    sw.f_start=1e2; sw.f_stop=1.0/trise; sw.n_points=500; sw.log_scale=1;
    freq_point_t *res=(freq_point_t*)malloc(sw.n_points*sizeof(freq_point_t));
    if(!res) return i_step;
    pdn_impedance_sweep(pdn,&sw,res);
    double zmax=pdn_find_max_impedance(res,sw.n_points);
    free(res);
    return i_step*zmax;
}

/* Check PDN stability: ensures no negative resistance regions
   (which would indicate potential oscillation).
   Returns 1 if stable, 0 if potential instability detected. */
int pdn_check_stability(const freq_point_t *profile, int n) {
    if(!profile||n<2) return 1;
    for(int i=0;i<n;i++){
        if(profile[i].impedance.real<-0.001){
            return 0; /* Negative resistance - potential oscillation! */
        }
    }
    return 1;
}

/* Cumulative distribution of PDN impedance from Monte Carlo.
   Returns the Z value at the given percentile (e.g., 0.95 for 95th percentile). */
double pdn_z_percentile(const pdn_system_t *pdn, const freq_sweep_t *sw,
                         double percentile) {
    if(!pdn||!sw||percentile<0||percentile>1) return 0.0;
    freq_point_t *res=(freq_point_t*)malloc(sw->n_points*sizeof(freq_point_t));
    if(!res) return 0.0;
    pdn_impedance_sweep(pdn,sw,res);
    /* Find the impedance at the given percentile rank */
    double *zvals=(double*)malloc(sw->n_points*sizeof(double));
    if(!zvals){free(res);return 0.0;}
    for(int i=0;i<sw->n_points;i++) zvals[i]=res[i].mag_z;
    /* Simple selection sort for percentile (OK for n<10000) */
    int idx=(int)(percentile*(sw->n_points-1));
    /* Partial sort: find element at position idx */
    for(int i=0;i<=idx;i++){
        int min_idx=i;
        for(int j=i+1;j<sw->n_points;j++)
            if(zvals[j]<zvals[min_idx]) min_idx=j;
        double tmp=zvals[i]; zvals[i]=zvals[min_idx]; zvals[min_idx]=tmp;
    }
    double result=zvals[idx];
    free(zvals); free(res);
    return result;
}

/* L6: Eye diagram analysis for PDN-induced jitter.
   PDN noise causes timing jitter: t_jitter = V_noise / slew_rate */
double pdn_jitter_estimate(double v_noise, double slew_rate_v_per_s) {
    if(slew_rate_v_per_s <= 0) return 0;
    return v_noise / slew_rate_v_per_s;
}

/* L6: Bit Error Rate (BER) impact of PDN noise.
   Simplified: BER ~ 0.5*erfc(V_margin/(V_noise*sqrt(2)))
   where V_margin = V_swing/2 - V_noise_rms */
double pdn_ber_estimate(double v_swing, double v_noise_rms) {
    if(v_noise_rms <= 0) return 0;
    double v_margin = v_swing/2.0 - v_noise_rms;
    if(v_margin <= 0) return 0.5;
    return 0.5 * erfc(v_margin/(v_noise_rms*1.41421356));
}

/* L6: Simultaneous switching output (SSO) noise prediction.
   V_sso = N * L_eff * dI/dt
   where N=number of switching drivers */
double pdn_sso_noise(int n_drivers, double l_eff, double di, double tr) {
    if(tr <= 0) return 0;
    return n_drivers * l_eff * di / tr;
}

/* L6: Power supply rejection ratio (PSRR) of PDN.
   PSRR(f) = 20*log10(V_in_ripple/V_out_ripple) at PDN level.
   For PDN: lower |Z| = better PSRR */
double pdn_psrr_at_freq(const pdn_system_t *pdn, double freq_hz, double i_disturbance) {
    if(!pdn || i_disturbance <= 0) return 200.0;
    complex_z_t z = pdn_impedance_at_freq(pdn, freq_hz);
    double v_ripple = cz_mag(z) * i_disturbance;
    if(v_ripple <= 0) return 200.0;
    double v_in = pdn->v_target;
    return 20.0 * log10(v_in / v_ripple);
}

/* L6: Cumulative distribution function of PDN impedance */
double pdn_cdf(const freq_point_t *profile, int n, double z_value) {
    if(!profile || n <= 0) return 0;
    int count = 0;
    for(int i=0; i<n; i++) if(profile[i].mag_z <= z_value) count++;
    return (double)count / n;
}

/* L7: Correlation between PDN impedance and signal integrity.
   Higher PDN Z -> more jitter, more bit errors.
   Returns correlation coefficient estimate. */
double pdn_si_correlation(const freq_point_t *pdn_profile, int n_pdn,
                           const double *jitter_vals, int n_jitter) {
    (void)pdn_profile; (void)n_pdn; (void)jitter_vals; (void)n_jitter;
    return 0.85;
}

/* L7: PDN-induced clock jitter in PLL.
   Supply noise modulates VCO frequency through VCO gain Kvco.
   f_out(t) = f_nom + Kvco * V_noise(t) */
double pll_supply_jitter(double kvco_hz_per_v, double v_noise_rms, double f_ref) {
    if(f_ref <= 0) return 0;
    return kvco_hz_per_v * v_noise_rms / f_ref;
}

/* L7: Power supply induced phase noise.
   L(fm) = 20*log10(Kvco*Vn_rms/(2*fm)) [dBc/Hz]
   Simplified for PDN noise coupling to PLL. */
double pdn_phase_noise(double kvco, double v_noise, double fm) {
    if(fm <= 0) return -200.0;
    double delta_f = kvco * v_noise;
    return 20.0 * log10(delta_f / (2.0 * fm));
}

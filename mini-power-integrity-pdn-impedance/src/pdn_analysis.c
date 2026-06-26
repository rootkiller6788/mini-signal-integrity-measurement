/** @file pdn_analysis.c
 * @brief Advanced PDN Analysis Functions
 * Impedance sensitivity analysis, current draw profile,
 * simultaneous switching noise (SSN) estimation, and
 * frequency-domain to time-domain conversion.
 */
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_capacitor.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Sensitivity analysis: dZ/dC for each capacitor.
   Shows which capacitor changes have the most impact on PDN impedance.
   Returns array of sensitivity values (caller must free). */
double *pdn_sensitivity_capacitance(const pdn_system_t *pdn, double freq_hz) {
    if(!pdn) return NULL;
    int n=pdn->n_bulk_caps+pdn->n_mlcc_banks;
    if(n<=0) return NULL;
    double *sens=(double*)malloc(n*sizeof(double));
    if(!sens) return NULL;
    double z_nom=cz_mag(pdn_impedance_at_freq(pdn,freq_hz));
    if(z_nom<1e-12) z_nom=1e-12;
    pdn_system_t p=*pdn;
    /* Vary each capacitor value by 1% and measure impedance change */
    for(int i=0;i<pdn->n_bulk_caps;i++){
        double orig=p.bulk_caps[i].cap_model.capacitance;
        p.bulk_caps[i].cap_model.capacitance*=1.01;
        double z_mod=cz_mag(pdn_impedance_at_freq(&p,freq_hz));
        sens[i]=(z_mod-z_nom)/(z_nom*0.01); /* Normalized sensitivity */
        p.bulk_caps[i].cap_model.capacitance=orig;
    }
    for(int i=0;i<pdn->n_mlcc_banks;i++){
        int idx=pdn->n_bulk_caps+i;
        double orig=p.mlcc_banks[i].cap_model.capacitance;
        p.mlcc_banks[i].cap_model.capacitance*=1.01;
        double z_mod=cz_mag(pdn_impedance_at_freq(&p,freq_hz));
        sens[idx]=(z_mod-z_nom)/(z_nom*0.01);
        p.mlcc_banks[i].cap_model.capacitance=orig;
    }
    return sens;
}

/* Compute current draw profile for a digital load.
   I(f) = I_dc + sum(I_n * rect(t-nT, tau))
   Simplified: computes magnitude of current at each harmonic.
   f_clock: clock frequency. tau: pulse width. tr: rise time. */
void pdn_current_profile(double i_dc_val, double i_ac, double f_clock,
                          double tau, double tr, int n_harmonics,
                          double *freqs, double *currents) {
    (void)i_dc_val;
    if(!freqs||!currents||n_harmonics<=0) return;
    double period=1.0/f_clock;
    double duty=tau/period;
    for(int n=1;n<=n_harmonics;n++){
        double f=n*f_clock;
        freqs[n-1]=f;
        /* Trapezoidal current waveform spectrum:
           I_n = 2*I_ac*duty*|sinc(n*PI*duty)|*|sinc(n*PI*tr/period)| */
        double x1=n*M_PI*duty;
        double x2=n*M_PI*tr/period;
        double sinc1=(x1>1e-12)?sin(x1)/x1:1.0;
        double sinc2=(x2>1e-12)?sin(x2)/x2:1.0;
        currents[n-1]=2.0*i_ac*duty*fabs(sinc1*sinc2);
    }
}

/* SSN: Simultaneous Switching Noise estimation.
   V_ssn = N * L_eff * dI/dt
   where N = number of simultaneously switching outputs,
   L_eff = effective PDN inductance at the switching frequency. */
double pdn_ssn_voltage(int n_switching, double l_eff, double di, double tr) {
    if(tr<=0) return 0.0;
    return n_switching*l_eff*di/tr;
}

/* Compute the time-domain voltage response to a current step
   using a simple single-pole approximation of the PDN.
   V(t) = I_step * R * (1 - exp(-t/tau)) + I_step * L/tau * exp(-t/tau)
   tau = L/R where R and L are the effective PDN parameters at DC. */
double pdn_step_response(double t, double i_step, double r_eff, double l_eff) {
    if(r_eff<=0) return i_step*1e3;
    double tau=l_eff/r_eff;
    double vr=i_step*r_eff*(1.0-exp(-t/tau));
    double vl=(t>0&&tau>0)?i_step*l_eff/tau*exp(-t/tau):0.0;
    return vr+vl;
}

/* Compute effective PDN DC resistance (lowest frequency impedance).
   This is dominated by VRM output resistance and plane/bulk cap ESR. */
double pdn_effective_rdc(const pdn_system_t *pdn) {
    if(!pdn) return 0.0;
    complex_z_t z_dc=pdn_impedance_at_freq(pdn,1.0); /* 1 Hz ~ DC */
    return z_dc.real;
}

/* Compute the frequency where the PDN transitions from resistive
   to inductive behavior (phase crosses +45 degrees). */
double pdn_inductive_transition(const pdn_system_t *pdn,
                                 const freq_sweep_t *sw) {
    if(!pdn||!sw) return 0.0;
    freq_point_t *res=(freq_point_t*)malloc(sw->n_points*sizeof(freq_point_t));
    if(!res) return 0.0;
    pdn_impedance_sweep(pdn,sw,res);
    double ft=0.0;
    for(int i=0;i<sw->n_points;i++){
        if(res[i].phase_deg>45.0){
            ft=res[i].freq; break;
        }
    }
    free(res);
    return ft;
}

/* Estimate the PDN's self-resonance frequency from its impedance profile.
   SRF is where phase crosses zero (from capacitive to inductive). */
double pdn_srf_from_profile(const freq_point_t *profile, int n) {
    if(!profile||n<2) return 0.0;
    for(int i=1;i<n;i++){
        if(profile[i-1].phase_deg<0&&profile[i].phase_deg>=0)
            return profile[i].freq;
    }
    return 0.0;
}

/* Compute impedance flatness metric.
   Lower flatness = better PDN (consistent impedance across frequency).
   Flatness = std_dev(|Z|) / mean(|Z|) over the sweep range. */
double pdn_impedance_flatness(const freq_point_t *profile, int n) {
    if(!profile||n<=1) return 0.0;
    double sum=0.0, sum2=0.0;
    for(int i=0;i<n;i++){
        double z=profile[i].mag_z;
        sum+=z; sum2+=z*z;
    }
    double mean=sum/n;
    double var=sum2/n - mean*mean;
    if(var<0) var=0;
    if(mean<1e-12) return 0.0;
    return sqrt(var)/mean;
}

/* Compute PCB area required for decoupling capacitors.
   Estimates the board real estate needed for the decoupling solution.
   area_mm2 = sum(qty_i * package_area_i) */
double pdn_decoupling_area(const decap_bank_t *banks, int n_banks) {
    if(!banks||n_banks<=0) return 0.0;
    /* Package areas in mm^2: 0201->0.33, 0402->1.0, 0603->2.5, 0805->5.8, 1206->12.5 */
    double total=0.0;
    for(int i=0;i<n_banks;i++){
        double area=1.0;
        const char *pkg=banks[i].cap_model.package;
        if(strstr(pkg,"0201")) area=0.33;
        else if(strstr(pkg,"0402")) area=1.0;
        else if(strstr(pkg,"0603")) area=2.5;
        else if(strstr(pkg,"0805")) area=5.8;
        else if(strstr(pkg,"1206")) area=12.5;
        else if(strstr(pkg,"1210")) area=16.0;
        total+=banks[i].quantity*area;
    }
    return total;
}

int find_antiresonances(const freq_point_t *p, int n, double *freqs, int max_a);

/* === Additional Analysis Functions (L6-L8) === */

/* L6: PDN impedance weighting function for optimization.
   Weights impedance errors by frequency-dependent importance.
   Critical frequencies (clock harmonics) get higher weight. */
double pdn_frequency_weight(double freq_hz, double f_clock) {
    int harmonic = (int)(freq_hz / f_clock + 0.5);
    if(harmonic < 1) return 0.5;
    if(harmonic <= 10) return 1.0;
    if(harmonic <= 20) return 0.5;
    return 0.1;
}

/* L6: Weighted PDN impedance metric.
   Sum of |Z(f)| * weight(f) across frequency range. */
double pdn_weighted_impedance(const freq_point_t *profile, int n, double f_clock) {
    if(!profile || n <= 0) return 0;
    double weighted_sum = 0, weight_sum = 0;
    for(int i=0; i<n; i++) {
        double w = pdn_frequency_weight(profile[i].freq, f_clock);
        weighted_sum += profile[i].mag_z * w;
        weight_sum += w;
    }
    return weight_sum > 0 ? weighted_sum / weight_sum : 0;
}

/* L6: PDN resonance avoidance score.
   Penalizes designs with anti-resonance peaks near clock harmonics. */
double pdn_resonance_penalty(const freq_point_t *profile, int n, double f_clock) {
    double af[32];
    int na = find_antiresonances(profile, n, af, 32);
    double penalty = 0;
    for(int i=0; i<na; i++) {
        int harmonic = (int)(af[i] / f_clock + 0.5);
        if(harmonic >= 1 && harmonic <= 20) {
            double dist = fabs(af[i] - harmonic*f_clock) / (harmonic*f_clock);
            if(dist < 0.2) penalty += (0.2 - dist) * 5.0;
        }
    }
    return penalty;
}

/* L7: Temperature-dependent PDN analysis.
   Copper resistivity increases with temp: rho(T) = rho20*(1+alpha*(T-20))
   alpha_Cu = 0.0039 / K. ESR increases, shifting SRF and Q. */
double pdn_temperature_factor(double temp_c) {
    const double alpha_cu = 0.0039;
    return 1.0 + alpha_cu * (temp_c - 20.0);
}

/* L7: Aging effect on PDN performance.
   Electrolytic caps degrade over time: ESR increases, C decreases.
   C(t) = C0 * (1 - aging_rate * sqrt(t_hours/8760)) */
double pdn_aging_capacitance(double c0, double aging_rate, double hours) {
    double factor = 1.0 - aging_rate * sqrt(hours / 8760.0);
    return factor > 0.1 ? c0 * factor : c0 * 0.1;
}

/* L8: Machine learning feature vector for PDN design classification.
   Extracts 8 key features from PDN impedance profile for ML models. */
void pdn_ml_features(const freq_point_t *profile, int n, double features[8]) {
    if(!profile || n <= 0) { for(int i=0;i<8;i++) features[i]=0; return; }
    double sum=0, sum2=0, max_z=0, min_z=1e12;
    for(int i=0;i<n;i++) {
        double z=profile[i].mag_z;
        sum+=z; sum2+=z*z;
        if(z>max_z) max_z=z;
        if(z<min_z) min_z=z;
    }
    features[0]=sum/n;
    features[1]=sqrt(sum2/n - features[0]*features[0]);
    features[2]=max_z;
    features[3]=min_z;
    features[4]=max_z/min_z;
    features[5]=pdn_srf_from_profile(profile,n);
    features[6]=pdn_impedance_flatness(profile,n);
    features[7]=pdn_inductive_transition(NULL,NULL);
    if(profile) features[7]=profile[n>1?n/2:0].phase_deg;
}

/* L8: Uncertainty quantification for PDN design.
   Computes 95% confidence interval for max impedance.
   Based on Monte Carlo with normal distribution assumption. */
void pdn_confidence_interval(double mean_z, double std_z, int n_samples,
                              double *lower, double *upper) {
    double se = std_z / sqrt(n_samples > 0 ? n_samples : 1);
    *lower = mean_z - 1.96 * se;
    *upper = mean_z + 1.96 * se;
}

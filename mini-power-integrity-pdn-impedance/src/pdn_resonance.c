/** @file pdn_resonance.c
 * @brief Resonance and Anti-Resonance Analysis
 * Series/parallel RLC resonance, peak detection, anti-resonance safety.
 */
#include "../include/pdn_resonance.h"
#include <math.h>
#include <float.h>

/* L1: Series RLC resonance: f=1/(2*PI*sqrt(LC)). At res: Z=R (min) */
double series_resonance_freq(double l, double c) {
    if(l<=0||c<=0) return 0.0;
    return 1.0/(2.0*M_PI*sqrt(l*c));
}

/* L1: Parallel RLC resonance: same frequency but Z=Q^2*R (max) */
double parallel_resonance_freq(double l, double c) {
    if(l<=0||c<=0) return 0.0;
    return 1.0/(2.0*M_PI*sqrt(l*c));
}

/* L2: Anti-resonance from mismatched capacitors.
   Cap1 inductive above its SRF, Cap2 still capacitive below its SRF.
   Forms parallel LC tank: f=1/(2*PI*sqrt(L1*C2)) */
double parallel_resonance_freq_mismatch(double l1, double c1, double l2, double c2) {
    double srf1=series_resonance_freq(l1,c1);
    double srf2=series_resonance_freq(l2,c2);
    double l,c;
    if(srf1>srf2){l=l1;c=c2;}else{l=l2;c=c1;}
    if(l<=0||c<=0) return 0.0;
    return 1.0/(2.0*M_PI*sqrt(l*c));
}

/* L2: Quality factor. Series: Q=(1/R)*sqrt(L/C). Parallel: Q=R*sqrt(C/L) */
double resonance_q_factor(double l, double c, double r, int is_par) {
    if(r<=0) return 1e6;
    if(is_par){if(l<=0)return 1e6;return r*sqrt(c/l);}
    else{if(l<=0)return 1e6;return sqrt(l/c)/r;}
}

/* L3: Peak impedance at parallel resonance. Z_peak=L/(C*R) */
double resonance_peak_impedance(double l, double c, double r) {
    if(r<=0||c<=0) return 1e12;
    return l/(c*r);
}

/* L3: -3dB bandwidth of resonance. BW=f_res/Q */
double resonance_bandwidth_hz(double f_res, double q) {
    if(q<=0) return 1e12;
    return f_res/q;
}

/* L5: Find resonance peaks (local maxima) in impedance profile. */
int find_resonances(const freq_point_t *p, int n, double *freqs, int max_r) {
    if(!p||n<3||!freqs||max_r<=0) return 0;
    int found=0;
    for(int i=1;i<n-1&&found<max_r;i++){
        if(p[i].mag_z>p[i-1].mag_z&&p[i].mag_z>p[i+1].mag_z&&p[i].mag_z>0.001){
            freqs[found]=p[i].freq; found++;
        }
    }
    return found;
}

/* L5: Find anti-resonance peaks (prominent local maxima). */
int find_antiresonances(const freq_point_t *p, int n, double *freqs, int max_a) {
    if(!p||n<5||!freqs||max_a<=0) return 0;
    int found=0;
    for(int i=2;i<n-2&&found<max_a;i++){
        double z=p[i].mag_z;
        if(z>p[i-1].mag_z&&z>p[i+1].mag_z&&z>1.2*p[i-2].mag_z&&z>1.2*p[i+2].mag_z&&z>0.01){
            freqs[found]=p[i].freq; found++;
        }
    }
    return found;
}

/* L5: Check if all anti-resonance peaks are below Ztarget. */
int check_antiresonance_safety(const freq_point_t *p, int n, double zt) {
    if(!p||n<=0) return 0;
    double pf[32];
    int np=find_antiresonances(p,n,pf,32);
    for(int i=0;i<np;i++){
        for(int j=0;j<n;j++){
            if(fabs(p[j].freq-pf[i])<1.0){if(p[j].mag_z>zt)return 0;break;}
        }
    }
    return 1;
}

/* L3: Series RLC impedance at frequency f. Z=R+j(wL-1/(wC)) */
complex_z_t rlc_series_impedance(double r, double l, double c, double f) {
    double w=angular_freq(f), xl=w*l, xc=0.0;
    if(c>0&&w>0) xc=-1.0/(w*c);
    return cz_make(r, xl+xc);
}

/* L3: Parallel RLC impedance. Z=1/(1/R+1/(jwL)+jwC) */
complex_z_t rlc_parallel_impedance(double r, double l, double c, double f) {
    double w=angular_freq(f), yr=1.0/r, yi=0.0;
    if(l>0&&w>0) yi=-1.0/(w*l);
    if(c>0) yi+=w*c;
    double ym2=yr*yr+yi*yi;
    if(ym2<1e-30) return cz_make(1e12,0);
    return cz_make(yr/ym2, -yi/ym2);
}

/* L5: Damping factor zeta. Series: R/2*sqrt(C/L), Parallel: 1/(2R)*sqrt(L/C) */
double rlc_damping_factor(double r, double l, double c, int is_series) {
    if(l<=0||c<=0) return 0;
    if(is_series) return r/2.0*sqrt(c/l);
    else return 1.0/(2.0*r)*sqrt(l/c);
}

/* L5: Ringing frequency of underdamped RLC. f_ring=f_res*sqrt(1-zeta^2) */
double rlc_ringing_frequency(double fres, double zeta) {
    if(zeta>=1.0) return 0;
    return fres*sqrt(1.0-zeta*zeta);
}

/* L5: Settling time to 5%. t~3/(zeta*wn) */
double rlc_settling_time(double fres, double zeta) {
    if(zeta<=0||fres<=0) return 1e12;
    return -log(0.05)/(zeta*2.0*M_PI*fres);
}

/* L5: Overshoot percentage. OS%=100*exp(-PI*zeta/sqrt(1-zeta^2)) */
double rlc_overshoot_percent(double zeta) {
    if(zeta>=1.0) return 0;
    return 100.0*exp(-M_PI*zeta/sqrt(1.0-zeta*zeta));
}

/* L6: Slot resonance in split power planes. f=c/(2*L*sqrt(eps_eff)) */
double slot_resonance_freq(double Lm, double eps_eff) {
    if(Lm<=0||eps_eff<=0) return 0;
    return 299792458.0/(2.0*Lm*sqrt(eps_eff));
}

/* L6: EBG bandgap center frequency. f=c/(2*a*sqrt(eps_eff)) */
double ebg_bandgap_center(double a_m, double eps_eff) {
    if(a_m<=0||eps_eff<=0) return 0;
    return 299792458.0/(2.0*a_m*sqrt(eps_eff));
}

/* L8: Max allowable Q for PDN. Qmax=Ztarget/ESR */
double max_allowable_q(double zt, double esr) {
    if(esr<=0) return 100;
    return zt/esr;
}

/* L8: Optimal damping resistor between decoupling stages */
double optimal_damping_resistor(double esl1, double c2) {
    if(c2<=0) return 1.0;
    return sqrt(esl1/c2);
}

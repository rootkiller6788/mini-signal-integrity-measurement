/**
 * phase_noise_core.c -- Phase Noise Fundamentals (L2-L3-L4)
 * Leeson eqn (1966), Hajimiri-Lee (1998), PN-to-jitter,
 * SSB/DSB conversion, spur detection, noise floor, power-law FOM.
 */
#include "clock_jitter_types.h"
#include "phase_noise_core.h"
#include <string.h>
#include <stdio.h>
#include <math.h>

double pn_ssb_to_dsb(double L){ return 2.0*pow(10.0,L/10.0); }
double pn_dsb_to_ssb(double S){ return S<=0?-200.0:10.0*log10(S/2.0); }

double pn_thermal_floor(double NF_dB, double Ps_dBm){
    double F=pow(10.0,NF_dB/10.0),Pw=pow(10.0,(Ps_dBm-30.0)/10.0);
    if(Pw<=0)return -200.0;
    return 10.0*log10(F*JITTER_KB*JITTER_T0/(2.0*Pw));
}

void leeson_model_compute(leeson_model_t*m,double f,double*L){
    if(!m||f<=0){if(L)*L=-200;return;}
    double r=m->f0_hz/(2.0*m->ql*f); double rt=r*r;
    double ft=1.0+m->fc_hz/f;
    double base=m->f_noise*JITTER_KB*JITTER_T0/(2.0*m->ps_w);
    *L=10.0*log10(base*ft*(1.0+rt));
}

double leeson_extended(const oscillator_params_t*o,double f){
    if(!o||f<=0)return -200;
    double Ps=pow(10.0,(o->output_power_dbm-30.0)/10.0); if(Ps<=0)return -200;
    double Fl=pow(10.0,o->noise_figure_db/10.0);
    double Q=o->loaded_q>0.1?o->loaded_q:1000.0;
    double fc=o->corner_flicker_hz>0?o->corner_flicker_hz:1000.0;
    double f0=o->carrier_freq_hz,F0=f0/(2.0*Q);
    double base=Fl*JITTER_KB*JITTER_T0/(2.0*Ps);
    double rwfm=fc*pow(F0/f,4),flfm=pow(F0/f,3),wfm=pow(F0/f,2),flpm=fc/f,wpm=1.0;
    return 10.0*log10(base*(rwfm+flfm+wfm+flpm+wpm));
}

void oscillator_params_init(oscillator_params_t*p,oscillator_type_t t,double f){
    if(!p)return; memset(p,0,sizeof(*p)); p->type=t;p->carrier_freq_hz=f;
    p->temperature_k=JITTER_T0;
    switch(t){
    case OSC_TYPE_XO: p->loaded_q=100000;p->noise_figure_db=3;p->corner_flicker_hz=1000;p->output_power_dbm=0;break;
    case OSC_TYPE_TCXO: p->loaded_q=80000;p->noise_figure_db=4;p->corner_flicker_hz=500;p->output_power_dbm=3;break;
    case OSC_TYPE_OCXO: p->loaded_q=2e6;p->noise_figure_db=2;p->corner_flicker_hz=100;p->output_power_dbm=7;break;
    case OSC_TYPE_VCXO: p->loaded_q=50000;p->noise_figure_db=4;p->corner_flicker_hz=2000;p->output_power_dbm=0;p->tuning_sensitivity_hz_v=100;break;
    case OSC_TYPE_SAW: p->loaded_q=3000;p->noise_figure_db=3;p->corner_flicker_hz=10000;p->output_power_dbm=5;break;
    case OSC_TYPE_LC_VCO: p->loaded_q=50;p->noise_figure_db=3;p->corner_flicker_hz=1e5;p->output_power_dbm=5;p->tuning_sensitivity_hz_v=50e6;break;
    case OSC_TYPE_RING: p->loaded_q=5;p->noise_figure_db=6;p->corner_flicker_hz=1e6;p->output_power_dbm=-5;break;
    case OSC_TYPE_RC: p->loaded_q=0.5;p->noise_figure_db=10;p->corner_flicker_hz=1e6;p->output_power_dbm=-10;break;
    case OSC_TYPE_SILICON: p->loaded_q=50000;p->noise_figure_db=3;p->corner_flicker_hz=500;p->output_power_dbm=0;break;
    case OSC_TYPE_RUBIDIUM: p->loaded_q=1e7;p->noise_figure_db=1;p->corner_flicker_hz=0.1;p->output_power_dbm=10;break;
    default: p->loaded_q=1000;p->noise_figure_db=3;p->corner_flicker_hz=10000;p->output_power_dbm=0;break;
    }
}

double oscillator_loaded_q(const oscillator_params_t*p){return p?p->loaded_q:0;}

phase_noise_slope_t pn_identify_slope(const phase_noise_point_t*pts,int n,int idx){
    if(!pts||n<3||idx<1||idx>=n-1)return PNSLOPE_HYBRID;
    double f1=pts[idx-1].offset_hz,f2=pts[idx+1].offset_hz;
    double L1=pts[idx-1].l_dbchz,L2=pts[idx+1].l_dbchz;
    if(f1<=0||f2<=0||f1>=f2)return PNSLOPE_HYBRID;
    double s=(L2-L1)/log10(f2/f1);
    if(s>-5)return PNSLOPE_WHITE_PM; if(s>-15)return PNSLOPE_FLICKER_PM;
    if(s>-25)return PNSLOPE_WHITE_FM; if(s>-35)return PNSLOPE_FLICKER_FM;
    return PNSLOPE_RANDOM_WALK_FM;
}

double pn_integrate_range(const phase_noise_point_t*pts,int n,double fl,double fh){
    if(!pts||n<2||fl>=fh)return 0;
    double I=0;
    for(int i=1;i<n;i++){
        double f1=pts[i-1].offset_hz,f2=pts[i].offset_hz;
        if(f2<fl)continue; if(f1>fh)break;
        double a=f1<fl?fl:f1,b=f2>fh?fh:f2; if(a>=b)continue;
        double S1=pn_ssb_to_dsb(pts[i-1].l_dbchz),S2=pn_ssb_to_dsb(pts[i].l_dbchz);
        I+=0.5*(S1+S2)*(b-a);
    }return I;
}

double pn_rms_phase_rad(const phase_noise_point_t*pts,int n){
    if(!pts||n<2)return 0;
    return sqrt(2.0*pn_integrate_range(pts,n,pts[0].offset_hz,pts[n-1].offset_hz));
}

double phase_noise_to_rms_jitter(const pn_measurement_result_t*pn,double*rad,double*sec){
    if(!pn||pn->num_points<2){if(rad)*rad=0;if(sec)*sec=0;return 0;}
    double I=pn_integrate_range(pn->points,pn->num_points,pn->points[0].offset_hz,pn->points[pn->num_points-1].offset_hz);
    double r=sqrt(2.0*I);
    double s=pn->carrier_freq_hz>0?r/(2.0*JITTER_PI*pn->carrier_freq_hz):0;
    if(rad)*rad=r; if(sec)*sec=s; return s;
}

int pn_find_spurs(const phase_noise_point_t*pts,int n,double thr,double*freq,double*lev,int max){
    if(!pts||n<3||!freq||!lev||max<=0)return 0;
    int c=0;
    for(int i=1;i<n-1&&c<max;i++){
        if(pts[i].l_dbchz>pts[i-1].l_dbchz+thr&&pts[i].l_dbchz>pts[i+1].l_dbchz+thr){
            freq[c]=pts[i].offset_hz; lev[c]=pts[i].l_dbchz; c++;
        }
    }return c;
}

double pn_estimate_noise_floor(const phase_noise_point_t*pts,int n){
    if(!pts||n<10)return -200;
    double s=0; int c=0;
    for(int i=n/2;i<n;i++){s+=pts[i].l_dbchz;c++;}
    return c>0?s/c:-200;
}

void pn_power_law_fit(const phase_noise_point_t*pts,int n,double coeff[5]){
    if(!pts||!coeff||n<5){if(coeff)for(int i=0;i<5;i++)coeff[i]=-200;return;}
    double h2=-200,h1=-200,h0=-200,hm1=-200,hm2=-200;
    for(int i=0;i<n;i++){
        double f=pts[i].offset_hz; if(f<=0)continue;
        double Ll=pow(10.0,pts[i].l_dbchz/10.0);
        double e2=10.0*log10(Ll),e1=10.0*log10(Ll*f),e0=10.0*log10(Ll*f*f);
        double em1=10.0*log10(Ll*f*f*f),em2=10.0*log10(Ll*f*f*f*f);
        if(e2>h2)h2=e2; if(e1>h1)h1=e1; if(e0>h0)h0=e0;
        if(em1>hm1)hm1=em1; if(em2>hm2)hm2=em2;
    }
    coeff[0]=hm2;coeff[1]=hm1;coeff[2]=h0;coeff[3]=h1;coeff[4]=h2;
}

double pn_figure_of_merit(double L,double f0,double fo,double Pdc){
    if(f0<=0||fo<=0||Pdc<=0)return -200;
    return L-20.0*log10(f0/fo)+10.0*log10(Pdc/1e-3);
}

double pn_flicker_corner(const phase_noise_point_t*pts,int n){
    if(!pts||n<5)return 1000;
    double nf=pn_estimate_noise_floor(pts,n);
    for(int i=n-1;i>=0;i--)if(pts[i].l_dbchz>nf+3)return pts[i].offset_hz;
    return pts[n-1].offset_hz;
}
/* ================================================================
 * Additional Phase Noise Analysis Functions
 * Each function implements a distinct knowledge point.
 * ================================================================ */

/* Knowledge point: Phase noise mask checking for compliance testing.
 * Compares measured L(f) against a piecewise mask defined by
 * breakpoints (freq_array, limit_array). Returns 0 if pass, 1 if fail. */
int pn_check_mask(const phase_noise_point_t *measured, int n,
                  const double *mask_freqs, const double *mask_limits,
                  int mask_n) {
    if (!measured || !mask_freqs || !mask_limits || n < 2 || mask_n < 2)
        return -1;
    for (int i = 0; i < n; i++) {
        double f = measured[i].offset_hz;
        double L = measured[i].l_dbchz;
        int seg = 0;
        for (int j = 1; j < mask_n; j++) {
            if (f >= mask_freqs[j-1] && f < mask_freqs[j]) { seg = j; break; }
        }
        if (seg > 0 && L > mask_limits[seg-1]) return 1;
    }
    return 0;
}

/* Knowledge point: dBm to Watts conversion for signal power calculations. */
double pn_dbm_to_watts(double dbm) {
    return pow(10.0, (dbm - 30.0) / 10.0);
}

/* Knowledge point: Watts to dBm conversion. */
double pn_watts_to_dbm(double watts) {
    if (watts <= 0.0) return -200.0;
    return 10.0 * log10(watts) + 30.0;
}

/* Knowledge point: Calculate PLL phase detector gain in V/rad.
 * Kd = V_supply / (2*pi) for typical PFD. */
double pll_phase_detector_gain(double supply_voltage) {
    return supply_voltage / (2.0 * JITTER_PI);
}

/* Knowledge point: VCO tuning sensitivity normalization.
 * Normalizes Kvco from Hz/V to rad/s/V. */
double pll_kvco_normalized(double kvco_hz_per_v) {
    return kvco_hz_per_v * 2.0 * JITTER_PI;
}

/* Knowledge point: Phase margin to damping factor conversion.
 * zeta = sqrt( (tan(PM) * sin(PM)) / (2 * cos(PM) + 2) )
   Approximation for type-2 second-order PLL. */
double pll_phase_margin_to_damping(double phase_margin_deg) {
    double pm_rad = phase_margin_deg * JITTER_PI / 180.0;
    double tan_pm = tan(pm_rad);
    return sqrt(tan_pm * sin(pm_rad) / (2.0 * cos(pm_rad) + 2.0));
}

/* Knowledge point: Damping factor to phase margin conversion.
   PM = arctan(2*zeta / sqrt(sqrt(4*zeta^4+1) - 2*zeta^2)) */
double pll_damping_to_phase_margin(double zeta) {
    if (zeta <= 0.0) return 0.0;
    double t1 = sqrt(sqrt(4.0 * zeta * zeta * zeta * zeta + 1.0) - 2.0 * zeta * zeta);
    return atan(2.0 * zeta / t1) * 180.0 / JITTER_PI;
}

/* Knowledge point: Natural frequency from loop bandwidth for type-2 PLL.
   omega_n = 2 * BW * zeta / sqrt(1 + 2*zeta^2 + sqrt((1+2*zeta^2)^2+1)) */
double pll_natural_freq_from_bw(double loop_bw_hz, double zeta) {
    if (zeta <= 0.0) return loop_bw_hz;
    double z2 = 2.0 * zeta * zeta;
    return 2.0 * loop_bw_hz * zeta / sqrt(1.0 + z2 + sqrt((1.0 + z2) * (1.0 + z2) + 1.0));
}

/* Knowledge point: Jitter transfer function for clock repeater.
   |H(f)|^2 = 1 / (1 + (f/f_c)^2) for first-order PLL. */
double jitter_transfer_first_order(double freq_hz, double cutoff_hz) {
    if (cutoff_hz <= 0.0) return 1.0;
    double ratio = freq_hz / cutoff_hz;
    return 1.0 / (1.0 + ratio * ratio);
}

/* Knowledge point: Jitter peaking for second-order PLL. */
double jitter_peaking_second_order(double zeta) {
    if (zeta <= 0.0) return 1e9;
    if (zeta >= 1.0 / sqrt(2.0)) return 1.0;
    double z2 = zeta * zeta;
    return 1.0 / (2.0 * zeta * sqrt(1.0 - z2));
}

/* Knowledge point: Jitter generation -- intrinsic jitter added by a device. */
double jitter_generation_rms(double intrinsic_rj_rms, double intrinsic_dj_pp,
                              ber_level_t ber) {
    double Q = jitter_crest_factor(ber);
    return intrinsic_dj_pp + Q * intrinsic_rj_rms;
}

/* Knowledge point: Jitter tolerance -- max input jitter for BER target. */
double jitter_tolerance(double tj_input_pp, double tj_budget_pp,
                         ber_level_t ber) {
    return tj_budget_pp - tj_input_pp;
}

/* Knowledge point: RMS to peak-peak conversion for Gaussian jitter. */
double jitter_rms_to_peak_peak(double rms, ber_level_t ber) {
    return rms * jitter_crest_factor(ber);
}

/* Knowledge point: Add two uncorrelated jitter sources in quadrature. */
double jitter_add_uncorrelated(double jitter1_rms, double jitter2_rms) {
    return sqrt(jitter1_rms * jitter1_rms + jitter2_rms * jitter2_rms);
}

/* Knowledge point: Jitter amplification through cascaded PLLs. */
double jitter_cascade_amplification(const double *transfer_gains, int n_stages) {
    if (!transfer_gains || n_stages <= 0) return 1.0;
    double product = 1.0;
    for (int i = 0; i < n_stages; i++) product *= transfer_gains[i];
    return product;
}
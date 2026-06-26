/** @file pdn_impedance.c
 * @brief PDN Impedance Calculation Implementation
 */

#include "../include/pdn_impedance.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>

complex_z_t z_resistor(double r) { return cz_make(r,0.0); }
complex_z_t z_inductor(double l, double f) {
    double w=angular_freq(f); return cz_make(0.0,w*l); }
complex_z_t z_capacitor(double c, double f) {
    double w=angular_freq(f);
    if(c<=0||w<=0) return cz_make(0,-1e12);
    return cz_make(0,-1.0/(w*c)); }

complex_z_t z_real_capacitor(const real_cap_t *cap, double f) {
    double w=angular_freq(f);
    return cz_make(cap->esr, w*cap->esl - 1.0/(w*cap->capacitance)); }
complex_z_t z_real_inductor(const real_ind_t *ind, double f) {
    double w=angular_freq(f), sf=1.0;
    if(ind->skin_freq_3db>0&&f>0) sf=1.0+sqrt(f/ind->skin_freq_3db);
    return cz_make(ind->r_dc*sf, w*ind->inductance); }

complex_z_t z_series(complex_z_t z1, complex_z_t z2) {
    return cz_make(z1.real+z2.real, z1.imag+z2.imag); }
complex_z_t z_parallel(complex_z_t z1, complex_z_t z2) {
    double dr=z1.real+z2.real, di=z1.imag+z2.imag;
    double nr=z1.real*z2.real-z1.imag*z2.imag;
    double ni=z1.real*z2.imag+z1.imag*z2.real;
    double dm2=dr*dr+di*di;
    if(dm2<1e-30) return cz_make(1e12,0);
    return cz_make((nr*dr+ni*di)/dm2,(ni*dr-nr*di)/dm2); }
complex_z_t z_parallel_n(complex_z_t z, int n) {
    if(n<=0) return cz_make(1e12,0);
    return cz_make(z.real/n, z.imag/n); }
complex_z_t z_multiple_parallel(const complex_z_t *bz, int nb) {
    double yr=0,yi=0;
    for(int i=0;i<nb;i++){
        double m2=bz[i].real*bz[i].real+bz[i].imag*bz[i].imag;
        if(m2<1e-30) continue;
        yr+=bz[i].real/m2; yi+=-bz[i].imag/m2; }
    double ym2=yr*yr+yi*yi;
    if(ym2<1e-30) return cz_make(1e12,0);
    return cz_make(yr/ym2, -yi/ym2); }

complex_z_t z_vrm(const vrm_model_t *vrm, double f) {
    double w=angular_freq(f), corr=1.0;
    if(vrm->bandwidth_hz>0){
        if(f<vrm->bandwidth_hz){
            double r=f/vrm->bandwidth_hz;
            if(r<0.001)r=0.001;
            corr=r*0.1;
            if(corr<0.01)corr=0.01;
        }
        else corr=1.0+(f-vrm->bandwidth_hz)/vrm->bandwidth_hz*0.3; }
    return cz_make(vrm->r_out*corr, w*vrm->l_out); }

complex_z_t z_decap_bank(const decap_bank_t *bank, double f) {
    real_cap_t cap=bank->cap_model;
    cap.esl+=bank->mounting_l_h;
    return z_parallel_n(z_real_capacitor(&cap,f), bank->quantity); }

complex_z_t plane_impedance(const plane_pair_t *plane, double f);

complex_z_t pdn_impedance_at_freq(const pdn_system_t *p, double f) {
    int mx=3+p->n_bulk_caps+p->n_mlcc_banks;
    complex_z_t *br=(complex_z_t*)malloc(mx*sizeof(complex_z_t));
    if(!br) return cz_make(1e12,0);
    int nb=0;
    br[nb++]=z_vrm(&p->vrm,f);
    for(int i=0;i<p->n_bulk_caps;i++) br[nb++]=z_decap_bank(&p->bulk_caps[i],f);
    br[nb++]=plane_impedance(&p->pwr_gnd_plane,f);
    for(int i=0;i<p->n_mlcc_banks;i++) br[nb++]=z_decap_bank(&p->mlcc_banks[i],f);
    double w=angular_freq(f);
    complex_z_t zp=cz_make(p->pkg_resistance_ohm,w*p->pkg_inductance_h);
    complex_z_t zd;
    if(p->die_capacitance_f>0&&w>0)
        zd=cz_make(p->die_resistance_ohm,-1.0/(w*p->die_capacitance_f));
    else zd=cz_make(1e12,0);
    br[nb++]=z_series(zp,zd);
    complex_z_t zt=z_multiple_parallel(br,nb);
    free(br); return zt; }

void pdn_impedance_sweep(const pdn_system_t *p, const freq_sweep_t *sw, freq_point_t *res) {
    if(!p||!sw||!res||sw->n_points<=0) return;
    for(int i=0;i<sw->n_points;i++){
        double f;
        if(sw->log_scale&&sw->f_start>0){
            double ls=log10(sw->f_start),le=log10(sw->f_stop);
            f=pow(10.0,ls+(le-ls)*i/(double)(sw->n_points-1)); }
        else f=sw->f_start+(sw->f_stop-sw->f_start)*i/(double)(sw->n_points-1);
        res[i].freq=f;
        res[i].impedance=pdn_impedance_at_freq(p,f);
        res[i].mag_z=cz_mag(res[i].impedance);
        res[i].phase_deg=cz_phase_deg(res[i].impedance); } }

double pdn_find_max_impedance(const freq_point_t *res, int n) {
    if(!res||n<=0) return 0.0;
    double mz=0.0;
    for(int i=0;i<n;i++) if(res[i].mag_z>mz) mz=res[i].mag_z;
    return mz; }

double pdn_find_peak(const freq_point_t *res, int n, double *pf) {
    if(!res||n<=0){if(pf)*pf=0.0;return 0.0;}
    int pi=0; double mz=res[0].mag_z;
    for(int i=1;i<n;i++){if(res[i].mag_z>mz){mz=res[i].mag_z;pi=i;}}
    if(pf)*pf=res[pi].freq;
    return mz; }

/* ========================================================================
 * Additional PDN Impedance Analysis Functions (L3-L6)
 * ======================================================================== */

/* L3: Convert impedance to admittance. Y = 1/Z = G + jB.
   G = R/(R^2+X^2), B = -X/(R^2+X^2) */
complex_z_t z_to_y(complex_z_t z) {
    double m2 = z.real*z.real + z.imag*z.imag;
    if(m2 < 1e-30) return cz_make(0,0);
    return cz_make(z.real/m2, -z.imag/m2);
}

/* L3: Convert admittance to impedance. Z = 1/Y */
complex_z_t y_to_z(complex_z_t y) {
    double m2 = y.real*y.real + y.imag*y.imag;
    if(m2 < 1e-30) return cz_make(1e12,0);
    return cz_make(y.real/m2, -y.imag/m2);
}

/* L3: Compute reflection coefficient Gamma = (Z - Z0)/(Z + Z0).
   Used for evaluating matching between PDN stages. */
complex_z_t reflection_coefficient(complex_z_t z, double z0) {
    double dr = z.real + z0, di = z.imag;
    double nr = z.real - z0, ni = z.imag;
    double dm2 = dr*dr + di*di;
    if(dm2 < 1e-30) return cz_make(1,0);
    return cz_make((nr*dr+ni*di)/dm2, (ni*dr-nr*di)/dm2);
}

/* L3: VSWR from reflection coefficient.
   VSWR = (1 + |Gamma|) / (1 - |Gamma|) */
double vswr_from_gamma(complex_z_t gamma) {
    double gmag = cz_mag(gamma);
    if(gmag >= 1.0) return 1e6;
    return (1.0 + gmag) / (1.0 - gmag);
}

/* L3: Return loss in dB. RL = -20*log10(|Gamma|) */
double return_loss_db(complex_z_t gamma) {
    double gmag = cz_mag(gamma);
    if(gmag < 1e-12) return 200.0;
    return -20.0 * log10(gmag);
}

/* L4: Maximum power transfer theorem applied to PDN.
   Source impedance Zs delivers max power to load when ZL = conj(Zs).
   For PDN: we want MINIMUM power transfer (low Z), opposite of matching! */
double max_power_available(complex_z_t z_source, double v_open) {
    double r = z_source.real;
    if(r <= 0) return 1e12;
    return v_open * v_open / (4.0 * r);
}

/* L4: Voltage divider in impedance domain.
   V_load = V_source * Z_load / (Z_source + Z_load)
   For PDN: Z_source = Zpdn, Z_load = effective load Z.
   This gives the actual voltage at the die. */
complex_z_t voltage_divider_z(complex_z_t v_in, complex_z_t z_src, complex_z_t z_load) {
    complex_z_t z_total = z_series(z_src, z_load);
    double tm2 = z_total.real*z_total.real + z_total.imag*z_total.imag;
    if(tm2 < 1e-30) return cz_make(0,0);
    double nr = v_in.real*z_load.real - v_in.imag*z_load.imag;
    double ni = v_in.real*z_load.imag + v_in.imag*z_load.real;
    return cz_make((nr*z_total.real+ni*z_total.imag)/tm2,
                   (ni*z_total.real-nr*z_total.imag)/tm2);
}

/* L5: Interpolate impedance at a specific frequency from sweep data.
   Uses log-linear interpolation on magnitude and linear on phase. */
complex_z_t pdn_interpolate_z(const freq_point_t *profile, int n, double freq) {
    if(!profile || n < 2) return cz_make(0,0);
    if(freq <= profile[0].freq) return profile[0].impedance;
    if(freq >= profile[n-1].freq) return profile[n-1].impedance;
    int i=0;
    while(i<n-1 && profile[i+1].freq < freq) i++;
    double f1=profile[i].freq, f2=profile[i+1].freq;
    double t=(log10(freq)-log10(f1))/(log10(f2)-log10(f1));
    double r=profile[i].impedance.real + t*(profile[i+1].impedance.real-profile[i].impedance.real);
    double x=profile[i].impedance.imag + t*(profile[i+1].impedance.imag-profile[i].impedance.imag);
    return cz_make(r,x);
}

/* L5: Compute the frequency-dependent inductance of PDN.
   L_eff(f) = Im{Z(f)} / (2*PI*f) */
double pdn_effective_inductance(const pdn_system_t *pdn, double freq_hz) {
    complex_z_t z = pdn_impedance_at_freq(pdn, freq_hz);
    double w = angular_freq(freq_hz);
    if(w <= 0) return 0;
    return z.imag / w;
}

/* L5: Compute the frequency-dependent capacitance of PDN.
   C_eff(f) = -1 / (2*PI*f * Im{Z(f)}), valid when Im{Z} < 0 */
double pdn_effective_capacitance(const pdn_system_t *pdn, double freq_hz) {
    complex_z_t z = pdn_impedance_at_freq(pdn, freq_hz);
    double w = angular_freq(freq_hz);
    if(w <= 0 || z.imag >= 0) return 1e12;
    return -1.0 / (w * z.imag);
}

/* L5: Compute the impedance profile slope in dB/decade.
   Useful for identifying capacitive (-20 dB/dec) vs inductive (+20 dB/dec) regions. */
double pdn_slope_db_per_decade(const freq_point_t *profile, int n, double freq) {
    if(!profile || n < 2) return 0;
    int i=0;
    while(i<n-1 && profile[i+1].freq < freq) i++;
    if(i<1 || i>=n-1) return 0;
    double f1=profile[i-1].freq, f2=profile[i+1].freq;
    double z1=to_db(profile[i-1].mag_z), z2=to_db(profile[i+1].mag_z);
    double decades=log10(f2/f1);
    if(decades<1e-6) return 0;
    return (z2-z1)/decades;
}

/* L6: Compute the required number of decoupling capacitors of a given type
   to achieve a target impedance at a specific frequency. */
int pdn_required_cap_count(double capacitance, double esl, double esr,
                            double mounting_l, double freq_hz, double zt) {
    double w = angular_freq(freq_hz);
    double z_per = sqrt(esr*esr + pow(w*(esl+mounting_l) - 1.0/(w*capacitance), 2));
    if(z_per < 1e-12) return 1;
    int n = (int)ceil(z_per / zt);
    return n < 1 ? 1 : n;
}

/* L6: Check if the PDN design is realizable with available components.
   Returns the limiting frequency above which Ztarget cannot be met. */
double pdn_realizability_limit(const pdn_system_t *pdn, const freq_sweep_t *sw, double zt) {
    if(!pdn || !sw) return 0;
    freq_point_t *res = (freq_point_t*)malloc(sw->n_points * sizeof(freq_point_t));
    if(!res) return 0;
    pdn_impedance_sweep(pdn, sw, res);
    double limit_f = sw->f_start;
    for(int i=0; i<sw->n_points; i++) {
        if(res[i].mag_z > zt) {
            limit_f = res[i].freq;
            break;
        }
    }
    free(res);
    return limit_f;
}

/* L6: Optimize mounting inductance allocation.
   Given a total mounting inductance budget, distribute it optimally
   among different capacitor banks to minimize peak impedance. */
void pdn_optimize_mounting_l(double total_l_budget, decap_bank_t *banks,
                              int n_banks) {
    if(!banks || n_banks <= 0) return;
    /* Simple heuristic: allocate inversely proportional to capacitance.
       Smaller caps get lower mounting L (closer to die). */
    double total_c = 0;
    for(int i=0; i<n_banks; i++) total_c += banks[i].cap_model.capacitance;
    if(total_c <= 0) return;
    for(int i=0; i<n_banks; i++) {
        double weight = 1.0 / (banks[i].cap_model.capacitance * n_banks);
        banks[i].mounting_l_h = total_l_budget * weight;
        if(banks[i].mounting_l_h < 0.1e-9) banks[i].mounting_l_h = 0.1e-9;
    }
}

/* L6: Compute the impedance contribution of each PDN stage.
   Returns the stage with the largest contribution at given frequency.
   0=VRM, 1=Bulk, 2=Plane, 3+=MLCC banks */
int pdn_dominant_stage(const pdn_system_t *pdn, double freq_hz) {
    if(!pdn) return -1;
    double max_z = 0; int dominant = -1;
    complex_z_t stages[16];
    int n = 0;
    stages[n] = z_vrm(&pdn->vrm, freq_hz); n++;
    for(int i=0; i<pdn->n_bulk_caps; i++)
        stages[n++] = z_decap_bank(&pdn->bulk_caps[i], freq_hz);
    for(int i=0; i<pdn->n_mlcc_banks; i++)
        stages[n++] = z_decap_bank(&pdn->mlcc_banks[i], freq_hz);
    for(int i=0; i<n; i++) {
        double m = cz_mag(stages[i]);
        if(m > max_z) { max_z = m; dominant = i; }
    }
    return dominant;
}

/* L6: Nyquist plot data preparation for PDN impedance.
   Generates real and imaginary parts for Nyquist plotting. */
void pdn_nyquist_data(const freq_point_t *profile, int n,
                      double *reals, double *imags) {
    if(!profile || !reals || !imags) return;
    for(int i=0; i<n; i++) {
        reals[i] = profile[i].impedance.real;
        imags[i] = profile[i].impedance.imag;
    }
}

/* L6: Bode plot data (magnitude in dB and phase in degrees). */
void pdn_bode_data(const freq_point_t *profile, int n,
                   double *freqs, double *mag_db, double *phase) {
    if(!profile || !freqs || !mag_db || !phase) return;
    for(int i=0; i<n; i++) {
        freqs[i] = profile[i].freq;
        mag_db[i] = to_db(profile[i].mag_z);
        phase[i] = profile[i].phase_deg;
    }
}

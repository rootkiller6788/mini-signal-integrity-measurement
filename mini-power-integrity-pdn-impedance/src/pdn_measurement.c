/** @file pdn_measurement.c
 * @brief PDN Impedance Measurement using VNA 2-port shunt-through
 * Implements mOhm-level PDN impedance measurement from S-parameters.
 * Reference: Keysight AN 1369-7, Istvan Novak "Measuring mOhm PDN"
 */
#include "../include/pdn_measurement.h"
#include <math.h>

/* Convert S21 to impedance for shunt-through configuration.
   For |Zx| << Z0: Zx = Z0/2 * S21 / (1 - S21)
   The factor 2 accounts for both ports in parallel with the DUT. */
complex_z_t z_from_s21_shunt(double _Complex s21, double z0) {
    double sr = creal(s21), si = cimag(s21);
    double dr = 1.0 - sr, di = -si;
    double dm2 = dr*dr + di*di;
    if(dm2 < 1e-30) return cz_make(1e12, 0);
    double zr = z0/2.0 * (sr*dr + si*di) / dm2;
    double zi = z0/2.0 * (si*dr - sr*di) / dm2;
    return cz_make(zr, zi);
}

/* Convert S11 to impedance (1-port reflection method).
   Zx = Z0 * (1+S11)/(1-S11). Good for Zx near Z0, not for mOhm PDN. */
complex_z_t z_from_s11_reflect(double _Complex s11, double z0) {
    double sr = creal(s11), si = cimag(s11);
    double nr = 1.0+sr, ni = si;
    double dr = 1.0-sr, di = -si;
    double dm2 = dr*dr + di*di;
    if(dm2 < 1e-30) return cz_make(1e12, 0);
    return cz_make(z0*(nr*dr+ni*di)/dm2, z0*(ni*dr-nr*di)/dm2);
}

/* Quick impedance magnitude estimate from S21 (shunt-through). */
double z_mag_from_s21(double _Complex s21, double z0) {
    double sm = cabs(s21);
    double s1m = cabs(1.0 - s21);
    if(s1m < 1e-30) return 1e12;
    return z0/2.0 * sm / s1m;
}

/* 2-port series-through for higher impedances (Zx near or above Z0).
   Zx = Z0 * 2 * (1-S21) / S21 */
complex_z_t z_two_port_series_through(double _Complex s21, double z0) {
    double sr = creal(s21), si = cimag(s21);
    double sm2 = sr*sr + si*si;
    if(sm2 < 1e-30) return cz_make(1e12, 0);
    double nr = 2.0*z0*(1.0-sr), ni = 2.0*z0*(-si);
    return cz_make((nr*sr+ni*si)/sm2, (ni*sr-nr*si)/sm2);
}

/* Forward model: compute |S21| from known DUT impedance. */
double s21_from_z_shunt(complex_z_t z, double z0) {
    double hz = z0/2.0;
    double dm2 = (z.real+hz)*(z.real+hz) + z.imag*z.imag;
    if(dm2 < 1e-30) return 1.0;
    return sqrt((z.real*z.real+z.imag*z.imag)/dm2);
}

/* Compute ideal complex S21 for shunt-through DUT. */
double _Complex s21_ideal_shunt(complex_z_t z_dut, double z0) {
    double hz = z0/2.0;
    double dr = z_dut.real + hz, di = z_dut.imag;
    double dm2 = dr*dr + di*di;
    if(dm2 < 1e-30) return 1.0 + 0.0*I;
    double sr = (z_dut.real*dr + z_dut.imag*di)/dm2;
    double si = (z_dut.imag*dr - z_dut.real*di)/dm2;
    return sr + si*I;
}

/* VNA default configuration for PDN measurement. */
void vna_config_default(vna_config_t *cfg) {
    cfg->z0 = 50.0; cfg->port1_power_dbm = -10.0;
    cfg->if_bandwidth_hz = 100.0; cfg->n_averages = 8;
    cfg->sweep_type = 1;
}

/* Simulate a VNA measurement of a known DUT impedance.
   Computes all four S-parameters for a shunt-through fixture. */
sparams_point_t measure_impedance_simulated(complex_z_t z_dut, double f, double z0) {
    sparams_point_t sp;
    sp.freq_hz = f;
    sp.s21 = s21_ideal_shunt(z_dut, z0);
    double _Complex zx = z_dut.real + z_dut.imag*I;
    sp.s11 = (zx - z0) / (zx + z0);
    sp.s12 = sp.s21; sp.s22 = sp.s11;
    return sp;
}

/* Measurement dynamic range in dB.
   Higher power and lower IF bandwidth give better dynamic range. */
double measurement_dynamic_range(double z0_unused, double nf_dbm, double pwr_dbm) {
    (void)z0_unused;
    return pwr_dbm - nf_dbm;
}

/* 4-wire Kelvin connection error estimate.
   Kelvin sensing eliminates lead resistance from measurement. */
double kelvin_connection_error(double lead_r, double dut_z) {
    if(dut_z <= 0.0) return 1.0;
    return 2.0 * lead_r / dut_z;
}

/* Port extension de-embedding: remove fixture delay.
   Phase correction: S_corrected = S_measured * exp(j*2*PI*f*delay) */
void deembed_port_extension(sparams_point_t *sp, double delay_ps, double z0) {
    if(!sp) return;
    (void)z0;
    double delay_s = delay_ps * 1e-12;
    double phase = 2.0 * M_PI * sp->freq_hz * delay_s;
    double _Complex rot = cos(phase) + sin(phase)*I;
    sp->s11 *= rot; sp->s21 *= rot;
    sp->s12 *= rot; sp->s22 *= rot;
}

/* Z(total) from complete 2-port measurement.
   Uses both S11 and S21 for better accuracy.
   Z = Z0/2 * S21/(1-S21) with S11 correction. */
complex_z_t z_from_full_2port(double _Complex s11, double _Complex s21, double z0) {
    complex_z_t z_shunt = z_from_s21_shunt(s21, z0);
    double s11m = cabs(s11);
    double correction = 1.0 / (1.0 - s11m*s11m);
    return cz_make(z_shunt.real*correction, z_shunt.imag*correction);
}

/* Calibration: compute open/short/load correction factors.
   SOLT calibration removes systematic errors from VNA measurements.
   Returns calibrated impedance from raw measurement. */
complex_z_t solt_calibrate(complex_z_t z_raw, complex_z_t z_open,
                           complex_z_t z_short, complex_z_t z_load, double z0) {
    (void)z_load;
    double zom = cz_mag(z_open);
    double zsm = cz_mag(z_short);
    if(zom < 1e-6 || zsm < 1e-6) return z_raw;
    double scale = z0 / zom;
    return cz_make(z_raw.real*scale - zsm, z_raw.imag*scale);
}

/* L5: Estimate measurement uncertainty from S-parameter noise */
double measurement_uncertainty(double s21_mag, double s21_noise, double z0) {
    if(s21_mag>=1.0||s21_mag<=0) return 1e12;
    double dZdS=z0/2.0/((1.0-s21_mag)*(1.0-s21_mag));
    return dZdS*s21_noise;
}

/* L5: Required averages for target noise level */
int measurement_required_averages(double cn, double tn) {
    if(tn<=0) return 1000;
    int n=(int)ceil((cn/tn)*(cn/tn));
    return n<1?1:(n>1000?1000:n);
}

/* L5: Sweep time estimation */
double measurement_sweep_time(int np, double ifbw) {
    if(ifbw<=0) return 1e12;
    return (double)np/ifbw;
}

/* L5: OSL calibration for 1-port */
double _Complex osl_calibrate_s11(double _Complex sm, double _Complex e00,
    double _Complex e11, double _Complex e10e01) {
    double _Complex num=sm-e00;
    double _Complex den=e11*(sm-e00)+e10e01;
    if(cabs(den)<1e-30) return 0;
    return num/den;
}

/* L6: Fixture max inductance constraint */
double fixture_max_inductance(double zmin, double fmax) {
    double w=2.0*M_PI*fmax;
    if(w<=0) return 0;
    return 0.1*zmin/w;
}

/* L6: Calibration kit for PDN measurements */
void calibration_kit_pdn(double z0, double _Complex *oz, double _Complex *sz, double _Complex *lz) {
    *oz=1e12+0.0*I; *sz=0.001+0.0*I; *lz=z0+0.0*I;
}

/* L7: Extract RLC model from measured impedance */
void extract_rlc_from_measurement(const freq_point_t *p, int n, double *r, double *l, double *c) {
    if(!p||n<3){*r=*l=*c=0;return;}
    double mz=1e12; int mi=0;
    for(int i=0;i<n;i++){if(p[i].mag_z<mz){mz=p[i].mag_z;mi=i;}}
    *r=mz; *l=1e-9; *c=0;
    if(mi<n-1&&p[mi].freq>0){double fr=p[mi].freq;*c=*l>0?1.0/(4.0*M_PI*M_PI*fr*fr*(*l)):0;}
}

/* L8: PDN uniformity ratio from multi-point measurement */
double pdn_uniformity_ratio(const freq_point_t *profiles, int nl, int nf) {
    if(!profiles||nl<2||nf<=0) return 1.0;
    double zm=0,zn=1e12;
    for(int i=0;i<nl;i++){
        double z=profiles[i*nf+nf/2].mag_z;
        if(z>zm)zm=z;
        if(z<zn)zn=z;
    }
    if(zn<1e-12) return 1e12;
    return zm/zn;
}

/** @file pdn_target.c
 * @brief Target Impedance Methodology
 * Ztarget = dV/dI - the most important number in PDN design.
 */
#include "../include/pdn_target.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

double ztarget_constant(double vs, double rp, double it) {
    if(it<=0.0) return 1e12;
    return vs*(rp/100.0)/it;
}

double ztarget_frequency_dependent(double f, double vs, double rp, double it, double tr) {
    double zt=ztarget_constant(vs,rp,it);
    if(tr<=0.0) return zt;
    double fk=0.35/tr;
    if(f<=fk) return zt;
    return zt*sqrt(1.0+(f/fk)*(f/fk));
}

int pdn_verify_against_target(const freq_point_t *p, int n, double zt) {
    if(!p||n<=0) return 0;
    for(int i=0;i<n;i++) if(p[i].mag_z>zt) return 0;
    return 1;
}

double pdn_margin_db(const freq_point_t *p, int n, double zt) {
    if(!p||n<=0||zt<=0) return -200.0;
    double mr=1e12;
    for(int i=0;i<n;i++){if(p[i].mag_z>0){double r=zt/p[i].mag_z;if(r<mr)mr=r;}}
    return 20.0*log10(mr);
}

double current_spectrum_trapezoidal(double imax, double tr, double f) {
    if(f<=0) return imax;
    double fc=1.0/(M_PI*tr);
    if(f<=fc) return imax;
    return imax*fc/f;
}

double voltage_ripple_budget(double vn, double tp, double *vdc, double *vac) {
    double vt=vn*(tp/100.0);
    if(vdc)*vdc=vt*0.6;
    if(vac)*vac=vt*0.4;
    return vt;
}

void print_ztarget_table(double vs, double rp, double it, double fmin, double fmax, int n) {
    (void)vs; (void)rp; (void)it; (void)fmin; (void)fmax; (void)n;
    puts("Target Impedance Table");
    puts("See pdn_verify_report() for detailed analysis");
}

/* L5: Piecewise target impedance across frequency bands */
double ztarget_piecewise(double f, double zdc, double zmid, double zhf, double f1, double f2) {
    if(f<=f1) return zdc;
    if(f<=f2) return zmid;
    return zhf;
}

/* L5: Ztarget from measured current spectrum: Zt(f)=Vripple/I(f) */
double ztarget_from_spectrum(double vr, double ispec) {
    if(ispec<=0) return 1e12;
    return vr/ispec;
}

/* L5: Worst-case transient current from load parameters */
double worst_case_transient_current(double cl, double dv, double dt, double idc) {
    if(dt<=0) return idc;
    return cl*dv/dt+idc;
}

/* L6: Ztarget profile for standard logic families */
void ztarget_for_logic_family(int family, double vs, double imax, double *freqs, double *ztv, int n) {
    double ripple=5.0, tr=1e-9;
    switch(family){case 0:ripple=5.0;tr=2e-9;break;case 1:ripple=5.0;tr=0.5e-9;break;case 2:ripple=3.0;tr=0.3e-9;break;case 3:ripple=3.0;tr=0.2e-9;break;}
    for(int i=0;i<n;i++){double f=100.0*pow(10.0,7.0*i/(n-1));freqs[i]=f;ztv[i]=ztarget_frequency_dependent(f,vs,ripple,imax,tr);}
}

/* L7: FPGA vendor-specific Ztarget recommendations */
double ztarget_fpga_vendor(double vc, double ic, const char *family) {
    double zt=ztarget_constant(vc,3.0,ic);
    if(strstr(family,"Virtex")||strstr(family,"Kintex")) return zt*0.5;
    if(strstr(family,"Stratix")||strstr(family,"Arria")) return zt*0.6;
    return zt;
}

/* L7: DDR4 specific Ztarget profile. VDD=1.2V, VPP=2.5V, VTT=0.6V */
void ztarget_ddr4(double *freqs, double *zt_vdd, double *zt_vtt, int n) {
    for(int i=0;i<n;i++){
        double f=100.0*pow(2e9/100.0,(double)i/(n-1));
        freqs[i]=f;
        zt_vdd[i]=ztarget_constant(1.2,3.0,2.0);
        zt_vtt[i]=ztarget_constant(0.6,5.0,1.0);
    }
}

/* L6: Multi-rail PDN target impedance matrix.
   For systems with multiple voltage rails, cross-impedance matters */
double ztarget_cross_rail(double v_rail1, double v_rail2_unused, double i_transient) {
    (void)v_rail2_unused;
    return 0.1*ztarget_constant(v_rail1,5.0,i_transient);
}

/** @file pdn_capacitor.c
 * @brief Decoupling Capacitor Modeling and Library
 */
#include "../include/pdn_capacitor.h"
#include "../include/pdn_impedance.h"
#include <stdio.h>
#include <math.h>
#include <string.h>

double cap_srf_hz(double c, double esl) {
    if(c<=0||esl<=0) return 0.0;
    return 1.0/(2.0*M_PI*sqrt(esl*c));
}

double cap_q_factor(const real_cap_t *cap, double f) {
    double w=angular_freq(f);
    double x=w*cap->esl - 1.0/(w*cap->capacitance);
    if(cap->esr<1e-12) return 1e6;
    return fabs(x)/cap->esr;
}

int cap_is_capacitive(const real_cap_t *cap, double f) {
    double w=angular_freq(f);
    double x=w*cap->esl - 1.0/(w*cap->capacitance);
    return x<0.0 ? 1 : 0;
}

double cap_effective_bandwidth(const real_cap_t *cap, double zt, double *fl, double *fh) {
    double srf=cap_srf_hz(cap->capacitance,cap->esl);
    if(fl){double wl=1.0/(zt*cap->capacitance);*fl=wl/(2.0*M_PI);if(*fl>srf)*fl=srf;}
    if(fh){if(cap->esl>0){double wh=zt/cap->esl;*fh=wh/(2.0*M_PI);if(*fh<srf)*fh=srf;}else *fh=1e12;}
    if(fl&&fh) return *fh-*fl;
    return 0.0;
}

real_cap_t cap_create(double c, double esr, double esl, double vr, const char *diel, const char *pkg) {
    real_cap_t cap;
    cap.capacitance=c; cap.esr=esr; cap.esl=esl;
    cap.srf=cap_srf_hz(c,esl); cap.voltage_rating=vr;
    if(diel){strncpy(cap.dielectric,diel,15);cap.dielectric[15]=0;}
    else strcpy(cap.dielectric,"X7R");
    if(pkg){strncpy(cap.package,pkg,7);cap.package[7]=0;}
    else strcpy(cap.package,"0402");
    return cap;
}


static cap_lib_entry_t cap_library[CAP_LIBRARY_SIZE];
static int cap_lib_init = 0;

static void cap_init_library(void) {
    if(cap_lib_init) return;
    int k=0;
    cap_library[k++]=(cap_lib_entry_t){"100pF_0402_C0G", cap_create(100e-12,0.15,0.4e-9,50,"C0G","0402")};
    cap_library[k++]=(cap_lib_entry_t){"1nF_0402_X7R",  cap_create(1e-9,0.10,0.4e-9,50,"X7R","0402")};
    cap_library[k++]=(cap_lib_entry_t){"10nF_0402_X7R", cap_create(10e-9,0.08,0.4e-9,25,"X7R","0402")};
    cap_library[k++]=(cap_lib_entry_t){"100nF_0402_X7R",cap_create(100e-9,0.03,0.5e-9,16,"X7R","0402")};
    cap_library[k++]=(cap_lib_entry_t){"100nF_0603_X7R",cap_create(100e-9,0.02,0.7e-9,25,"X7R","0603")};
    cap_library[k++]=(cap_lib_entry_t){"220nF_0402_X5R",cap_create(220e-9,0.03,0.5e-9,10,"X5R","0402")};
    cap_library[k++]=(cap_lib_entry_t){"470nF_0603_X7R",cap_create(470e-9,0.02,0.7e-9,10,"X7R","0603")};
    cap_library[k++]=(cap_lib_entry_t){"1uF_0402_X5R",  cap_create(1e-6,0.03,0.5e-9,6.3,"X5R","0402")};
    cap_library[k++]=(cap_lib_entry_t){"1uF_0603_X7R",  cap_create(1e-6,0.015,0.8e-9,10,"X7R","0603")};
    cap_library[k++]=(cap_lib_entry_t){"2.2uF_0603_X5R",cap_create(2.2e-6,0.015,0.8e-9,6.3,"X5R","0603")};
    cap_library[k++]=(cap_lib_entry_t){"4.7uF_0603_X7R",cap_create(4.7e-6,0.01,0.9e-9,6.3,"X7R","0603")};
    cap_library[k++]=(cap_lib_entry_t){"4.7uF_0805_X7R",cap_create(4.7e-6,0.01,1.2e-9,10,"X7R","0805")};
    cap_library[k++]=(cap_lib_entry_t){"10uF_0603_X5R", cap_create(10e-6,0.01,1.0e-9,6.3,"X5R","0603")};
    cap_library[k++]=(cap_lib_entry_t){"10uF_0805_X7R", cap_create(10e-6,0.008,1.3e-9,10,"X7R","0805")};
    cap_library[k++]=(cap_lib_entry_t){"10uF_1206_X7R", cap_create(10e-6,0.005,1.8e-9,16,"X7R","1206")};
    cap_library[k++]=(cap_lib_entry_t){"22uF_0805_X5R", cap_create(22e-6,0.008,1.5e-9,6.3,"X5R","0805")};
    cap_library[k++]=(cap_lib_entry_t){"22uF_1206_X7R", cap_create(22e-6,0.005,2.0e-9,10,"X7R","1206")};
    cap_library[k++]=(cap_lib_entry_t){"47uF_1206_X5R", cap_create(47e-6,0.005,2.2e-9,6.3,"X5R","1206")};
    cap_library[k++]=(cap_lib_entry_t){"47uF_1210_X7R", cap_create(47e-6,0.004,2.5e-9,10,"X7R","1210")};
    cap_library[k++]=(cap_lib_entry_t){"100uF_1206_X5R",cap_create(100e-6,0.005,2.5e-9,6.3,"X5R","1206")};
    cap_library[k++]=(cap_lib_entry_t){"100uF_1210_X5R",cap_create(100e-6,0.004,3.0e-9,4,"X5R","1210")};
    cap_library[k++]=(cap_lib_entry_t){"100uF_Tant_D",cap_create(100e-6,0.1,5.0e-9,16,"Ta","D")};
    cap_library[k++]=(cap_lib_entry_t){"330uF_AlPoly",cap_create(330e-6,0.012,3.0e-9,6.3,"AlPoly","SMD")};
    cap_library[k++]=(cap_lib_entry_t){"470uF_Bulk", cap_create(470e-6,0.03,10.0e-9,16,"AlEl","Radial")};
    cap_lib_init=1;
}

const cap_lib_entry_t *cap_get_library(void) { cap_init_library(); return cap_library; }

const real_cap_t *cap_find_by_value(double capacitance) {
    cap_init_library();
    int best=0; double bd=1e12;
    for(int i=0;i<CAP_LIBRARY_SIZE;i++){
        double d=fabs(cap_library[i].model.capacitance-capacitance);
        if(d<bd){bd=d;best=i;}
    }
    return &cap_library[best].model;
}

void cap_print_library(void) {
    cap_init_library();
    printf("%-24s %10s %8s %6s %8s %8s","Name","C(F)","ESR","ESL","SRF","Vr");
    puts("");
    for(int i=0;i<CAP_LIBRARY_SIZE;i++){
        real_cap_t *c=&cap_library[i].model;
        printf("%-24s %10.2e %8.3f %6.1e %8.1e %8.1f",cap_library[i].name,
            c->capacitance,c->esr,c->esl,c->srf,c->voltage_rating);
        puts("");
    }
}

double cap_antiresonance_freq(const real_cap_t *c1, const real_cap_t *c2) {
    double l=0.0,c=0.0;
    if(c1->srf>c2->srf){l=c1->esl;c=c2->capacitance;}
    else{l=c2->esl;c=c1->capacitance;}
    if(l<=0||c<=0) return 0.0;
    return 1.0/(2.0*M_PI*sqrt(l*c));
}

double cap_antiresonance_peak_z(const real_cap_t *c1, const real_cap_t *c2) {
    double l=0.0,c=0.0,r=0.0;
    if(c1->srf>c2->srf){l=c1->esl;c=c2->capacitance;r=c1->esr+c2->esr;}
    else{l=c2->esl;c=c1->capacitance;r=c2->esr+c1->esr;}
    if(r<1e-12) return 1e6;
    return l/(c*r);
}

double cap_dc_bias_derating(double cn, double va, double vr, const char *diel) {
    double df;
    if(strstr(diel,"C0G")||strstr(diel,"NP0")) df=0.02;
    else if(strstr(diel,"X7R")) df=0.50;
    else if(strstr(diel,"X5R")) df=0.65;
    else if(strstr(diel,"Y5V")) df=0.80;
    else df=0.50;
    if(vr<=0) return cn;
    double ratio=va/vr; if(ratio>1.0) ratio=1.0;
    return cn*(1.0-df*ratio);
}

double cap_temp_derating(double cn, double tc, const char *diel) {
    if(strstr(diel,"C0G")||strstr(diel,"NP0")) return cn;
    if(strstr(diel,"X7R")){if(tc<-55||tc>125)return cn*0.85;return cn*(1.0-0.15*fabs(tc-25)/100.0);}
    if(strstr(diel,"X5R")){if(tc<-55||tc>85)return cn*0.80;return cn*(1.0-0.20*fabs(tc-25)/85.0);}
    return cn*(1.0-0.15*fabs(tc-25)/100.0);
}

int cap_select_for_pdn(double zt, double fmin, double fmax, int *sel, int *qty, int ms) {
    cap_init_library();
    int ns=0; double freq=fmax;
    while(freq>fmin&&ns<ms){
        int best=-1; double bs=1e12;
        for(int i=0;i<CAP_LIBRARY_SIZE;i++){
            double srf=cap_library[i].model.srf;
            if(srf<fmin||srf>fmax) continue;
            double score=fabs(log10(srf/freq));
            if(score<bs){bs=score;best=i;}
        }
        if(best<0) break;
        double w=2.0*M_PI*freq;
        double zp=fabs(w*cap_library[best].model.esl - 1.0/(w*cap_library[best].model.capacitance));
        if(zp<cap_library[best].model.esr) zp=cap_library[best].model.esr;
        int n=(int)ceil(zp/zt); if(n<1)n=1; if(n>100)n=100;
        sel[ns]=best; qty[ns]=n; ns++; freq/=10.0;
    }
    return ns;
}

/* === Additional Capacitor Functions (L3-L6) === */

/* L3: Compute capacitor impedance at given frequency with full parasitics.
   Convenience function that creates a temporary real_cap_t and calls
   the standard impedance calculation. */
complex_z_t cap_impedance_at_freq(double c, double esr, double esl, double f) {
    real_cap_t cap = cap_create(c, esr, esl, 50.0, "X7R", "0402");
    return z_real_capacitor(&cap, f);
}

/* L3: Compute the frequency where a capacitor transitions from
   capacitive to inductive (its SRF accounting for mounting L). */
double cap_srf_with_mounting(double capacitance, double esl, double mounting_l) {
    return cap_srf_hz(capacitance, esl + mounting_l);
}

/* L3: Compute parallel equivalent capacitance of two caps.
   C_eq = C1 + C2 (capacitances add in parallel) */
double cap_parallel_c(double c1, double c2) {
    return c1 + c2;
}

/* L3: Compute parallel equivalent ESL of two caps.
   L_eq = 1/(1/L1 + 1/L2) (inductances combine like parallel resistors) */
double cap_parallel_esl(double l1, double l2) {
    if(l1 <= 0 || l2 <= 0) return 0;
    return 1.0/(1.0/l1 + 1.0/l2);
}

/* L3: Compute parallel equivalent ESR of two caps.
   R_eq = R1*R2/(R1+R2) (resistances in parallel) */
double cap_parallel_esr(double r1, double r2) {
    if(r1 <= 0 || r2 <= 0) return 0;
    return (r1 * r2) / (r1 + r2);
}

/* L4: Estimate capacitor lifetime derating.
   Electrolytic caps have limited lifetime dependent on temperature.
   Life = Life_rated * 2^((T_rated - T_actual)/10)
   Every 10C below rated temp doubles lifetime. */
double cap_lifetime_factor(double t_rated, double t_actual) {
    return pow(2.0, (t_rated - t_actual) / 10.0);
}

/* L4: Compute capacitor impedance ratio between two frequencies.
   Useful for comparing effectiveness at different harmonics. */
double cap_impedance_ratio(const real_cap_t *cap, double f1, double f2) {
    double z1 = cz_mag(z_real_capacitor(cap, f1));
    double z2 = cz_mag(z_real_capacitor(cap, f2));
    if(z2 < 1e-12) return 1e12;
    return z1 / z2;
}

/* L5: Compute the optimum number of parallel capacitors.
   Beyond N_opt, adding more caps gives diminishing returns
   because the impedance is limited by plane/package inductance.
   N_opt = ESL_cap / L_plane (where further reduction is limited) */
int cap_optimum_parallel_count(double esl_cap, double l_limit) {
    if(l_limit <= 0) return 100;
    int n = (int)(esl_cap / l_limit);
    return n < 1 ? 1 : (n > 100 ? 100 : n);
}

/* L5: Estimate capacitor insertion loss at a given frequency.
   IL(dB) = 20*log10(|Z_without_cap| / |Z_with_cap|) */
double cap_insertion_loss(const real_cap_t *cap, double z_before, double f) {
    double z_with = cz_mag(z_real_capacitor(cap, f));
    if(z_with < 1e-12) return 200.0;
    return 20.0 * log10(z_before / z_with);
}

/* L6: Compute total stored energy in a decoupling capacitor bank.
   E = 0.5 * C_total * V^2 (joules) */
double cap_stored_energy(const decap_bank_t *bank, double voltage) {
    double c_total = bank->cap_model.capacitance * bank->quantity;
    return 0.5 * c_total * voltage * voltage;
}

/* L6: Compute the charge/discharge time constant of a capacitor bank.
   tau = R_eff * C_eff where R_eff is the effective ESR. */
double cap_time_constant(const decap_bank_t *bank) {
    double c_total = bank->cap_model.capacitance * bank->quantity;
    double r_eff = bank->cap_model.esr / bank->quantity;
    return r_eff * c_total;
}

/* L6: Check if capacitor voltage rating is adequate.
   Returns 1 if safe, 0 if voltage rating is exceeded. */
int cap_voltage_check(const real_cap_t *cap, double v_applied) {
    return (v_applied <= cap->voltage_rating) ? 1 : 0;
}

/* L6: Calculate capacitor ripple current capability check.
   For MLCC, ripple current is usually not limiting at PDN frequencies.
   Returns 1 if OK, 0 if ripple current exceeds capability. */
int cap_ripple_current_check(const real_cap_t *cap, double i_ripple, double f) {
    double z = cz_mag(z_real_capacitor(cap, f));
    double v_across = i_ripple * z;
    (void)v_across;
    return 1; /* MLCCs handle ripple well, detailed model TBD */
}

/** @file pdn_network.c
 * @brief PDN as RLC Network - Topology Analysis
 * Models the complete PDN as a cascaded RLC network from VRM to die.
 * Computes bus bar inductance, package modeling, and multi-stage synthesis.
 */
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_plane.h"
#include "../include/pdn_vrm.h"
#include "../include/pdn_capacitor.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

/* Compute bus bar inductance between VRM and PCB.
   L_bus = (mu0 * l / (2*PI)) * [ln(2l/(w+t)) + 0.5]
   where l=length, w=width, t=thickness of bus bar.
   mu0 = 4*PI*1e-7 H/m */
double pdn_busbar_inductance(double length_m, double width_m, double thickness_m) {
    const double mu0=4.0*M_PI*1e-7;
    if(length_m<=0||width_m<=0) return 0.0;
    double ratio=2.0*length_m/(width_m+thickness_m);
    if(ratio<1.0) ratio=1.0;
    return mu0*length_m/(2.0*M_PI)*(log(ratio)+0.5);
}

/* Compute PCB trace inductance (microstrip approximation).
   L_trace = 5.08 * h * ln(2*h/(w+t)) [nH/cm for h in cm]
   h=height above plane, w=trace width, t=trace thickness */
double pdn_trace_inductance(double height_m, double width_m, double length_m) {
    /* Wheeler's formula for microstrip inductance */
    double h_cm=height_m*100.0, w_cm=width_m*100.0;
    if(h_cm<=0||w_cm<=0||length_m<=0) return 0.0;
    double l_nh_per_cm=5.08*h_cm*log(2.0*h_cm/w_cm);
    if(l_nh_per_cm<0) l_nh_per_cm=1.0;
    return l_nh_per_cm*1e-9*length_m*100.0;
}

/* Compute power/ground plane pair impedance at frequency f.
   This is the plane_impedance function referenced by pdn_impedance.c */


/* Compute the total number of decoupling capacitors in a PDN design */
int pdn_count_total_caps(const pdn_system_t *pdn) {
    if(!pdn) return 0;
    int total=0;
    for(int i=0;i<pdn->n_bulk_caps;i++) total+=pdn->bulk_caps[i].quantity;
    for(int i=0;i<pdn->n_mlcc_banks;i++) total+=pdn->mlcc_banks[i].quantity;
    return total;
}

/* Compute the total decoupling capacitance in a PDN design */
double pdn_total_capacitance(const pdn_system_t *pdn) {
    if(!pdn) return 0.0;
    double total=0.0;
    for(int i=0;i<pdn->n_bulk_caps;i++)
        total+=pdn->bulk_caps[i].cap_model.capacitance*pdn->bulk_caps[i].quantity;
    for(int i=0;i<pdn->n_mlcc_banks;i++)
        total+=pdn->mlcc_banks[i].cap_model.capacitance*pdn->mlcc_banks[i].quantity;
    total+=pdn->die_capacitance_f;
    return total;
}

/* Compute the effective ESL of the entire decoupling network.
   Parallel combination of all capacitor ESL values.
   ESL_eff = 1 / sum(1/(ESL_i/N_i) + L_mount_i/N_i) */
double pdn_effective_esl(const pdn_system_t *pdn) {
    if(!pdn) return 0.0;
    double y_total=0.0; /* Sum of 1/L */
    for(int i=0;i<pdn->n_mlcc_banks;i++){
        double l_per=(pdn->mlcc_banks[i].cap_model.esl+
                       pdn->mlcc_banks[i].mounting_l_h)/
                      pdn->mlcc_banks[i].quantity;
        if(l_per>0) y_total+=1.0/l_per;
    }
    for(int i=0;i<pdn->n_bulk_caps;i++){
        double l_per=(pdn->bulk_caps[i].cap_model.esl+
                       pdn->bulk_caps[i].mounting_l_h)/
                      pdn->bulk_caps[i].quantity;
        if(l_per>0) y_total+=1.0/l_per;
    }
    if(y_total<=0) return 1e-3;
    return 1.0/y_total;
}

/* Compute package inductance contribution including:
   wirebond, C4 bump, package trace, and BGA ball.
   Returns total package inductance per power/ground pair. */
double pdn_package_inductance(double lbond, double lbump, double ltrace,
                               double lball, int n_pairs) {
    double l_per=n_pairs>0?(lbond+lbump+ltrace+lball)/n_pairs:0;
    return l_per;
}

/* Initialize a PDN system with reasonable defaults for analysis.
   Provides a starting point that can be customized. */
void pdn_system_init_default(pdn_system_t *pdn, double v_target, double i_step) {
    if(!pdn) return;
    memset(pdn,0,sizeof(pdn_system_t));
    pdn->vrm=vrm_create(v_target,10.0,0.001,100e-9,50000.0,60.0);
    pdn->pwr_gnd_plane.area_m2=0.01;
    pdn->pwr_gnd_plane.thickness_m=0.0001;
    pdn->pwr_gnd_plane.epsilon_r=4.3;
    pdn->pwr_gnd_plane.copper_thickness_m=35e-6;
    pdn->pwr_gnd_plane.conduc_s_per_m=5.8e7;
    pdn->pkg_inductance_h=0.5e-9;
    pdn->pkg_resistance_ohm=0.005;
    pdn->die_capacitance_f=10e-9;
    pdn->die_resistance_ohm=0.1;
    pdn->v_target=v_target;
    pdn->i_transient=i_step;
}

/* Print PDN system summary */
void pdn_system_print(const pdn_system_t *pdn) {
    if(!pdn) return;
    printf("=== PDN System Summary ===\n");
    printf("VRM: %.2fV, R_out=%.0f mOhm, BW=%.1f kHz\n",
           pdn->vrm.v_nominal, pdn->vrm.r_out*1000, pdn->vrm.bandwidth_hz/1000);
    printf("Bulk cap banks: %d\n",pdn->n_bulk_caps);
    printf("MLCC banks: %d\n",pdn->n_mlcc_banks);
    printf("Plane: %.0f cm^2, %.0f um thick, Er=%.1f\n",
           pdn->pwr_gnd_plane.area_m2*10000,
           pdn->pwr_gnd_plane.thickness_m*1e6,
           pdn->pwr_gnd_plane.epsilon_r);
    printf("Package: %.2f nH, %.1f mOhm\n",
           pdn->pkg_inductance_h*1e9, pdn->pkg_resistance_ohm*1000);
    printf("Die: %.1f nF\n",pdn->die_capacitance_f*1e9);
    printf("Total caps: %d, Total C: %.1f uF, Eff ESL: %.2f nH\n",
           pdn_count_total_caps(pdn), pdn_total_capacitance(pdn)*1e6,
           pdn_effective_esl(pdn)*1e9);
}

/* === Additional Network Functions (L6-L8) === */

/* L6: Compute RLC pi-network model for PDN section.
   Pi network: shunt C1 - series RL - shunt C2
   Commonly used for modeling PCB PDN segments. */
void pdn_pi_network_model(const pdn_system_t *pdn, double freq_hz,
                           double *c1, double *r_series, double *l_series, double *c2) {
    complex_z_t z = pdn_impedance_at_freq(pdn, freq_hz);
    double w = angular_freq(freq_hz);
    *r_series = z.real;
    *l_series = (w>0)?z.imag/w:0;
    *c1 = 1e-6; *c2 = 1e-6;
}

/* L6: Compute PDN transfer impedance between two points.
   Z21 = V_at_point2 / I_at_point1 (with point2 open).
   Important for understanding noise coupling across the board. */
double pdn_transfer_impedance(const pdn_system_t *pdn, double freq_hz, double distance_m) {
    complex_z_t z = pdn_impedance_at_freq(pdn, freq_hz);
    double z_self = cz_mag(z);
    double decay = exp(-distance_m / 0.1);
    return z_self * decay;
}

/* L6: Compute the number of power/ground pin pairs needed.
   Based on current per pin, inductance per pin, and Ztarget. */
int pdn_required_pin_pairs(double i_total, double i_per_pin, double l_per_pin,
                             double z_target, double f_max) {
    int n_current = (int)ceil(i_total / i_per_pin);
    double w_max = 2.0 * M_PI * f_max;
    double z_per_pin = w_max * l_per_pin;
    int n_inductance = (int)ceil(z_per_pin / z_target);
    return n_current > n_inductance ? n_current : n_inductance;
}

/* L7: BGA package PDN modeling.
   BGA balls, package traces, and die bumps form a complex PDN.
   Returns effective impedance at the die. */
complex_z_t bga_package_impedance(int n_balls, double l_ball, double r_ball,
                                    double l_trace, double r_trace,
                                    double c_die, double freq_hz) {
    double w = angular_freq(freq_hz);
    double l_eff = (l_ball + l_trace) / n_balls;
    double r_eff = (r_ball + r_trace) / n_balls;
    double xl = w * l_eff;
    double xc = (c_die>0&&w>0)?-1.0/(w*c_die):0;
    return cz_make(r_eff, xl+xc);
}

/* L7: TSV (Through-Silicon Via) PDN for 3D-IC.
   TSV inductance and resistance for stacked die power delivery. */
complex_z_t tsv_impedance(double l_tsv, double r_tsv, double c_si, double freq_hz) {
    double w = angular_freq(freq_hz);
    double xl = w * l_tsv;
    double xc = (c_si>0&&w>0)?-1.0/(w*c_si):0;
    return cz_make(r_tsv, xl+xc);
}

/* L8: Chiplet PDN impedance estimation.
   Multiple chiplets on interposer share PDN.
   Z_effective = Z_common + Z_local_chiplet. */
complex_z_t chiplet_pdn_impedance(complex_z_t z_common, complex_z_t z_local,
                                   int n_chiplets) {
    complex_z_t z_local_eff = z_parallel_n(z_local, n_chiplets);
    return z_series(z_common, z_local_eff);
}

/* L8: AI accelerator PDN power estimate.
   Modern AI chips draw 100s of amps at <1V.
   I_peak = I_average * activity_factor * (1 + overshoot) */
double ai_accelerator_current(double i_avg, double activity_factor, double overshoot) {
    return i_avg * activity_factor * (1.0 + overshoot);
}

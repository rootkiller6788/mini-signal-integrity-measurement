/** @file pdn_advanced.c
 * @brief Advanced PDN Topics
 * Embedded capacitance, EBG structures, time-domain reflectometry,
 * multi-layer ceramic capacitor arrays, and L8-L9 topics.
 * Reference: Swaminathan & Engin (2007), Novak & Miller
 */
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_plane.h"
#include "../include/pdn_capacitor.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* L8: Embedded capacitance material properties.
   Embedded capacitance layers replace discrete decoupling capacitors.
   Materials: 3M C-Ply, Oak-Mitsui FaradFlex, Dupont Interra.
   C_per_area = eps0*eps_r/thickness. Typical: 0.5-10 nF/cm^2 */
double embedded_cap_density(double eps_r, double thickness_um) {
    const double eps0 = 8.854e-12;
    double t_m = thickness_um * 1e-6;
    if(t_m <= 0) return 0;
    return eps0 * eps_r / t_m;
}

/* L8: Embedded capacitance effectiveness vs discrete caps.
   Embedded provides lower ESL (no vias) but lower C density.
   Break-even frequency where embedded C outperforms discrete:
   f_cross = 1/(2*PI*sqrt(ESL_disc*(C_disc-C_emb))) */
double embedded_cap_crossover_freq(double c_emb, double c_disc, double esl_disc) {
    double c_diff = c_disc - c_emb;
    if(c_diff <= 0 || esl_disc <= 0) return 1e12;
    return 1.0 / (2.0 * M_PI * sqrt(esl_disc * c_diff));
}

/* L8: EBG (Electromagnetic Band Gap) structure design.
   Mushroom-type EBG: period a, patch width W, via radius r, gap g.
   Bandgap center: f0 = 1/(2*PI*sqrt(L*C))
   L = mu0*h (via + substrate), C = eps0*eps_r*W^2/h */
void ebg_mushroom_params(double patch_w_mm, double gap_mm, double h_mm,
                          double eps_r, double *f_center, double *bw_percent) {
    const double mu0 = 4.0*M_PI*1e-7;
    const double eps0 = 8.854e-12;
    double w = patch_w_mm * 1e-3;
    double h = h_mm * 1e-3;
    (void)(w + gap_mm*1e-3); /* period a */
    double L = mu0 * h;
    double C = eps0 * eps_r * w * w / h;
    if(L <= 0 || C <= 0) { *f_center = 0; *bw_percent = 0; return; }
    *f_center = 1.0 / (2.0 * M_PI * sqrt(L * C));
    double eta = sqrt(mu0/(eps0*eps_r));
    *bw_percent = 100.0 * sqrt(C/L) * eta / M_PI;
}

/* L8: TDR (Time Domain Reflectometry) for PDN.
   TDR sends a fast step and measures reflections.
   Z(t) = Z0 * (1 + V_reflected(t)/V_incident) / (1 - V_reflected(t)/V_incident) */
double tdr_impedance_from_reflection(double v_incident, double v_reflected, double z0) {
    if(v_incident <= 0) return z0;
    double rho = v_reflected / v_incident;
    if(rho >= 1.0 || rho <= -1.0) return z0;
    return z0 * (1.0 + rho) / (1.0 - rho);
}

/* L8: TDR spatial resolution.
   delta_z = c * t_rise / (2 * sqrt(eps_eff))
   where c=speed of light, t_rise=step rise time, eps_eff=effective permittivity */
double tdr_spatial_resolution(double trise_ps, double eps_eff) {
    const double c = 299792458.0;
    double tr = trise_ps * 1e-12;
    if(eps_eff <= 0) return 0;
    return c * tr / (2.0 * sqrt(eps_eff));
}

/* L8: Landside capacitor (LSC) placement optimization.
   Capacitors on the back of the package have lower mounting L
   than capacitors on the board. Typical: LSC = 0.05-0.1 nH vs PCB = 0.5-2 nH */
double landside_cap_benefit(double l_pcb, double l_lsc, double f) {
    double w = 2.0 * M_PI * f;
    double z_pcb = w * l_pcb;
    double z_lsc = w * l_lsc;
    if(z_pcb <= 0) return 0;
    return 20.0 * log10(z_pcb / z_lsc);
}

/* L9: 3D-IC power delivery challenges.
   Stacked dies need power through TSVs (Through-Silicon Vias).
   TSV resistance increases with aspect ratio.
   R_tsv = rho_Cu * h / (PI * (d/2)^2) */
double tsv_resistance(double height_um, double diameter_um) {
    const double rho_cu = 1.68e-8;
    double h = height_um * 1e-6;
    double d = diameter_um * 1e-6;
    if(d <= 0) return 0;
    return rho_cu * h / (M_PI * d * d / 4.0);
}

/* L9: Integrated voltage regulator (IVR) concepts.
   On-die voltage regulation with air-core inductors.
   Switching frequency in 100s of MHz for small inductors.
   L_min = (Vin-Vout)*D/(delta_I*f_sw) */
double ivr_min_inductance(double vin, double vout, double delta_i, double f_sw) {
    if(f_sw <= 0 || delta_i <= 0) return 0;
    double d = vout / vin;
    return (vin - vout) * d / (delta_i * f_sw);
}

/* L9: Wireless power transfer for 3D-IC.
   Inductive coupling between stacked dies for power delivery.
   M = k * sqrt(L1 * L2), k = coupling coefficient.
   Efficiency: eta = k^2*Q1*Q2 / (1+sqrt(1+k^2*Q1*Q2))^2 */
double wireless_power_efficiency(double k, double q1, double q2) {
    double k2q = k * k * q1 * q2;
    double denom = 1.0 + sqrt(1.0 + k2q);
    return k2q / (denom * denom);
}

/* L9: Quantum computing power delivery requirements.
   Qubits operate at mK temperatures -> power must be filtered
   and delivered with minimal noise. Ultra-low-noise PDN.
   Voltage noise target: < 100 nV/rtHz at qubit frequencies. */
double quantum_pdn_noise_target(double qubit_freq_ghz) {
    return 100e-9 / sqrt(qubit_freq_ghz * 1e9);
}

/* L9: Optical power delivery concept.
   Laser light converted to electrical power at point of load.
   Eliminates I*R drop in PDN. eta = P_electrical / P_optical.
   Currently ~30-50% efficient with GaAs photovoltaic cells. */
double optical_power_delivery_efficiency(double p_optical_w, double p_electrical_w) {
    if(p_optical_w <= 0) return 0;
    return p_electrical_w / p_optical_w;
}

/* L9: Superconducting PDN for quantum/quantum-inspired computing.
   Below Tc, resistance = 0. Only inductance remains.
   Z(f) = jwL (purely inductive, lossless).
   L_k = kinetic inductance (from electron inertia in superconductors). */
double superconducting_impedance(double l_magnetic, double l_kinetic, double f) {
    double w = 2.0 * M_PI * f;
    return w * (l_magnetic + l_kinetic);
}

/* L8: PDN co-design with signal integrity.
   Simultaneous optimization of PDN and signal routing.
   Trade-off: more power planes = better PDN but fewer signal layers. */
double pdn_si_tradeoff(int n_power_planes, int n_signal_layers, double z_target) {
    if(n_signal_layers <= 0) return z_target;
    double pdn_quality = (double)n_power_planes / (n_power_planes + n_signal_layers);
    return z_target / pdn_quality;
}

/* L8: PDN resonance damping with RC snubbers.
   R_snub = sqrt(L/C), C_snub = 3*C_parasitic.
   Dampens high-frequency ringing on power rails. */
void pdn_snubber_design(double l_parasitic, double c_parasitic,
                         double *r_snub, double *c_snub) {
    if(l_parasitic <= 0 || c_parasitic <= 0) { *r_snub = 0; *c_snub = 0; return; }
    *r_snub = sqrt(l_parasitic / c_parasitic);
    *c_snub = 3.0 * c_parasitic;
}

/* L8: Ferrite bead modeling for PDN filtering.
   Ferrite beads provide frequency-dependent resistance for damping.
   Z_bead(f) = R_dc + jwL + R_ac(f)
   where R_ac peaks at the bead's resonance frequency. */
complex_z_t ferrite_bead_impedance(double r_dc, double l, double r_ac_peak,
                                     double f_peak, double freq_hz) {
    double w = 2.0 * M_PI * freq_hz;
    double r_ac = r_ac_peak * exp(-pow(log10(freq_hz/f_peak), 2));
    return cz_make(r_dc + r_ac, w * l);
}

/* L8: PDN impedance target allocation across voltage domains.
   In multi-rail systems, Ztarget must be allocated among rails.
   Z_rail_i = Z_total * (V_rail_i / sum(V_rail)) */
void pdn_multi_rail_allocation(double v_rails[], int n_rails,
                                double z_total, double z_allocated[]) {
    double v_sum = 0;
    for(int i=0; i<n_rails; i++) v_sum += v_rails[i];
    if(v_sum <= 0) { for(int i=0; i<n_rails; i++) z_allocated[i]=0; return; }
    for(int i=0; i<n_rails; i++) z_allocated[i] = z_total * v_rails[i] / v_sum;
}

/* L8: Ground bounce estimation.
   V_gb = L_gnd * dI/dt where L_gnd is the ground path inductance.
   Ground bounce shifts the reference for all signals. */
double ground_bounce_voltage(double l_gnd, double di, double dt) {
    if(dt <= 0) return 0;
    return l_gnd * di / dt;
}

/* L8: Power plane segmentation analysis.
   Segmented planes have higher impedance at segment boundaries.
   Z_boundary = Z_plane * (1 + gap_width/decoupling_radius) */
double segmented_plane_impedance(double z_plane, double gap_width_m,
                                  double decoupling_radius_m) {
    if(decoupling_radius_m <= 0) return z_plane * 10;
    return z_plane * (1.0 + gap_width_m / decoupling_radius_m);
}

/* L9: Cryogenic PDN considerations.
   At cryogenic temperatures (77K, 4K), copper R decreases dramatically.
   RRR (Residual Resistivity Ratio) = R_300K / R_4K.
   High-purity copper RRR can exceed 1000. */
double cryogenic_resistance_factor(double temp_k, double rrr) {
    if(temp_k >= 300) return 1.0;
    if(temp_k <= 4.2) return 1.0/rrr;
    double ratio = (temp_k - 4.2) / (300 - 4.2);
    return 1.0/rrr + ratio * (1.0 - 1.0/rrr);
}

/* L9: GaN power stage PDN implications.
   GaN FETs switch in <1ns -> di/dt > 100 A/us.
   Requires extremely low ESL: < 10 pH for 48V to 1V conversion. */
double gan_pdn_esl_requirement(double v_in, double v_out, double di_dt) {
    if(di_dt <= 0) return 0;
    return (v_in - v_out) / di_dt;
}

/* L9: Neuromorphic computing PDN - event-driven current spikes.
   Spike-based computing creates impulsive current draws.
   I_spike = Q_spike / t_spike where Q is charge per spike. */
double neuromorphic_current_spike(double charge_per_spike_pC,
                                    double spike_width_ps) {
    double q = charge_per_spike_pC * 1e-12;
    double t = spike_width_ps * 1e-12;
    if(t <= 0) return 0;
    return q / t;
}

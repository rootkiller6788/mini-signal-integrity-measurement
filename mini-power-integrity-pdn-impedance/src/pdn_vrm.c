/** @file pdn_vrm.c
 * @brief Voltage Regulator Module (VRM) Modeling
 * VRM output impedance, load transient response, stability analysis.
 * Covers L2-L5 of VRM knowledge for PDN design.
 * Reference: Erickson & Maksimovic, "Fundamentals of Power Electronics" (2001)
 */
#include "../include/pdn_vrm.h"
#include <math.h>

/* L1: VRM Creation */
vrm_model_t vrm_create(double vn, double imax, double ro, double lo,
                        double bw, double pm) {
    vrm_model_t vrm;
    vrm.v_nominal = vn; vrm.i_max = imax;
    vrm.r_out = ro; vrm.l_out = lo;
    vrm.bandwidth_hz = bw; vrm.phase_margin_deg = pm;
    return vrm;
}

/* L1: DC output resistance from voltage droop specification.
   R_out = V_nominal * (droop_percent/100) / I_max */
double vrm_dc_output_resistance(double vn, double imax, double droop_pct) {
    if(imax <= 0.0) return 0.0;
    return vn * (droop_pct / 100.0) / imax;
}

/* L2: Maximum output inductance for given current slew rate.
   L_max = (Vin - Vout) * dt / dI */
double vrm_max_output_inductance(double vin, double vout, double di, double dt) {
    if(di <= 0.0 || dt <= 0.0) return 1.0;
    return (vin - vout) * dt / di;
}

/* L2: VRM output impedance vs frequency.
   Below bandwidth: Z ~ R_out * 0.01 (regulated, very low)
   Above bandwidth: Z ~ R_out + jwL_out (open loop) */
complex_z_t vrm_output_impedance(const vrm_model_t *vrm, double cout, double f) {
    double w = angular_freq(f);
    double zr = vrm->r_out;
    double zi = w * vrm->l_out;
    /* Output capacitor in parallel with VRM output */
    complex_z_t z_vrm_raw = cz_make(zr, zi);
    if(cout > 0.0 && w > 0.0) {
        complex_z_t z_cout = cz_make(0.0, -1.0/(w*cout));
        /* Parallel combination: Z_vrm || Z_cout */
        double dr = zr, di = zi - 1.0/(w*cout);
        double dm2 = dr*dr + di*di;
        if(dm2 < 1e-30) return cz_make(0,0);
        /* Z_vrm * Z_cout / (Z_vrm + Z_cout) */
        double nr = -zr/(w*cout);
        double ni = zi/(w*cout);
        double ndr = dr, ndi = di;
        double ndm2 = ndr*ndr + ndi*ndi;
        if(ndm2 < 1e-30) return z_vrm_raw;
        return cz_make((nr*ndr+ni*ndi)/ndm2, (ni*ndr-nr*ndi)/ndm2);
    }
    return z_vrm_raw;
}

/* L3: Open-loop gain model. A_ol(f) = A_dc / (1 + jf/f_pole) */
double vrm_open_loop_gain(double f, double a_dc, double f_pole) {
    if(f_pole <= 0.0) return a_dc;
    return a_dc / sqrt(1.0 + (f/f_pole)*(f/f_pole));
}

/* L3: Closed-loop output impedance. Z_cl = Z_ol / (1 + T(f)) */
complex_z_t vrm_closed_loop_z(const vrm_model_t *vrm, double cout, double f) {
    complex_z_t z_ol = vrm_output_impedance(vrm, cout, f);
    /* Loop gain T(f) = A_ol(f) * beta, simplified */
    double t = vrm_open_loop_gain(f, 10000.0, 10.0) * 0.1;
    double denom = 1.0 + t;
    return cz_make(z_ol.real/denom, z_ol.imag/denom);
}

/* L3: Load transient analysis. Computes voltage droop and overshoot.
   dV = I_step*R_out + L_out*dI/dt + I_step*ESR_cout */
void vrm_load_transient(const vrm_model_t *vrm, double cout, double esr_c,
                         double istep, double dt, double *vd, double *vo) {
    double ir_drop = istep * vrm->r_out;
    double l_drop = 0.0;
    if(dt > 0.0) l_drop = vrm->l_out * istep / dt;
    double esr_drop = istep * esr_c;
    double total_droop = ir_drop + l_drop + esr_drop;
    if(vd) *vd = total_droop;
    /* Overshoot during load release is similar */
    if(vo) *vo = total_droop;
}

/* L4: Minimum output capacitance for transient tolerance.
   C_min = I_step * dt / dV_max */
double vrm_min_output_capacitance(double istep, double dt, double dv_max) {
    if(dv_max <= 0.0) return 0.0;
    return istep * dt / dv_max;
}

/* L4: Stability check. Phase margin > 45 degrees is stable. */
int vrm_is_stable(double pm_deg) {
    return (pm_deg >= 45.0) ? 1 : 0;
}

/* L4: Minimum ESR for stability compensation.
   ESR_min = 1 / (2*PI * fc * Cout) */
double vrm_min_esr_for_stability(double fc, double cout) {
    if(fc <= 0.0 || cout <= 0.0) return 0.0;
    return 1.0 / (2.0 * M_PI * fc * cout);
}

/* L5: Crossover frequency. fc = GBW / A_dc */
double vrm_crossover_freq(double gbw, double a_dc) {
    if(a_dc <= 0.0) return gbw;
    return gbw / a_dc;
}

/* === Additional VRM Functions (L3-L6) === */

/* L3: Compute VRM efficiency from input/output power.
   eta = P_out / P_in = (V_out * I_out) / (V_in * I_in) */
double vrm_efficiency(double vin, double iin, double vout, double iout) {
    double pin = vin * iin;
    if(pin <= 0) return 0.0;
    return (vout * iout) / pin;
}

/* L3: Compute VRM power loss.
   P_loss = P_in - P_out = V_in*I_in - V_out*I_out */
double vrm_power_loss(double vin, double iin, double vout, double iout) {
    return vin*iin - vout*iout;
}

/* L4: Output voltage ripple estimation for buck converter.
   dV = (I_out * D * (1-D)) / (f_sw * C_out) + I_out * ESR
   D = V_out / V_in (duty cycle for buck) */
double vrm_output_ripple(double vin, double vout, double iout,
                          double fsw, double cout, double esr) {
    if(vin <= 0 || fsw <= 0) return 0;
    double d = vout / vin;
    if(d > 1.0) d = 1.0;
    double dv_cap = iout * d * (1.0 - d) / (fsw * cout);
    double dv_esr = iout * esr;
    return dv_cap + dv_esr;
}

/* L4: Input voltage ripple for buck converter.
   dVin = I_out * D * (1-D) / (f_sw * C_in) */
double vrm_input_ripple(double iout, double d, double fsw, double cin) {
    if(fsw <= 0 || cin <= 0) return 0;
    return iout * d * (1.0 - d) / (fsw * cin);
}

/* L5: Compensator design: Type II compensator component values.
   For voltage-mode buck converter with output LC filter.
   f_cross = crossover frequency, f_esr = ESR zero frequency. */
void vrm_type2_compensator(double f_cross, double f_lc, double f_esr,
                            double vin, double vramp, double cout, double l,
                            double *r1, double *r2, double *c1, double *c2, double *c3) {
    double fp0 = f_lc;
    double fz1 = fp0 * 0.75;
    double fp2 = f_esr;
    double gain = vin / vramp;
    *r1 = 10000.0;
    *r2 = *r1 / (gain * f_cross / fp0 - 1.0);
    *c1 = 1.0 / (2.0 * M_PI * *r1 * fz1);
    *c2 = 1.0 / (2.0 * M_PI * *r1 * fp2);
    *c3 = 1.0 / (2.0 * M_PI * *r2 * f_cross);
}

/* L5: Peak current mode control stability criterion.
   Requires slope compensation when D > 0.5.
   m_c = slope compensation ramp, m_1 = inductor current up-slope. */
double vrm_slope_compensation(double vin, double vout, double l, double fsw) {
    double d = vout / vin;
    if(d < 0.5) return 0; /* No compensation needed */
    double m1 = (vin - vout) / l;
    double m2 = vout / l;
    double mc = m2 * (d - 0.5) / (1.0 - d);
    return mc;
}

/* L6: Soft-start inrush current estimation.
   I_inrush = C_load * dV/dt = C_load * V_out / t_softstart */
double vrm_inrush_current(double cload, double vout, double tss) {
    if(tss <= 0) return 1e12;
    return cload * vout / tss;
}

/* L6: Power good threshold check.
   PWR_OK asserts when V_out is within +/- threshold of nominal. */
int vrm_power_good(double vout, double vnom, double threshold_pct) {
    double tol = vnom * threshold_pct / 100.0;
    return (vout >= vnom - tol && vout <= vnom + tol) ? 1 : 0;
}

/* L6: Remote sense compensation.
   Remote sensing eliminates IR drop in power cables.
   V_sensed = V_load + I_load * R_cable
   The VRM adjusts output to maintain V_load at target. */
double vrm_remote_sense_target(double vtarget, double iload, double rcable) {
    return vtarget + iload * rcable;
}

/* L6: Output voltage margining adjustment.
   For testing: adjust V_out up/down by margin_pct.
   Returns the adjusted target voltage. */
double vrm_margin_voltage(double vnom, double margin_pct) {
    return vnom * (1.0 + margin_pct / 100.0);
}

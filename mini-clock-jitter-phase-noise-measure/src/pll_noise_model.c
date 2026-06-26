/* pll_noise_model.c ¡ª PLL Phase Noise Modeling & Transfer Analysis (L6) */
/* References: Hajimiri (2001), Gardner (2005), Banerjee (2017) */
#include "clock_jitter_types.h"
#include "phase_noise_core.h"
#include "pll_noise_model.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

void pll_noise_params_init(pll_noise_params_t *p) {
    if (!p) return;
    memset(p, 0, sizeof(*p));
    p->ref_freq_hz = 100e6;
    p->vco_freq_hz = 5e9;
    p->loop_bw_hz = 1e6;
    p->phase_margin_deg = 60.0;
    p->charge_pump_current_a = 1e-3;
    p->kvco_hz_per_v = 100e6;
    p->n_divider = 50.0;
    p->r_divider = 1.0;
    p->loop_filter_order = 2;
    p->loop_filter_zeros_hz[0] = 500e3;
    p->loop_filter_poles_hz[0] = 100e3;
    p->loop_filter_poles_hz[1] = 5e6;
    p->ref_noise_floor_dbchz = -160.0;
    p->vco_floor_dbchz = -155.0;
    p->pfd_noise_floor_dbchz = -210.0;
    p->div_noise_floor_dbchz = -165.0;
    p->filt_noise_floor_dbchz = -180.0;
}

double pll_closed_loop_gain(const pll_noise_params_t *p, double f) {
    if (!p || f <= 0.0) return 0.0;
    double s = 2.0 * JITTER_PI * f;
    double K = p->charge_pump_current_a * p->kvco_hz_per_v * 2.0 * JITTER_PI / p->n_divider;
    double tf_mag = K / fabs(s);
    return tf_mag / (1.0 + tf_mag);
}

double pll_vco_transfer(const pll_noise_params_t *p, double f) {
    if (!p || f <= 0.0) return 1.0;
    double s = 2.0 * JITTER_PI * f;
    double K = p->charge_pump_current_a * p->kvco_hz_per_v * 2.0 * JITTER_PI / p->n_divider;
    double open_loop = K / fabs(s);
    return 1.0 / (1.0 + open_loop);
}

void pll_loop_filter_tf(const pll_noise_params_t *p, double f, double *mag, double *phase) {
    if (!p || !mag || !phase) return;
    double w = 2.0 * JITTER_PI * f;
    double num = 1.0, den = 1.0;
    for (int i = 0; i < p->loop_filter_order && i < 3; i++) {
        if (p->loop_filter_zeros_hz[i] > 0.0) num *= sqrt(1.0 + (w/(2.0*JITTER_PI*p->loop_filter_zeros_hz[i]))*(w/(2.0*JITTER_PI*p->loop_filter_zeros_hz[i])));
        if (p->loop_filter_poles_hz[i] > 0.0) den *= sqrt(1.0 + (w/(2.0*JITTER_PI*p->loop_filter_poles_hz[i]))*(w/(2.0*JITTER_PI*p->loop_filter_poles_hz[i])));
    }
    for (int i = 3; i < p->loop_filter_order && i < 4; i++) {
        if (p->loop_filter_poles_hz[i] > 0.0) den *= sqrt(1.0 + (w/(2.0*JITTER_PI*p->loop_filter_poles_hz[i]))*(w/(2.0*JITTER_PI*p->loop_filter_poles_hz[i])));
    }
    *mag = (den > 0.0) ? num / (w * den) : 0.0;
    *phase = -90.0;
    for (int i = 0; i < p->loop_filter_order && i < 3; i++) {
        if (p->loop_filter_zeros_hz[i] > 0.0) *phase += atan(w/(2.0*JITTER_PI*p->loop_filter_zeros_hz[i])) * 180.0/JITTER_PI;
        if (p->loop_filter_poles_hz[i] > 0.0) *phase -= atan(w/(2.0*JITTER_PI*p->loop_filter_poles_hz[i])) * 180.0/JITTER_PI;
    }
}

void pll_noise_predict(const pll_noise_params_t *p, double f, pll_noise_result_t *r) {
    if (!p || !r || f <= 0.0) return;
    memset(r, 0, sizeof(*r));
    r->params = *p;
    double H_ref = pll_closed_loop_gain(p, f);
    double H_vco = pll_vco_transfer(p, f);
    double N_sq = p->n_divider * p->n_divider;
    r->ref_contrib_dbchz = p->ref_noise_floor_dbchz + 20.0*log10(H_ref) + 10.0*log10(N_sq);
    r->vco_contrib_dbchz = p->vco_floor_dbchz + 20.0*log10(H_vco);
    r->pfd_contrib_dbchz = p->pfd_noise_floor_dbchz + 20.0*log10(H_ref/N_sq>1e-30?H_ref/N_sq:1e-30);
    r->div_contrib_dbchz = p->div_noise_floor_dbchz + 20.0*log10(H_ref);
    r->filt_contrib_dbchz = p->filt_noise_floor_dbchz + 20.0*log10(H_ref);
    /* Total: power sum of contributions */
    double total_lin = pow(10.0, r->ref_contrib_dbchz/10.0) + pow(10.0, r->vco_contrib_dbchz/10.0)
                     + pow(10.0, r->pfd_contrib_dbchz/10.0) + pow(10.0, r->div_contrib_dbchz/10.0)
                     + pow(10.0, r->filt_contrib_dbchz/10.0);
    r->total_l_dbchz = 10.0 * log10(total_lin);
}

void pll_noise_sweep(const pll_noise_params_t *p, double fs, double fe, int np,
                     pn_measurement_result_t *r) {
    if (!p || !r || np < 2) return;
    memset(r, 0, sizeof(*r));
    r->num_points = (np < PHASE_NOISE_MAX_POINTS) ? np : PHASE_NOISE_MAX_POINTS;
    r->carrier_freq_hz = p->vco_freq_hz;
    for (int i = 0; i < r->num_points; i++) {
        double f_off = fs * pow(fe/fs, (double)i/(r->num_points-1));
        r->points[i].offset_hz = f_off;
        pll_noise_result_t nr;
        pll_noise_predict(p, f_off, &nr);
        r->points[i].l_dbchz = nr.total_l_dbchz;
        r->points[i].s_rad2_per_hz = pn_ssb_to_dsb(nr.total_l_dbchz);
    }
}
void pll_noise_integrate(const pll_noise_params_t *p, double fl, double fh,
                         double *rms_rad, double *rms_s) {
    if (!p || !rms_rad || !rms_s) return;
    /* Simple integration over range using 100 points */
    int n = 100; double integral = 0.0;
    for (int i = 0; i < n; i++) {
        double f = fl * pow(fh/fl, (double)i/(n-1));
        pll_noise_result_t nr; pll_noise_predict(p, f, &nr);
        double S_phi = pn_ssb_to_dsb(nr.total_l_dbchz);
        integral += S_phi;
    }
    integral /= n;
    double bandwidth = fh - fl;
    *rms_rad = sqrt(2.0 * integral * bandwidth);
    *rms_s = *rms_rad / (2.0 * JITTER_PI * p->vco_freq_hz);
}

double pll_reference_spur_level(const pll_noise_params_t *p) {
    if (!p) return -200.0;
    /* Simplified spur model based on charge pump leakage */
    double leakage_current = 1e-9;
    double spur_rad = (leakage_current / p->charge_pump_current_a) * 2.0 * JITTER_PI;
    return 20.0 * log10(spur_rad / sqrt(2.0));
}

void pll_optimize_loop_bw(const pll_noise_params_t *p, double *opt_bw, double *min_rms) {
    if (!p || !opt_bw || !min_rms) return;
    *opt_bw = p->loop_bw_hz;
    *min_rms = 1e-12;
    /* Simple search: sweep loop BW from 10kHz to 10MHz */
    double best_rms = 1e99, best_bw = 1e6;
    for (int i = 0; i < 50; i++) {
        double bw = 10e3 * pow(10.0, 3.0 * i / 49.0);
        pll_noise_params_t trial = *p; trial.loop_bw_hz = bw;
        double rad, sec;
        pll_noise_integrate(&trial, 100.0, 100e6, &rad, &sec);
        if (rad < best_rms) { best_rms = rad; best_bw = bw; }
    }
    *opt_bw = best_bw; *min_rms = best_rms;
}

void pll_noise_budget(const pll_noise_params_t *p, double f, double contrib[5]) {
    if (!p || !contrib) return;
    pll_noise_result_t nr; pll_noise_predict(p, f, &nr);
    contrib[0] = nr.ref_contrib_dbchz;
    contrib[1] = nr.vco_contrib_dbchz;
    contrib[2] = nr.pfd_contrib_dbchz;
    contrib[3] = nr.div_contrib_dbchz;
    contrib[4] = nr.filt_contrib_dbchz;
}

void pll_noise_scaling(double N, double *deg_db) {
    if (!deg_db) return;
    *deg_db = (N > 0.0) ? 20.0 * log10(N) : 0.0;
}

double pll_phase_margin_from_bandwidth(const pll_noise_params_t *p, double bw) {
    if (!p) return 0.0;
    double mag, phase;
    pll_loop_filter_tf(p, bw, &mag, &phase);
    return 180.0 + phase;
}

void pll_noise_compare_configs(const pll_noise_params_t *a,
                                const pll_noise_params_t *b,
                                double f, double *diff_db) {
    if (!a || !b || !diff_db) return;
    pll_noise_result_t ra, rb;
    pll_noise_predict(a, f, &ra); pll_noise_predict(b, f, &rb);
    *diff_db = ra.total_l_dbchz - rb.total_l_dbchz;
}/* Additional PLL and clocking functions */

/* Knowledge point: Loop filter component values for type-2 2nd-order PLL.
 * Given Icp, Kvco, N, BW, PM: compute R1, C1, C2.
 * R1 = (2*pi*BW*N)/(Icp*Kvco) * (1/cos(PM_rad)-tan(PM_rad)) */
void pll_loop_filter_components(const pll_noise_params_t *p,
                                 double *r1_ohm, double *c1_f, double *c2_f) {
    if (!p || !r1_ohm || !c1_f || !c2_f) return;
    double pm_rad = p->phase_margin_deg * JITTER_PI / 180.0;
    double w_bw = 2.0 * JITTER_PI * p->loop_bw_hz;
    double K = p->charge_pump_current_a * p->kvco_hz_per_v * 2.0 * JITTER_PI;
    double cos_pm = cos(pm_rad), sin_pm = sin(pm_rad);
    *r1_ohm = (w_bw * p->n_divider / K) * (1.0/cos_pm - sin_pm/cos_pm);
    double w_z = w_bw / tan(pm_rad);
    *c1_f = 1.0 / (*r1_ohm * w_z);
    double w_p2 = w_bw * tan(pm_rad);
    *c2_f = 1.0 / (*r1_ohm * w_p2);
}

/* Knowledge point: PLL lock time estimation.
 * T_lock ¡Ö -ln(eps) / (zeta * omega_n) for type-2 2nd-order PLL. */
double pll_lock_time_estimate(const pll_noise_params_t *p,
                               double freq_error_hz, double tolerance_hz) {
    if (!p || tolerance_hz <= 0.0 || freq_error_hz <= 0.0) return 0.0;
    double pm_rad = p->phase_margin_deg * JITTER_PI / 180.0;
    double zeta = tan(pm_rad) / 2.0;
    double wn = 2.0 * JITTER_PI * p->loop_bw_hz /
               sqrt(2.0*zeta*zeta + sqrt(4.0*zeta*zeta*zeta*zeta + 1.0));
    return -log(tolerance_hz / freq_error_hz) / (zeta * wn);
}

/* Knowledge point: Reference frequency feedthrough to VCO.
 * Spur level at offset = f_ref:
 * L_spur = L_ref(f_ref) + 20*log10(Kpd*Kvco*Z_filt(f_ref)/(N*f_ref)) */
double pll_ref_feedthrough_spur(const pll_noise_params_t *p) {
    if (!p || p->ref_freq_hz <= 0.0) return -200.0;
    double Kpd = p->charge_pump_current_a / (2.0 * JITTER_PI);
    double mag, phase;
    pll_loop_filter_tf(p, p->ref_freq_hz, &mag, &phase);
    double spur_mag = Kpd * p->kvco_hz_per_v * mag /
                     (p->n_divider * p->ref_freq_hz);
    return 20.0 * log10(spur_mag);
}

/* Knowledge point: PLL noise bandwidth (equivalent rectangular BW).
 * B_n = (omega_n/2) * (zeta + 1/(4*zeta)) for type-2 2nd-order. */
double pll_noise_bandwidth(const pll_noise_params_t *p) {
    if (!p) return 0.0;
    double pm_rad = p->phase_margin_deg * JITTER_PI / 180.0;
    double zeta = tan(pm_rad) / 2.0;
    double wn = 2.0 * JITTER_PI * p->loop_bw_hz /
               sqrt(2.0*zeta*zeta + sqrt(4.0*zeta*zeta*zeta*zeta + 1.0));
    return 0.5 * wn * (zeta + 1.0/(4.0*zeta)) / (2.0 * JITTER_PI);
}

/* Knowledge point: Allan variance from PLL phase noise.
 * For white FM: sigma_y^2(tau) = h_0 / (2*tau)
 * where h_0 = 2 * f_0^2 / f_carrier^2 * 10^(L(1Hz)/10) */
double pll_allan_from_phase_noise(double L_1Hz_dbchz,
                                   double carrier_hz, double tau_s) {
    if (carrier_hz <= 0.0 || tau_s <= 0.0) return 0.0;
    double L_lin = pow(10.0, L_1Hz_dbchz / 10.0);
    double h0 = 2.0 * L_lin;
    return sqrt(h0 / (2.0 * tau_s));
}

/* Knowledge point: Jitter peaking in cascaded clock buffers. */
double clock_buffer_jitter_peaking(double stage_gain_db, int n_stages) {
    if (n_stages <= 0) return 0.0;
    return stage_gain_db * (double)n_stages;
}

/* Knowledge point: Power supply noise induced jitter (PSIJ).
 * delta_t = K_push * V_noise_rms / f_carrier */
double power_supply_induced_jitter(double K_push_hz_per_v,
                                    double V_noise_rms, double f_carrier) {
    if (f_carrier <= 0.0) return 0.0;
    return K_push_hz_per_v * V_noise_rms / (f_carrier * f_carrier);
}
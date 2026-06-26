#ifndef PDN_VRM_H
#define PDN_VRM_H
#include "pdn_types.h"

vrm_model_t vrm_create(double v_nominal, double i_max, double r_out, double l_out, double bandwidth_hz, double phase_margin_deg);
double vrm_dc_output_resistance(double v_nominal, double i_max, double droop_percent);
double vrm_max_output_inductance(double v_in, double v_out, double di, double dt);
complex_z_t vrm_output_impedance(const vrm_model_t *vrm, double c_out, double freq_hz);
double vrm_open_loop_gain(double freq_hz, double a_dc, double f_pole);
complex_z_t vrm_closed_loop_z(const vrm_model_t *vrm, double c_out, double freq_hz);
void vrm_load_transient(const vrm_model_t *vrm, double c_out, double esr_cout, double i_step, double dt, double *v_droop, double *v_overshoot);
double vrm_min_output_capacitance(double i_step, double dt, double dv_max);
int vrm_is_stable(double phase_margin_deg);
double vrm_min_esr_for_stability(double fc_hz, double c_out);
double vrm_crossover_freq(double gbw_hz, double a_dc);

#endif

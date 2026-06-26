#ifndef PDN_TARGET_H
#define PDN_TARGET_H
#include "pdn_types.h"

double ztarget_constant(double v_supply, double ripple_percent, double i_transient);
double ztarget_frequency_dependent(double f_hz, double v_supply, double ripple_percent, double i_transient, double tr_rise);
int pdn_verify_against_target(const freq_point_t *profile, int n_points, double z_target);
double pdn_margin_db(const freq_point_t *profile, int n_points, double z_target);
double current_spectrum_trapezoidal(double i_max, double tr_rise, double freq_hz);
double voltage_ripple_budget(double v_nominal, double tolerance_percent, double *v_dc_drop, double *v_ac_ripple);
void print_ztarget_table(double v_supply, double ripple_percent, double i_transient, double f_min, double f_max, int n_points);
#endif

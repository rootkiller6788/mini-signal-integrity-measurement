#ifndef PDN_PLANE_H
#define PDN_PLANE_H
#include "pdn_types.h"

double plane_capacitance(const plane_pair_t *plane);
double plane_spreading_inductance(const plane_pair_t *plane, double x1, double y1, double x2, double y2);
complex_z_t plane_impedance(const plane_pair_t *plane, double freq_hz);
double plane_cavity_resonance_freq(const plane_pair_t *plane, int mode_m, int mode_n);
double plane_effective_radius(double area_m2);
double via_inductance_cylinder(const via_params_t *via);
double via_inductance_pair(const via_params_t *via, double separation_m);
double via_resistance_dc(const via_params_t *via, double conduc_s_per_m);
double via_resistance_ac(const via_params_t *via, double conduc_s_per_m, double freq_hz);
complex_z_t via_impedance(const via_params_t *via, double conduc_s_per_m, double freq_hz);
void pcb_stackup_print(const pcb_stackup_t *stackup);
#endif

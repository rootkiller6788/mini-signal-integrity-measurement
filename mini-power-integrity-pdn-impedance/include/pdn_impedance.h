/**
 * @file pdn_impedance.h
 * @brief PDN Impedance Calculation API
 */

#ifndef PDN_IMPEDANCE_H
#define PDN_IMPEDANCE_H

#include "pdn_types.h"

complex_z_t z_resistor(double resistance);
complex_z_t z_inductor(double inductance, double freq_hz);
complex_z_t z_capacitor(double capacitance, double freq_hz);
complex_z_t z_real_capacitor(const real_cap_t *cap, double freq_hz);
complex_z_t z_real_inductor(const real_ind_t *ind, double freq_hz);
complex_z_t z_parallel(complex_z_t z1, complex_z_t z2);
complex_z_t z_series(complex_z_t z1, complex_z_t z2);
complex_z_t z_parallel_n(complex_z_t z_single, int n);
complex_z_t z_multiple_parallel(const complex_z_t *branch_z, int n_branches);
complex_z_t pdn_impedance_at_freq(const pdn_system_t *pdn, double freq_hz);
void pdn_impedance_sweep(const pdn_system_t *pdn, const freq_sweep_t *sweep, freq_point_t *results);
double pdn_find_max_impedance(const freq_point_t *results, int n_points);
double pdn_find_peak(const freq_point_t *results, int n_points, double *peak_freq);
complex_z_t z_vrm(const vrm_model_t *vrm, double freq_hz);
complex_z_t z_decap_bank(const decap_bank_t *bank, double freq_hz);

#endif

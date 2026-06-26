#ifndef PDN_RESONANCE_H
#define PDN_RESONANCE_H
#include "pdn_types.h"

double series_resonance_freq(double l, double c);
double parallel_resonance_freq(double l, double c);
double parallel_resonance_freq_mismatch(double l1, double c1, double l2, double c2);
double resonance_q_factor(double l, double c, double r, int is_parallel);
double resonance_peak_impedance(double l, double c, double r);
double resonance_bandwidth_hz(double f_res, double q);
int find_resonances(const freq_point_t *profile, int n_points, double *res_freqs, int max_resonances);
int find_antiresonances(const freq_point_t *profile, int n_points, double *anti_freqs, int max_anti);
int check_antiresonance_safety(const freq_point_t *profile, int n_points, double z_target);
complex_z_t rlc_series_impedance(double r, double l, double c, double freq_hz);
complex_z_t rlc_parallel_impedance(double r, double l, double c, double freq_hz);
#endif

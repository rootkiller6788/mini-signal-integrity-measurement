/** @file pdn_analysis.h
 * @brief Advanced PDN Analysis API
 * Sensitivity, SSN, time-domain, flatness, decoupling area.
 */
#ifndef PDN_ANALYSIS_H
#define PDN_ANALYSIS_H
#include "pdn_types.h"

double *pdn_sensitivity_capacitance(const pdn_system_t *pdn, double freq_hz);
void pdn_current_profile(double i_dc, double i_ac, double f_clock, double tau, double tr, int n_h, double *freqs, double *currents);
double pdn_ssn_voltage(int n_sw, double l_eff, double di, double tr);
double pdn_step_response(double t, double istep, double r_eff, double l_eff);
double pdn_effective_rdc(const pdn_system_t *pdn);
double pdn_inductive_transition(const pdn_system_t *pdn, const freq_sweep_t *sw);
double pdn_srf_from_profile(const freq_point_t *p, int n);
double pdn_impedance_flatness(const freq_point_t *p, int n);
double pdn_decoupling_area(const decap_bank_t *banks, int n_banks);
double pdn_frequency_weight(double f, double f_clock);
double pdn_weighted_impedance(const freq_point_t *p, int n, double f_clock);
double pdn_resonance_penalty(const freq_point_t *p, int n, double f_clock);
double pdn_temperature_factor(double temp_c);
double pdn_aging_capacitance(double c0, double rate, double hours);
void pdn_ml_features(const freq_point_t *p, int n, double features[8]);
void pdn_confidence_interval(double m, double s, int ns, double *lo, double *hi);
#endif

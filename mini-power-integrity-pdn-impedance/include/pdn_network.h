/** @file pdn_network.h
 * @brief PDN Network Topology API
 */
#ifndef PDN_NETWORK_H
#define PDN_NETWORK_H
#include "pdn_types.h"

double pdn_busbar_inductance(double l, double w, double t);
double pdn_trace_inductance(double h, double w, double l);
complex_z_t plane_impedance(const plane_pair_t *p, double f);
int pdn_count_total_caps(const pdn_system_t *pdn);
double pdn_total_capacitance(const pdn_system_t *pdn);
double pdn_effective_esl(const pdn_system_t *pdn);
double pdn_package_inductance(double lb, double lu, double lt, double lb2, int np);
void pdn_system_init_default(pdn_system_t *pdn, double vt, double is);
void pdn_system_print(const pdn_system_t *pdn);
void pdn_pi_network_model(const pdn_system_t *pdn, double f, double *c1, double *r, double *l, double *c2);
double pdn_transfer_impedance(const pdn_system_t *pdn, double f, double d);
int pdn_required_pin_pairs(double it, double ip, double lp, double zt, double fm);
#endif

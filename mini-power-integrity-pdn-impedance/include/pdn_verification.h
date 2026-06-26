/** @file pdn_verification.h
 * @brief PDN Verification API
 */
#ifndef PDN_VERIFICATION_H
#define PDN_VERIFICATION_H
#include "pdn_types.h"

double pdn_verify_score(const pdn_system_t *pdn, const freq_sweep_t *sw, double zt);
void pdn_verify_report(const pdn_system_t *pdn, const freq_sweep_t *sw, double zt);
double pdn_transient_droop(const pdn_system_t *pdn, double istep, double tr);
int pdn_check_stability(const freq_point_t *p, int n);
double pdn_z_percentile(const pdn_system_t *pdn, const freq_sweep_t *sw, double pct);
double pdn_jitter_estimate(double vn, double sr);
double pdn_ber_estimate(double vs, double vn);
double pdn_sso_noise(int nd, double le, double di, double tr);
double pdn_psrr_at_freq(const pdn_system_t *pdn, double f, double id);
double pdn_cdf(const freq_point_t *p, int n, double zv);
double pdn_si_correlation(const freq_point_t *pp, int np, const double *jv, int nj);
double pll_supply_jitter(double kv, double vn, double fr);
double pdn_phase_noise(double kv, double vn, double fm);
#endif

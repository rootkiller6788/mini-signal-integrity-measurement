/** @file pdn_optimization.h
 * @brief PDN Optimization API
 */
#ifndef PDN_OPTIMIZATION_H
#define PDN_OPTIMIZATION_H
#include "pdn_types.h"

typedef struct { double z_target; double f_min,f_max; int max_cap_types; int max_caps_per_type; double cost_per_cap[24]; } pdn_opt_problem_t;
int pdn_optimize_greedy(const pdn_opt_problem_t *p, int *sel, int *qty);
int pdn_optimize_cost(const pdn_opt_problem_t *p, int *sel, int *qty);
int pdn_partition_bands(double fmin, double fmax, double *edges, int maxb);
double pdn_monte_carlo_zmax(const pdn_system_t *pdn, const freq_sweep_t *sw, int nt);
double pdn_compute_cost(int *sel, int *qty, int n, const double *costs);
#endif

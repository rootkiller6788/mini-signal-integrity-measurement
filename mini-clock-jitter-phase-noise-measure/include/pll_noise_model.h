/**
 * pll_noise_model.h — PLL Phase Noise Modeling & Transfer Analysis (L6)
 *
 * Models PLL output phase noise from: reference, VCO, PFD/charge pump,
 * feedback divider, and loop filter contributions.
 *
 * Reference noise -> Low-pass transfer: |H_ref(f)|^2 = |G(f)/(1+G(f))|^2 * N^2
 * VCO noise      -> High-pass transfer: |H_vco(f)|^2 = |1/(1+G(f))|^2
 *
 * References: Hajimiri, "Noise in Phase-Locked Loops," SSMSD 2001
 *             Gardner, "Phaselock Techniques," 3rd Ed., Wiley 2005
 *             Banerjee, "PLL Performance, Simulation, and Design," 5th Ed. 2017
 */
#ifndef PLL_NOISE_MODEL_H
#define PLL_NOISE_MODEL_H
#include "clock_jitter_types.h"

/* Initialize PLL parameters with reasonable defaults */
void pll_noise_params_init(pll_noise_params_t *params);

/* Predict PLL output phase noise at a single offset frequency */
void pll_noise_predict(const pll_noise_params_t *params, double offset_hz,
                        pll_noise_result_t *result);

/* Sweep PLL phase noise over a frequency range */
void pll_noise_sweep(const pll_noise_params_t *params, double f_start,
                      double f_stop, int n_points, pn_measurement_result_t *result);

/* PLL closed-loop gain magnitude at frequency f */
double pll_closed_loop_gain(const pll_noise_params_t *params, double freq_hz);

/* VCO noise transfer function (high-pass) */
double pll_vco_transfer(const pll_noise_params_t *params, double freq_hz);

/* Loop filter transfer function: magnitude and phase */
void pll_loop_filter_tf(const pll_noise_params_t *params, double freq_hz,
                         double *mag, double *phase);

/* Integrate PLL phase noise to get RMS jitter over [f_low, f_high] */
void pll_noise_integrate(const pll_noise_params_t *params, double f_low,
                          double f_high, double *rms_rad, double *rms_s);

/* Estimate reference spur level at offset = reference frequency */
double pll_reference_spur_level(const pll_noise_params_t *params);

/* Find optimal loop bandwidth that minimizes integrated RMS phase error */
void pll_optimize_loop_bw(const pll_noise_params_t *params,
                           double *optimal_bw_hz, double *min_rms_rad);

/* Compute individual noise contributions at a given offset */
void pll_noise_budget(const pll_noise_params_t *params, double offset_hz,
                       double contributions[5]);

/* Reference noise degrades by 20*log10(N/R) in PLL */
void pll_noise_scaling(double n_divider_ratio, double *ref_noise_degradation_db);

/* Compute phase margin from loop bandwidth for type-2 PLL */
double pll_phase_margin_from_bandwidth(const pll_noise_params_t *params, double bw_hz);

/* Compare two PLL configurations: returns difference in dB at offset_hz */
void pll_noise_compare_configs(const pll_noise_params_t *a,
                                const pll_noise_params_t *b, double offset_hz,
                                double *diff_db);

#endif

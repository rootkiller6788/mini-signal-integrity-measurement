/**
 * phase_noise_core.h ¡ª Phase Noise Fundamentals (L2-L3-L4)
 *
 * Implements Leeson equation (1966), Hajimiri-Lee extension (1998),
 * phase noise-to-jitter conversion, power-law noise modeling,
 * oscillator figure-of-merit, spur identification, and noise floor estimation.
 *
 * Key formulas:
 *   SSB L(f) to DSB S_phi:  S_phi(f) = 2 * 10^(L(f)/10) [rad^2/Hz]
 *   Leeson: L(f) = 10*log10[F*k*T/(2*Ps)*(1+fc/f)*(1+(f0/(2*Q*f))^2)]
 *   PN to jitter: sigma_t = (1/(2*pi*f0))*sqrt(2*integral(L(f),f1,f2))
 *   Thermal floor: L_floor = F*k*T/(2*Ps) [dBc/Hz]
 *   FOM: L(f) - 20*log10(f0/fo) + 10*log10(Pdc/1mW) [dBc/Hz]
 *
 * References:
 *   Leeson, Proc. IEEE 54(2):329-330, 1966
 *   Hajimiri & Lee, JSSC 33(2):179-194, 1998
 *   IEEE Std 1139-2022
 *
 * Curriculum: MIT 6.450, Stanford EE359, Berkeley EE123, Illinois ECE 459,
 *             Michigan EECS 411, Georgia Tech ECE 6601, TU Munich,
 *             ETH 227-0436, Tsinghua
 */
#ifndef PHASE_NOISE_CORE_H
#define PHASE_NOISE_CORE_H
#include "clock_jitter_types.h"

/* Phase noise to RMS jitter: sigma_t = (1/(2*pi*f0))*sqrt(2*integral(L(f)df))
 * Sets both radians and seconds outputs. Returns RMS seconds. */
double phase_noise_to_rms_jitter(const pn_measurement_result_t *pn,
                                  double *rms_rad, double *rms_s);

/* Leeson equation at single offset. Populates *l_dbchz with L(f) in dBc/Hz. */
void leeson_model_compute(leeson_model_t *model, double offset_hz, double *l_dbchz);

/* Extended Leeson with full 5-slope power-law model (Hajimiri-Lee). */
double leeson_extended(const oscillator_params_t *osc, double offset_hz);

/* Initialize oscillator parameters with realistic defaults per type.
 * Q-factors: XO~100k, TCXO~80k, OCXO~2M, SAW~3k, LC~50, Ring~5 */
void oscillator_params_init(oscillator_params_t *params, oscillator_type_t type,
                            double freq_hz);

/* Return loaded Q factor of the oscillator */
double oscillator_loaded_q(const oscillator_params_t *params);

/* Identify phase noise slope (f^-4 to f^0) at given measurement index.
 * Slope = delta_L / delta_log10(f). */
phase_noise_slope_t pn_identify_slope(const phase_noise_point_t *points,
                                       int n, int idx);

/* Trapezoidal integration of S_phi(f) over [f_low, f_high], returns rad^2. */
double pn_integrate_range(const phase_noise_point_t *points, int n,
                          double f_low, double f_high);

/* SSB L(f) [dBc/Hz] to DSB S_phi(f) [rad^2/Hz] */
double pn_ssb_to_dsb(double l_dbchz);

/* DSB S_phi(f) [rad^2/Hz] to SSB L(f) [dBc/Hz] */
double pn_dsb_to_ssb(double s_rad2_per_hz);

/* RMS phase jitter in radians from integrated phase noise over full range */
double pn_rms_phase_rad(const phase_noise_point_t *points, int n);

/* Find spurious tones exceeding threshold_db above adjacent points.
 * Returns number of spurs found. */
int pn_find_spurs(const phase_noise_point_t *points, int n,
                  double threshold_db, double *spur_freqs,
                  double *spur_levels, int max_spurs);

/* Estimate instrument noise floor from upper half of measurement data */
double pn_estimate_noise_floor(const phase_noise_point_t *points, int n);

/* Power-law fit to L(f) = h2 + h1/f + h0/f^2 + h_{-1}/f^3 + h_{-2}/f^4
 * coeffs[0..4] correspond to h_{-2}, h_{-1}, h_0, h_1, h_2 */
void pn_power_law_fit(const phase_noise_point_t *points, int n, double *coeffs);

/* Thermal noise floor: L_floor = 10*log10(F*k*T/(2*P_s)) */
double pn_thermal_floor(double noise_figure_db, double ps_dbm);

/* Oscillator figure of merit */
double pn_figure_of_merit(double l_dbchz, double f0_hz,
                          double offset_hz, double pdc_w);

/* Estimate flicker corner frequency where phase noise exceeds floor by 3 dB */
double pn_flicker_corner(const phase_noise_point_t *points, int n);

#endif
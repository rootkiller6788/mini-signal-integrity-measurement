/**
 * allan_variance.h — Allan Variance & Long-Term Stability (L8)
 *
 * Implements Allan variance (standard, overlapping, modified),
 * Hadamard variance, time deviation, noise type identification,
 * and power-law coefficient fitting for oscillator characterization.
 *
 * Reference: D.W. Allan, Proc. IEEE 54(2), 1966
 *            NIST SP 1065: Handbook of Frequency Stability Analysis
 *            IEEE Std 1139-2022
 */
#ifndef ALLAN_VARIANCE_H
#define ALLAN_VARIANCE_H
#include "clock_jitter_types.h"

typedef enum {
    ALLAN_STANDARD = 0,
    ALLAN_OVERLAPPING = 1,
    ALLAN_MODIFIED = 2,
    ALLAN_HADAMARD = 3,
    ALLAN_TIME = 4
} allan_type_t;

/* Compute standard Allan variance from phase data.
 * Input: phase_data_s (phase in seconds), n samples, sample_interval_s (tau0). */
void allan_variance_compute(const double *phase_data_s, int n,
                            double sample_interval_s, allan_variance_result_t *result);

/* Overlapping Allan variance (better confidence for large tau) */
void allan_overlapping_compute(const double *phase_data_s, int n,
                                double tau0, allan_variance_result_t *result);

/* Modified Allan variance (distinguishes white PM from flicker PM) */
void allan_modified_compute(const double *phase_data_s, int n,
                             double tau0, allan_variance_result_t *result);

/* Hadamard variance (removes linear frequency drift) */
void allan_hadamard_compute(const double *freq_data, int n,
                             double tau0, allan_variance_result_t *result);

/* Time deviation: sigma_x(tau) = (tau / sqrt(3)) * sigma_y(tau) */
void allan_time_deviation(const allan_variance_result_t *avar,
                           allan_variance_result_t *result);

/* Identify dominant noise type from Allan deviation slope */
void allan_noise_identification(const allan_variance_result_t *result);

/* Find minimum Allan deviation and corresponding tau */
double allan_min_adev(const allan_variance_result_t *result, double *tau_at_min);

/* Fit power-law noise model to Allan variance */
void allan_fit_power_law(const allan_variance_result_t *result, double *h_coeffs);

/* Determine tau where flicker floor is reached */
double allan_tau_for_flicker_floor(const allan_variance_result_t *result);

/* Compute Allan variance from frequency data (Hz) instead of phase */
void allan_from_frequency_data(const double *freq_data_hz, int n,
                                double tau0, double nominal_freq,
                                allan_variance_result_t *result);

/* Compute Allan variance from TIE data */
void allan_from_tie_data(const double *tie_s, int n, double tau0,
                          allan_variance_result_t *result);

/* Confidence interval for Allan deviation at given tau index */
double allan_confidence_interval(const allan_variance_result_t *result,
                                  int tau_idx, double confidence);

/* Export Allan variance results to CSV */
void allan_export_csv(const allan_variance_result_t *result, const char *filename);

#endif

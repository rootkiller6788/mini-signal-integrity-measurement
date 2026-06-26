/**
 * jitter_measurement.h — Time-Domain Jitter Measurement Methods (L5)
 *
 * Implements jitter measurement algorithms: TIE extraction, jitter spectrum
 * (via FFT of TIE), jitter histogram analysis, tail-fit method,
 * bathtub curve construction, and random walk analysis.
 *
 * References: Agilent App Note 1435, MJSQ Spec, IEEE 2414-2020.
 */
#ifndef JITTER_MEASUREMENT_H
#define JITTER_MEASUREMENT_H
#include "clock_jitter_types.h"

/* Jitter spectrum from TIE data */
typedef struct {
    double *jitter_s; int n;
    double *spectrum; int n_fft;
    double df; double *freqs;
} jitter_spectrum_t;

/* Gaussian tail-fit parameters */
typedef struct {
    double *left_tail; int n_left;
    double *right_tail; int n_right;
    double sigma_left; double sigma_right;
    double r_squared;
} jitter_tail_fit_t;

/* Bathtub curve data */
typedef struct {
    double *ber_levels; double *tj_values;
    int n_points; double extrapolated_tj_1e12;
} bathtub_curve_t;

/* Initialize a jitter measurement result structure */
void jitter_meas_init(jitter_result_t *result, const jitter_meas_config_t *config);

/* Measure period jitter from edge timestamps. Returns number of valid samples. */
int jitter_measure_period(const double *timestamps_s, int n_edges,
                          double nominal_period_s, jitter_result_t *result);

/* Measure TIE from edge timestamps. Returns number of valid samples. */
int jitter_measure_tie(const double *timestamps_s, int n_edges,
                        double nominal_period_s, jitter_result_t *result);

/* Measure cycle-to-cycle jitter from period jitter. */
int jitter_measure_c2c(const double *period_jitter_s, int n, jitter_result_t *result);

/* Compute jitter spectrum via FFT of TIE data. Caller must call jitter_spectrum_free. */
void jitter_spectrum_compute(const double *tie_s, int n, double fs,
                              jitter_spectrum_t *spec);
void jitter_spectrum_free(jitter_spectrum_t *spec);

/* Tail-fit: fit Gaussian to left and right tails of jitter histogram */
void jitter_tail_fit(const jitter_histogram_t *hist, double tail_fraction,
                     jitter_tail_fit_t *fit);
void jitter_tail_fit_free(jitter_tail_fit_t *fit);

/* Decompose jitter histogram into RJ (sigma) and DJ (peak-peak) via tail-fit */
int jitter_tail_decompose(const jitter_histogram_t *hist, ber_level_t ber,
                           jitter_decomposition_t *decomp);

/* Build bathtub curve from histogram (BER vs TJ) */
void bathtub_curve_build(const jitter_histogram_t *hist, ber_level_t max_ber,
                          bathtub_curve_t *curve);
void bathtub_curve_free(bathtub_curve_t *curve);

/* Extrapolate TJ at given Q_ber from tail fits */
double jitter_extrapolate_q(const jitter_tail_fit_t *left,
                            const jitter_tail_fit_t *right, double q_ber);

/* Remove outliers beyond sigma_threshold * sigma. Returns count of kept samples. */
int jitter_outlier_removal(double *samples, int n, double sigma_threshold,
                           double **cleaned);

/* RMS jitter from spectrum integration over [f_low, f_high] */
double jitter_rms_from_spectrum(const jitter_spectrum_t *spec,
                                double f_low, double f_high);

/* Extract dominant periodic jitter from spectrum */
void jitter_pj_from_spectrum(const jitter_spectrum_t *spec, double threshold,
                              double *pj_freq, double *pj_rms);

/* Fit single Gaussian to histogram. Returns R-squared goodness of fit. */
int jitter_histogram_fit_gaussian(const jitter_histogram_t *hist,
                                  double *mu, double *sigma);

/* Analyze random walk behavior of TIE: sigma_TIE^2(N*tau0) = D * N * tau0 */
void jitter_random_walk_analysis(const double *tie_s, int n,
                                  double *diffusion_coeff);

#endif

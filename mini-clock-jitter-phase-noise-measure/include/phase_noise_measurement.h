/**
 * phase_noise_measurement.h — Frequency-Domain Phase Noise Measurement (L5)
 *
 * Methods: direct spectrum, cross-correlation, FM discriminator,
 * digital phase demodulation, swept measurement, AM noise removal.
 *
 * References: Keysight App Note 5990-5720, Rohde & Schwarz 1EF100,
 *             IEEE Std 1139-2022.
 */
#ifndef PHASE_NOISE_MEASUREMENT_H
#define PHASE_NOISE_MEASUREMENT_H
#include "clock_jitter_types.h"

/* Initialize measurement result structure */
void pn_meas_init(pn_measurement_result_t *result, const pn_meas_config_t *config);

/* Direct spectrum measurement from IQ time-domain samples */
int pn_measure_direct(const double *iq_samples, int n, double fs,
                      const pn_meas_config_t *config, pn_measurement_result_t *result);

/* Cross-correlation method for ultra-low noise floor measurement */
int pn_measure_xcorr(const double *ch1_iq, const double *ch2_iq, int n, double fs,
                     const pn_meas_config_t *config, pn_measurement_result_t *result);

/* Spectrum analyzer method: FFT-based with RBW correction */
int pn_spectrum_analyzer_method(const double *time_samples, int n, double fs,
                                 double carrier_hz, const pn_meas_config_t *config,
                                 pn_measurement_result_t *result);

/* FM discriminator method for free-running oscillators */
int pn_fm_discriminator(const double *if_samples, int n, double fs, double if_hz,
                        const pn_meas_config_t *config, pn_measurement_result_t *result);

/* Digital phase demodulation from I/Q samples */
int pn_digital_demod(const double *i_samples, const double *q_samples, int n,
                     double fs, const pn_meas_config_t *config,
                     pn_measurement_result_t *result);

/* Cross-correlation noise floor improvement: gain = 5*log10(N_corr) dB */
void pn_cross_correlation_gain(int xcorr_count, double *noise_floor_improvement_db);

/* Identify spurious tones above threshold from measurement result */
int pn_spur_identification(pn_measurement_result_t *result, double threshold_db);

/* Single spot-frequency phase noise measurement */
int pn_spot_measurement(const double *iq_samples, int n, double fs,
                        double offset_hz, double *l_dbchz, double *noise_floor);

/* Swept phase noise measurement over frequency range */
int pn_swept_measurement(const double *time_samples, int n, double fs,
                         double carrier_hz, double start_hz, double stop_hz,
                         pn_measurement_result_t *result);

/* Apply resolution bandwidth correction to measurement */
void pn_apply_rbw_correction(pn_measurement_result_t *result);

/* Remove AM noise contribution (for additive/residual measurements) */
void pn_remove_am_noise(pn_measurement_result_t *result);

/* Smooth phase noise data with moving average */
void pn_smooth_data(pn_measurement_result_t *result, int window_size);

/* Compare two measurements, returns RMS difference in dB */
int pn_compare_measurements(const pn_measurement_result_t *a,
                            const pn_measurement_result_t *b, double *rms_diff_db);

/* Export/import phase noise data to/from CSV */
void pn_export_csv(const pn_measurement_result_t *result, const char *filename);
int pn_import_csv(pn_measurement_result_t *result, const char *filename);

#endif

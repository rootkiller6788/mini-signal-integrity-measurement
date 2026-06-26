/**
 * @file    si_measurement.h
 * @brief   Signal Integrity Measurement Framework
 *
 * Integrates eye diagram, jitter, and BER measurements into a complete
 * signal integrity measurement workflow. Models the measurement chain
 * of a sampling oscilloscope or real-time scope.
 *
 * Covers:
 *   - Equivalent-time sampling model
 *   - Real-time sampling model
 *   - Trigger jitter correction
 *   - Complete measurement flow (eye → jitter → BER)
 *   - Vertical and horizontal measurement methodologies
 *
 * Reference:
 *   - Tektronix "XYZs of Oscilloscopes" (2020)
 *   - Keysight "Oscilloscope Fundamentals" Application Note (2019)
 *   - Derickson & Muller "Digital Communications Test and Measurement" (2008)
 *   - Agilent AN 1435: "Signal Integrity Measurement Techniques"
 *
 * @course  Stanford EE359, Michigan EECS 455, ETH 227-0436
 * @level   L2 Core Concepts, L5 Algorithms, L6 Canonical Problems
 */

#ifndef SI_MEASUREMENT_H
#define SI_MEASUREMENT_H

#include <stddef.h>
#include <stdint.h>
#include "eye_diagram.h"
#include "jitter_analysis.h"
#include "ber_test.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── L1: Measurement Configuration Structures ──────────────────────────── */

/**
 * @brief Sampling mode enumeration.
 *
 * Reference: Tektronix "XYZs of Oscilloscopes", Section 3
 */
typedef enum {
    SI_SAMPLING_REAL_TIME,       /**< Real-time: one acquisition → full waveform */
    SI_SAMPLING_EQUIVALENT,      /**< Equivalent-time: multiple acquisitions → composite */
    SI_SAMPLING_RANDOM_EQUIV,    /**< Random equivalent-time sampling */
    SI_SAMPLING_SEQUENTIAL_EQUIV,/**< Sequential equivalent-time sampling */
} si_sampling_mode_t;

/**
 * @brief Trigger configuration for SI measurements.
 *
 * Reference: Tektronix "XYZs of Oscilloscopes", Section 4 "Triggering"
 */
typedef struct {
    double   trigger_level_mv;   /**< Trigger threshold (mV) */
    double   trigger_holdoff_ps; /**< Trigger holdoff time (ps) */
    double   trigger_jitter_ps;  /**< Estimated trigger jitter RMS (ps) */
    int      trigger_slope;      /**< 1 = rising, -1 = falling */
    int      trigger_divide;     /**< Divide ratio (1 = every edge) */
} si_trigger_config_t;

/**
 * @brief Complete signal integrity measurement configuration.
 *
 * Bundles all configuration parameters for a full SI measurement campaign.
 */
typedef struct {
    si_sampling_mode_t           sampling_mode;
    si_trigger_config_t          trigger;
    eye_diagram_config_t         eye_config;
    ber_config_t                 ber_config;
    double                       data_rate_gbps;    /**< Data rate in Gbps */
    double                       sample_rate_gsps;  /**< Scope sample rate (GSa/s) */
    double                       bandwidth_ghz;     /**< Scope bandwidth (GHz) */
    double                       voltage_noise_floor_mv; /**< Scope noise floor RMS (mV) */
    int                          num_acquisitions;  /**< Number of acquisitions */
    int                          samples_per_acq;   /**< Samples per acquisition */
} si_meas_config_t;

/**
 * @brief Aggregated signal integrity measurement result.
 *
 * Contains all results from a complete SI measurement campaign.
 */
typedef struct {
    /* Eye diagram results */
    eye_diagram_result_t         eye;
    eye_diagram_histogram_t      eye_histogram;
    int                          eye_mask_pass;
    eye_mask_t                   eye_mask;

    /* Jitter results */
    jitter_decomposition_t       jitter;
    jitter_stats_t               jitter_stats;
    jitter_dual_dirac_t          dual_dirac;
    int                          jitter_valid;

    /* BER results */
    ber_result_t                 ber_result;
    bathtub_curve_t              bathtub;
    ber_contour_t                contour;
    int                          ber_valid;

    /* Integrated metrics */
    double                       timing_margin_ps;  /**< Timing margin at 1e-12 BER (ps) */
    double                       voltage_margin_mv; /**< Voltage margin at eye center (mV) */
    double                       si_score;           /**< Aggregate SI quality score (0-100) */
    double                       max_data_rate_gbps; /**< Estimated max sustainable data rate */
} si_meas_result_t;

/* ─── L2: Measurement Initialization ────────────────────────────────────── */

/**
 * @brief Initialize SI measurement configuration with defaults.
 *
 * Sets up standard parameters for a 10 Gbps NRZ measurement.
 * Complexity: O(1)
 */
void si_meas_config_init(si_meas_config_t *config);

/**
 * @brief Initialize SI measurement result structure.
 *
 * Allocates and zeros all sub-structures.
 * Complexity: O(1)
 */
void si_meas_result_init(si_meas_result_t *result);

/**
 * @brief Free any dynamically allocated memory in the result.
 *
 * Complexity: O(1)
 */
void si_meas_result_free(si_meas_result_t *result);

/* ─── L5: Sampling and Acquisition Models ───────────────────────────────── */

/**
 * @brief Model equivalent-time sampling acquisition.
 *
 * In equivalent-time sampling, the scope builds up a waveform by
 * sampling different points across multiple trigger cycles.
 * Each trigger event acquires one or a few samples at a slightly
 * different time offset.
 *
 * This function simulates the equivalent-time acquisition process:
 *   for each trigger event:
 *     delay = trigger_jitter + progressive_offset
 *     sample = waveform(delay)
 *
 * Complexity: O(num_samples)
 *
 * @param waveform_func  Pointer to waveform function: f(time_ps) → voltage_mv
 * @param ui_ps          Unit interval (ps)
 * @param num_samples    Number of points in output
 * @param config         Measurement configuration
 * @param samples_out    Output: (time_ps, voltage_mv) pairs
 * @return Number of samples acquired
 *
 * Reference: Tektronix "XYZs of Oscilloscopes", Section 3.3 "Equivalent-Time"
 */
int si_meas_equivalent_time_sample(double (*waveform_func)(double time_ps),
                                    double ui_ps, size_t num_samples,
                                    const si_meas_config_t *config,
                                    eye_sample_t *samples_out);

/**
 * @brief Simulate real-time sampling acquisition.
 *
 * In real-time sampling, the scope samples at uniform intervals
 * and captures the entire waveform in one shot.
 *
 * Complexity: O(num_samples)
 *
 * @param waveform_func  Pointer to waveform function
 * @param sample_period_ps Sample period (ps)
 * @param num_samples    Number of samples
 * @param samples_out    Output: voltage array
 * @return 0 on success
 */
int si_meas_real_time_sample(double (*waveform_func)(double time_ps),
                              double sample_period_ps,
                              size_t num_samples,
                              double *samples_out);

/* ─── L5: Trigger Processing ────────────────────────────────────────────── */

/**
 * @brief Correct TIE measurements for scope trigger jitter.
 *
 * Trigger jitter adds a correlated error to all TIE measurements.
 * This function subtracts the trigger jitter component from TIE array.
 *
 * Algorithm: subtract the mean TIE (trigger offset drift) from each TIE.
 * More sophisticated correction uses cross-correlation with a reference.
 *
 * Complexity: O(N)
 *
 * @param tie              TIE array (modified in place)
 * @param num_tie          Number of TIE samples
 * @param trigger_jitter_ps Estimated trigger jitter RMS (ps)
 * @return Corrected TIE RMS (ps)
 *
 * Reference: Agilent AN 1449-1, Section 7 "Trigger Jitter Effects"
 */
double si_meas_trigger_jitter_correct(jitter_tie_t *tie, size_t num_tie,
                                       double trigger_jitter_ps);

/**
 * @brief Estimate scope trigger jitter from repeated measurements.
 *
 * When measuring a clean reference signal, the measured TIE is
 * dominated by trigger jitter. This function estimates it.
 *
 * Complexity: O(N)
 *
 * @param tie     TIE array from reference measurement
 * @param num_tie Number of TIE samples
 * @return Estimated trigger jitter RMS (ps)
 */
double si_meas_trigger_jitter_estimate(const jitter_tie_t *tie,
                                        size_t num_tie);

/* ─── L5: Noise and Jitter Measurement ──────────────────────────────────── */

/**
 * @brief Measure vertical noise on each logic level.
 *
 * Separates samples into '1' and '0' populations (at eye center)
 * and computes noise statistics for each.
 *
 * Complexity: O(N)
 *
 * @param samples       Eye diagram samples
 * @param num_samples   Number of samples
 * @param ui_ps         Unit interval (ps)
 * @param level_one_mean_mv Output: mean of '1' level (mV)
 * @param level_one_sigma_mv Output: sigma of '1' level (mV)
 * @param level_zero_mean_mv Output: mean of '0' level (mV)
 * @param level_zero_sigma_mv Output: sigma of '0' level (mV)
 * @return Number of samples used in statistics
 *
 * Reference: Agilent AN 1550-15, Section 3.4 "Noise Measurements"
 */
int si_meas_vertical_noise(const eye_sample_t *samples, size_t num_samples,
                            double ui_ps,
                            double *level_one_mean_mv,
                            double *level_one_sigma_mv,
                            double *level_zero_mean_mv,
                            double *level_zero_sigma_mv);

/**
 * @brief Measure horizontal jitter at eye crossing.
 *
 * Analyzes the crossing point distribution to estimate jitter.
 *
 * Complexity: O(N)
 *
 * @param samples       Eye diagram samples
 * @param num_samples   Number of samples
 * @param ui_ps         Unit interval (ps)
 * @param crossing_voltage_mv Crossing voltage threshold (mV)
 * @param rms_jitter_ps Output: RMS jitter at crossing (ps)
 * @param pp_jitter_ps  Output: Peak-to-peak jitter at crossing (ps)
 * @return Number of crossing events detected
 *
 * Reference: Tektronix "Jitter Fundamentals" (2020)
 */
int si_meas_horizontal_jitter(const eye_sample_t *samples, size_t num_samples,
                               double ui_ps, double crossing_voltage_mv,
                               double *rms_jitter_ps, double *pp_jitter_ps);

/* ─── L6: Complete Measurement Flows ────────────────────────────────────── */

/**
 * @brief Perform complete eye diagram measurement.
 *
 * Acquires waveform → constructs eye histogram → computes all metrics → tests mask.
 * Complexity: O(num_samples + nx·ny)
 *
 * @param waveform_func Waveform function
 * @param config        Measurement configuration
 * @param result        Output: complete eye results
 * @param standard_name Mask standard name (e.g., "PCIe3") or NULL for no mask test
 * @return 0 on success, -1 on error
 */
int si_meas_complete_eye(double (*waveform_func)(double time_ps),
                          const si_meas_config_t *config,
                          si_meas_result_t *result,
                          const char *standard_name);

/**
 * @brief Perform complete jitter measurement.
 *
 * Detects edges → computes TIE → builds histogram → decomposes jitter.
 * Complexity: O(num_samples + num_edges)
 *
 * @param waveform_func Waveform function
 * @param config        Measurement configuration
 * @param result        Output: complete jitter results
 * @return 0 on success, -1 on error
 */
int si_meas_complete_jitter(double (*waveform_func)(double time_ps),
                             const si_meas_config_t *config,
                             si_meas_result_t *result);

/**
 * @brief Perform complete BER test.
 *
 * Compares transmitted and received bits → computes BER with confidence.
 * Complexity: O(num_bits)
 *
 * @param tx_bits     Transmitted bit sequence
 * @param rx_bits     Received bit sequence
 * @param num_bits    Number of bits
 * @param config      Measurement configuration
 * @param result      Output: complete BER results
 * @return 0 on success, -1 on error
 */
int si_meas_complete_ber(const uint8_t *tx_bits, const uint8_t *rx_bits,
                          size_t num_bits,
                          const si_meas_config_t *config,
                          si_meas_result_t *result);

/* ─── L6: Integrated Analysis ───────────────────────────────────────────── */

/**
 * @brief Compute timing margin from jitter decomposition.
 *
 * Timing Margin = UI - TJ(BER=1e-12)
 * Complexity: O(1)
 *
 * @param ui_ps     Unit interval (ps)
 * @param dual_dirac Dual-Dirac parameters
 * @return Timing margin in picoseconds
 */
double si_meas_timing_margin(double ui_ps, const jitter_dual_dirac_t *dual_dirac);

/**
 * @brief Compute voltage margin from eye results.
 *
 * Voltage Margin = eye_height - 6·(σ₁ + σ₀)/2 at center
 * Uses 6-sigma criterion for voltage.
 * Complexity: O(1)
 */
double si_meas_voltage_margin(const eye_diagram_result_t *eye);

/**
 * @brief Compute aggregate SI quality score.
 *
 * Combines eye opening, jitter, and BER into a single 0-100 score.
 * Higher = better signal integrity.
 *
 * Scoring:
 *   - Eye opening (40%): 40 * eye_width_ui * (eye_height_mv / eye_amplitude_mv)
 *   - Jitter margin (35%): 35 * max(0, 1 - TJ_at_12 / UI)
 *   - BER margin (25%): 25 * (1 - BER_measured / target_BER) if BER < target
 *
 * Complexity: O(1)
 */
double si_meas_compute_score(const si_meas_result_t *result,
                              double target_ber);

/**
 * @brief Estimate maximum sustainable data rate from SI measurements.
 *
 * Using the Dual-Dirac model, estimates the maximum data rate
 * at which the eye would still be open (timing margin > 0).
 *
 * Max Data Rate ≈ 1 / TJ(BER=1e-12)  [simple estimate]
 * More accurate: solve for UI where TJ(UI) = UI
 *
 * Complexity: O(1)
 *
 * @return Estimated max data rate in Gbps
 */
double si_meas_max_data_rate(const si_meas_result_t *result);

/**
 * @brief Generate a comprehensive SI measurement report.
 *
 * Complexity: O(1)
 *
 * @return Number of characters written
 */
int si_meas_report(const si_meas_result_t *result,
                    char *buffer, size_t buf_size);

#ifdef __cplusplus
}
#endif

#endif /* SI_MEASUREMENT_H */

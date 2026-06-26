/**
 * @file    si_measurement.c
 * @brief   Signal Integrity Measurement Framework — Implementation
 *
 * Integrates eye diagram, jitter, and BER measurements into a complete
 * signal integrity measurement pipeline. Models sampling oscilloscope
 * acquisition, trigger correction, and aggregate SI analysis.
 *
 * Reference:
 *   - Tektronix "XYZs of Oscilloscopes" (2020)
 *   - Keysight "Oscilloscope Fundamentals" Application Note (2019)
 *   - Derickson & Muller "Digital Communications Test and Measurement" (2008)
 *   - Agilent AN 1435: "Signal Integrity Measurement Techniques"
 */

#include "si_measurement.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

/* ─── Helper functions from other modules (externally linked) ────────────── */
extern void eye_diagram_config_init(eye_diagram_config_t *config);
extern void eye_diagram_histogram_init(eye_diagram_histogram_t *hist,
                                        const eye_diagram_config_t *config);
extern void eye_diagram_histogram_add_sample(eye_diagram_histogram_t *hist,
                                              double time_offset_ui,
                                              double voltage_mv);
extern void eye_diagram_compute_from_histogram(
    const eye_diagram_histogram_t *hist,
    const eye_diagram_config_t *config,
    eye_diagram_result_t *result);
extern int  eye_diagram_mask_create(const char *standard_name,
                                     double bit_rate_gbps,
                                     eye_mask_t *mask);
extern int  eye_diagram_mask_test(const eye_diagram_histogram_t *hist,
                                   const eye_mask_t *mask, double margin_mv);
extern int  jitter_tie_compute(const double *edge_times_ps, size_t num_edges,
                                double ui_ps, jitter_tie_t *tie_out);
extern void jitter_stats_compute(const jitter_tie_t *tie, size_t num_tie,
                                  jitter_stats_t *stats);
extern int  jitter_decompose(const jitter_tie_t *tie, size_t num_tie,
                              double ber, jitter_decomposition_t *result);
extern double jitter_tj_at_ber(double sigma_rj_ps, double dj_pp_ps, double ber);
extern int  jitter_rj_sigma_estimate(const jitter_histogram_t *hist,
                                      double *sigma_rj_ps);
extern int  jitter_dj_pp_estimate(const jitter_histogram_t *hist,
                                   double *dj_pp_ps);
extern void jitter_histogram_build(const jitter_tie_t *tie, size_t num_tie,
                                    jitter_histogram_t *hist);
extern int  ber_bathtub_curve_build(const jitter_tie_t *tie, size_t num_tie,
                                     double ui_ps, int num_points,
                                     bathtub_curve_t *curve);
extern void ber_bathtub_curve_free(bathtub_curve_t *curve);

/* ─── L2: Initialization ────────────────────────────────────────────────── */

void si_meas_config_init(si_meas_config_t *config) {
    if (!config) return;
    memset(config, 0, sizeof(*config));

    config->sampling_mode      = SI_SAMPLING_EQUIVALENT;
    config->data_rate_gbps     = 10.0;
    config->sample_rate_gsps   = 80.0;
    config->bandwidth_ghz      = 25.0;
    config->voltage_noise_floor_mv = 0.5;
    config->num_acquisitions   = 1024;
    config->samples_per_acq    = 4096;

    /* Default trigger settings */
    config->trigger.trigger_level_mv   = 0.0;
    config->trigger.trigger_holdoff_ps = 100.0;
    config->trigger.trigger_jitter_ps  = 0.2;
    config->trigger.trigger_slope      = 1;   /* Rising edge */
    config->trigger.trigger_divide     = 1;   /* Every edge */

    /* Default eye settings */
    eye_diagram_config_init(&config->eye_config);

    /* Default BER settings */
    memset(&config->ber_config, 0, sizeof(config->ber_config));
    config->ber_config.target_ber       = 1e-12;
    config->ber_config.confidence_level = 0.95;
    config->ber_config.data_rate_gbps   = 10.0;
    config->ber_config.pattern_length   = 31;
}

void si_meas_result_init(si_meas_result_t *result) {
    if (!result) return;
    memset(result, 0, sizeof(*result));
}

void si_meas_result_free(si_meas_result_t *result) {
    if (!result) return;
    ber_bathtub_curve_free(&result->bathtub);
    ber_contour_free(&result->contour);
    memset(result, 0, sizeof(*result));
}

/* ─── L5: Sampling Models ───────────────────────────────────────────────── */

int si_meas_equivalent_time_sample(double (*waveform_func)(double time_ps),
                                    double ui_ps, size_t num_samples,
                                    const si_meas_config_t *config,
                                    eye_sample_t *samples_out) {
    if (!waveform_func || !config || !samples_out || num_samples == 0) return -1;

    double trigger_jitter_rms = config->trigger.trigger_jitter_ps;
    double holdoff_ps = config->trigger.trigger_holdoff_ps;

    /* Use a deterministic pseudo-random offset for equivalent-time sampling.
     * In real ET sampling, the scope delays the sampling instant by a
     * progressively increasing offset after each trigger event. */
    size_t acquired = 0;

    for (size_t i = 0; i < num_samples; i++) {
        /* Progressive delay: wraps around after reaching UI */
        double delay_ps = fmod((double)i * holdoff_ps, ui_ps);

        /* Add trigger jitter (simulated as noise) */
        /* Simple pseudo-random: use linear congruential generator */
        static uint64_t lcg_state = 123456789;
        lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
        double jitter_noise = ((double)(lcg_state & 0xFFFF) / 65535.0 - 0.5)
                              * 6.0 * trigger_jitter_rms;

        double t_sample_ps = delay_ps + jitter_noise;

        /* Call waveform function at this time */
        double v_mv = waveform_func(t_sample_ps);

        samples_out[acquired].time_offset_ps = t_sample_ps;
        samples_out[acquired].voltage_mv     = v_mv;
        samples_out[acquired].bit_value      = (v_mv > 0.0) ? 1 : 0;
        acquired++;
    }

    return (int)acquired;
}

int si_meas_real_time_sample(double (*waveform_func)(double time_ps),
                              double sample_period_ps,
                              size_t num_samples,
                              double *samples_out) {
    if (!waveform_func || !samples_out || num_samples == 0) return -1;

    for (size_t i = 0; i < num_samples; i++) {
        double t = (double)i * sample_period_ps;
        samples_out[i] = waveform_func(t);
    }
    return 0;
}

/* ─── L5: Trigger Jitter Correction ─────────────────────────────────────── */

double si_meas_trigger_jitter_correct(jitter_tie_t *tie, size_t num_tie,
                                       double trigger_jitter_ps) {
    if (!tie || num_tie < 2) return 0.0;

    /* Simple correction: subtract the mean TIE (which includes trigger offset).
     * For a more advanced correction, model trigger jitter as a low-pass
     * filtered noise and subtract it from the TIE spectrum. */

    /* Compute mean TIE */
    double sum = 0.0;
    for (size_t i = 0; i < num_tie; i++) {
        sum += tie[i].tie_value_ps;
    }
    double mean = sum / (double)num_tie;

    /* Subtract mean from each TIE */
    double sum_sq = 0.0;
    for (size_t i = 0; i < num_tie; i++) {
        tie[i].tie_value_ps -= mean;
        sum_sq += tie[i].tie_value_ps * tie[i].tie_value_ps;
    }

    double rms_corrected = sqrt(sum_sq / (double)num_tie);

    /* Subtract trigger jitter contribution in quadrature:
     * If σ_measured² = σ_signal² + σ_trigger², then
     * σ_signal² = σ_measured² - σ_trigger² */
    double var_signal = rms_corrected * rms_corrected
                       - trigger_jitter_ps * trigger_jitter_ps;
    if (var_signal < 0.0) var_signal = 0.0;

    return sqrt(var_signal);
}

double si_meas_trigger_jitter_estimate(const jitter_tie_t *tie,
                                        size_t num_tie) {
    if (!tie || num_tie < 10) return 0.0;

    /* On a clean reference signal, TIE = trigger jitter.
     * Estimate as the RMS TIE value. */
    double sum_sq = 0.0, sum = 0.0;
    for (size_t i = 0; i < num_tie; i++) {
        sum += tie[i].tie_value_ps;
        sum_sq += tie[i].tie_value_ps * tie[i].tie_value_ps;
    }
    double var = (sum_sq - sum * sum / (double)num_tie)
                 / ((double)num_tie - 1.0);
    return (var > 0.0) ? sqrt(var) : 0.0;
}

/* ─── L5: Noise and Jitter Measurement ──────────────────────────────────── */

int si_meas_vertical_noise(const eye_sample_t *samples, size_t num_samples,
                            double ui_ps,
                            double *level_one_mean_mv,
                            double *level_one_sigma_mv,
                            double *level_zero_mean_mv,
                            double *level_zero_sigma_mv) {
    if (!samples || num_samples < 100 || ui_ps <= 0.0) return -1;

    double sum1 = 0.0, sum1_sq = 0.0, sum0 = 0.0, sum0_sq = 0.0;
    size_t n1 = 0, n0 = 0;

    for (size_t i = 0; i < num_samples; i++) {
        /* Only use samples at eye center (0.4 to 0.6 UI) */
        double t_ui = fmod(samples[i].time_offset_ps / ui_ps, 1.0);
        if (t_ui < 0.0) t_ui += 1.0;
        if (t_ui >= 0.4 && t_ui <= 0.6) {
            double v = samples[i].voltage_mv;
            if (v > 0.0) {
                sum1 += v;
                sum1_sq += v * v;
                n1++;
            } else {
                sum0 += v;
                sum0_sq += v * v;
                n0++;
            }
        }
    }

    if (n1 < 10 || n0 < 10) return -1;

    *level_one_mean_mv  = sum1 / (double)n1;
    *level_zero_mean_mv = sum0 / (double)n0;

    double var1 = (sum1_sq - sum1 * sum1 / (double)n1) / ((double)n1 - 1.0);
    double var0 = (sum0_sq - sum0 * sum0 / (double)n0) / ((double)n0 - 1.0);

    *level_one_sigma_mv  = (var1 > 0.0) ? sqrt(var1) : 0.0;
    *level_zero_sigma_mv = (var0 > 0.0) ? sqrt(var0) : 0.0;

    return (int)(n1 + n0);
}

int si_meas_horizontal_jitter(const eye_sample_t *samples, size_t num_samples,
                               double ui_ps, double crossing_voltage_mv,
                               double *rms_jitter_ps, double *pp_jitter_ps) {
    if (!samples || num_samples < 100 || ui_ps <= 0.0) return -1;

    /* Detect threshold crossings */
    double *cross_times = malloc(num_samples * sizeof(double));
    if (!cross_times) return -1;
    size_t nc = 0;

    for (size_t i = 1; i < num_samples && nc < num_samples; i++) {
        double v0 = samples[i - 1].voltage_mv;
        double v1 = samples[i].voltage_mv;
        if ((v0 - crossing_voltage_mv) * (v1 - crossing_voltage_mv) < 0.0) {
            /* Interpolate crossing time */
            double frac = (crossing_voltage_mv - v0) / (v1 - v0);
            double t0 = samples[i - 1].time_offset_ps;
            double t1 = samples[i].time_offset_ps;
            cross_times[nc] = t0 + frac * (t1 - t0);
            nc++;
        }
    }

    if (nc < 20) { free(cross_times); return -1; }

    /* Compute crossing time statistics relative to ideal */
    double sum = 0.0, sum_sq = 0.0;
    double min_t = cross_times[0], max_t = cross_times[0];

    for (size_t i = 0; i < nc; i++) {
        double t_ui = fmod(cross_times[i] / ui_ps, 1.0);
        if (t_ui < 0.0) t_ui += 1.0;
        /* Ideal crossing is at 0 or 0.5 UI (alternating) */
        double ideal = (i % 2 == 0) ? 0.0 : 0.5;
        double tie = (t_ui - ideal) * ui_ps;
        sum += tie;
        sum_sq += tie * tie;
        if (tie < min_t) min_t = tie;
        if (tie > max_t) max_t = tie;
    }

    double var = (sum_sq - sum * sum / (double)nc) / ((double)nc - 1.0);

    *rms_jitter_ps = (var > 0.0) ? sqrt(var) : 0.0;
    *pp_jitter_ps  = max_t - min_t;

    free(cross_times);
    return (int)nc;
}

/* ─── L6: Complete Measurement Flows ────────────────────────────────────── */

int si_meas_complete_eye(double (*waveform_func)(double time_ps),
                          const si_meas_config_t *config,
                          si_meas_result_t *result,
                          const char *standard_name) {
    if (!waveform_func || !config || !result) return -1;

    si_meas_result_init(result);

    int num_samples = config->samples_per_acq * config->num_acquisitions;
    if (num_samples > 1000000) num_samples = 1000000;

    double ui_ps = 1000.0 / config->data_rate_gbps;

    /* Equivalent-time sampling */
    eye_sample_t *samples = malloc((size_t)num_samples * sizeof(eye_sample_t));
    if (!samples) return -1;

    int nacq = si_meas_equivalent_time_sample(waveform_func, ui_ps,
                                               (size_t)num_samples,
                                               config, samples);

    /* Build eye histogram */
    eye_diagram_histogram_init(&result->eye_histogram, &config->eye_config);
    for (int i = 0; i < nacq; i++) {
        double t_ui = fmod(samples[i].time_offset_ps / ui_ps, 1.0);
        if (t_ui < 0.0) t_ui += 1.0;
        eye_diagram_histogram_add_sample(&result->eye_histogram,
                                          t_ui, samples[i].voltage_mv);
    }

    /* Compute eye results */
    eye_diagram_compute_from_histogram(&result->eye_histogram,
                                        &config->eye_config,
                                        &result->eye);

    /* Eye mask test */
    if (standard_name) {
        if (eye_diagram_mask_create(standard_name, config->data_rate_gbps,
                                     &result->eye_mask) == 0) {
            result->eye_mask_pass = eye_diagram_mask_test(
                &result->eye_histogram,
                &result->eye_mask,
                result->eye_mask.mask_margin_pct * result->eye.eye_amplitude_mv
                / 100.0);
        }
    } else {
        result->eye_mask_pass = 1; /* No mask = pass by default */
    }

    /* Compute rise/fall time */
    result->eye.rise_time_ps = eye_diagram_rise_time(
        samples, (size_t)nacq, ui_ps, result->eye.eye_amplitude_mv);
    result->eye.fall_time_ps = eye_diagram_fall_time(
        samples, (size_t)nacq, ui_ps, result->eye.eye_amplitude_mv);

    free(samples);
    return 0;
}

int si_meas_complete_jitter(double (*waveform_func)(double time_ps),
                             const si_meas_config_t *config,
                             si_meas_result_t *result) {
    if (!waveform_func || !config || !result) return -1;

    double ui_ps = 1000.0 / config->data_rate_gbps;
    int num_samples = config->samples_per_acq;
    int max_edges = num_samples / 4;

    /* Generate waveform samples */
    double *waveform = malloc((size_t)num_samples * sizeof(double));
    double *edge_times = malloc((size_t)max_edges * sizeof(double));
    jitter_tie_t *tie = malloc((size_t)max_edges * sizeof(jitter_tie_t));

    if (!waveform || !edge_times || !tie) {
        free(waveform); free(edge_times); free(tie);
        return -1;
    }

    double sample_period_ps = 1000.0 / config->sample_rate_gsps;
    for (int i = 0; i < num_samples; i++) {
        waveform[i] = waveform_func((double)i * sample_period_ps);
    }

    /* Detect edges */
    int num_edges = jitter_detect_edges(waveform, (size_t)num_samples,
                                         sample_period_ps,
                                         config->trigger.trigger_level_mv,
                                         JITTER_EDGE_BOTH,
                                         edge_times, (size_t)max_edges);
    free(waveform);

    if (num_edges < 100) {
        free(edge_times); free(tie);
        return -1;
    }

    /* Compute TIE */
    int num_tie = jitter_tie_compute(edge_times, (size_t)num_edges,
                                      ui_ps, tie);
    free(edge_times);

    if (num_tie < 100) {
        free(tie);
        return -1;
    }

    /* Correct for trigger jitter */
    si_meas_trigger_jitter_correct(
        tie, (size_t)num_tie, config->trigger.trigger_jitter_ps);

    /* Compute statistics */
    jitter_stats_compute(tie, (size_t)num_tie, &result->jitter_stats);

    /* Decompose jitter */
    jitter_decompose(tie, (size_t)num_tie, JITTER_DEFAULT_BER, &result->jitter);
    result->jitter_valid = result->jitter.decomposition_valid;

    /* Dual-Dirac estimate */
    jitter_histogram_t jhist;
    jitter_histogram_build(tie, (size_t)num_tie, &jhist);

    double sigma_rj;
    if (jitter_rj_sigma_estimate(&jhist, &sigma_rj) == 0) {
        double dj_pp;
        jitter_dj_pp_estimate(&jhist, &dj_pp);
        result->dual_dirac.sigma_rj_ps         = sigma_rj;
        result->dual_dirac.dj_delta_delta_ps   = dj_pp;
        result->dual_dirac.tj_at_ber_12_ps     = jitter_tj_at_ber(sigma_rj, dj_pp, 1e-12);
        result->dual_dirac.tj_at_ber_15_ps     = jitter_tj_at_ber(sigma_rj, dj_pp, 1e-15);
        result->dual_dirac.model_valid = 1;
    }

    /* Build bathtub curve */
    ber_bathtub_curve_build(tie, (size_t)num_tie, ui_ps, 64, &result->bathtub);

    free(tie);
    return 0;
}

int si_meas_complete_ber(const uint8_t *tx_bits, const uint8_t *rx_bits,
                          size_t num_bits,
                          const si_meas_config_t *config,
                          si_meas_result_t *result) {
    if (!tx_bits || !rx_bits || !config || !result) return -1;

    ber_test_compare(tx_bits, rx_bits, num_bits, &result->ber_result);
    result->ber_valid = 1;

    return 0;
}

/* ─── L6: Integrated Analysis ───────────────────────────────────────────── */

double si_meas_timing_margin(double ui_ps, const jitter_dual_dirac_t *dual_dirac) {
    if (ui_ps <= 0.0 || !dual_dirac || !dual_dirac->model_valid) return 0.0;
    double margin = ui_ps - dual_dirac->tj_at_ber_12_ps;
    return (margin > 0.0) ? margin : 0.0;
}

double si_meas_voltage_margin(const eye_diagram_result_t *eye) {
    if (!eye || eye->eye_amplitude_mv <= 0.0) return 0.0;
    double avg_noise = (eye->level_one_sigma_mv + eye->level_zero_sigma_mv) / 2.0;
    double margin = eye->eye_height_mv - 6.0 * avg_noise;
    return (margin > 0.0) ? margin : 0.0;
}

double si_meas_compute_score(const si_meas_result_t *result,
                              double target_ber) {
    if (!result) return 0.0;

    double score = 0.0;

    /* Eye opening score (40%) */
    if (result->eye.eye_amplitude_mv > 0.0) {
        double eye_quality = result->eye.eye_width_ui
            * (result->eye.eye_height_mv / result->eye.eye_amplitude_mv);
        score += 40.0 * eye_quality;
    }

    /* Jitter margin score (35%) */
    if (result->dual_dirac.model_valid && result->eye.eye_amplitude_mv > 0.0) {
        double ui_ps = 100.0; /* Default 10 Gbps UI = 100 ps */
        double jitter_margin = 1.0 - result->dual_dirac.tj_at_ber_12_ps / ui_ps;
        if (jitter_margin < 0.0) jitter_margin = 0.0;
        score += 35.0 * jitter_margin;
    }

    /* BER margin score (25%) */
    if (result->ber_valid && target_ber > 0.0) {
        double ber_margin = 1.0 - result->ber_result.ber_measured / target_ber;
        if (ber_margin < 0.0) ber_margin = 0.0;
        score += 25.0 * ber_margin;
    }

    return score;
}

double si_meas_max_data_rate(const si_meas_result_t *result) {
    if (!result || !result->dual_dirac.model_valid) return 0.0;

    /* Max data rate ≈ 1 / TJ(BER=1e-12)
     * This is the data rate at which timing margin becomes zero. */
    double tj = result->dual_dirac.tj_at_ber_12_ps;
    if (tj <= 0.0) return 100.0; /* Infinite margin = 100 Gbps cap */

    double max_rate_gt = 1000.0 / tj; /* in GT/s */
    return max_rate_gt;
}

/* ─── Report ────────────────────────────────────────────────────────────── */

int si_meas_report(const si_meas_result_t *result,
                    char *buffer, size_t buf_size) {
    if (!result || !buffer || buf_size == 0) return 0;

    int printed = snprintf(buffer, buf_size,
        "══════ Signal Integrity Report ══════\n\n"
        "  ── Eye Diagram ──\n"
        "  Amplitude:         %8.2f mV\n"
        "  Eye Height (3σ):   %8.2f mV\n"
        "  Eye Width:         %8.2f ps\n"
        "  Q-Factor:          %8.2f\n"
        "  SNR:               %8.2f dB\n"
        "  Mask Test:         %s\n\n",
        result->eye.eye_amplitude_mv,
        result->eye.eye_height_mv,
        result->eye.eye_width_ps,
        result->eye.q_factor,
        result->eye.snr_db,
        result->eye_mask_pass ? "PASS" : "FAIL"
    );

    if (result->jitter_valid && printed < (int)buf_size) {
        printed += snprintf(buffer + printed, buf_size - printed,
            "  ── Jitter ──\n"
            "  TJ (BER=1e-12):    %8.2f ps\n"
            "  RJ (σ):            %8.2f ps\n"
            "  DJ (δδ):           %8.2f ps\n"
            "  Method:            %s\n\n",
            result->dual_dirac.tj_at_ber_12_ps,
            result->dual_dirac.sigma_rj_ps,
            result->dual_dirac.dj_delta_delta_ps,
            result->jitter.method
        );
    }

    if (result->ber_valid && printed < (int)buf_size) {
        printed += snprintf(buffer + printed, buf_size - printed,
            "  ── BER ──\n"
            "  BER Measured:      %12.3e\n"
            "  Total Bits:        %12llu\n"
            "  Error Count:       %12llu\n\n",
            result->ber_result.ber_measured,
            (unsigned long long)result->ber_result.total_bits,
            (unsigned long long)result->ber_result.error_count
        );
    }

    if (printed < (int)buf_size) {
        printed += snprintf(buffer + printed, buf_size - printed,
            "  ── Summary ──\n"
            "  Timing Margin:     %8.2f ps\n"
            "  Voltage Margin:    %8.2f mV\n"
            "  SI Score:          %8.1f / 100\n"
            "══════════════════════════════════════\n",
            result->timing_margin_ps,
            result->voltage_margin_mv,
            result->si_score
        );
    }

    return printed;
}

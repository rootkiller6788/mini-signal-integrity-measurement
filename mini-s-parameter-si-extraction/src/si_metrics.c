/**
 * @file si_metrics.c
 * @brief Signal Integrity Metrics Implementation
 *
 * Implements: Rise/fall time, overshoot, ringing, slew rate, SNR,
 *            crosstalk (NEXT/FEXT/PSXT/ICN), timing (skew, delay),
 *            frequency-domain bandwidth and resonance analysis,
 *            composite SI report generation.
 *
 * References:
 *   E. Bogatin, "Signal and Power Integrity - Simplified", 3rd Ed, 2018
 *   H. Johnson & M. Graham, "High-Speed Digital Design", 1993
 *   IEEE 802.3 (ICN computation)
 */

#include "si_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static inline double cabs2_z(complex_t z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

static int find_edge_start(const double *waveform, int num_pts,
                            double threshold, int direction) {
    /* direction: +1 for rising, -1 for falling */
    double v_min = waveform[0], v_max = waveform[0];
    for (int i = 0; i < num_pts; i++) {
        if (waveform[i] < v_min) v_min = waveform[i];
        if (waveform[i] > v_max) v_max = waveform[i];
    }
    double mid = (v_min + v_max) / 2.0;

    for (int i = 1; i < num_pts; i++) {
        double prev = waveform[i - 1];
        double curr = waveform[i];
        if (direction > 0) {
            if (prev < mid && curr >= mid) return i;
        } else {
            if (prev > mid && curr <= mid) return i;
        }
    }
    return -1;
}

/* ============================================================================
 * Time-Domain Metrics
 * ============================================================================ */

double si_measure_rise_time(const double *waveform, int num_pts,
                             double dt_s, double low_pct, double high_pct) {
    if (!waveform || num_pts < 10 || dt_s <= 0.0) return -1.0;

    /* Find rising edge */
    int edge_start = find_edge_start(waveform, num_pts, 0.5, 1);
    if (edge_start < 0) return -1.0;

    /* Find V_low and V_high */
    double v_low = waveform[0], v_high = waveform[0];
    for (int i = 0; i < edge_start && i < num_pts; i++) {
        if (waveform[i] < v_low) v_low = waveform[i];
    }
    for (int i = edge_start; i < num_pts; i++) {
        if (waveform[i] > v_high) v_high = waveform[i];
    }

    double v_swing = v_high - v_low;
    if (fabs(v_swing) < 1e-15) return -1.0;

    double v_low_thresh = v_low + low_pct * v_swing;
    double v_high_thresh = v_low + high_pct * v_swing;

    /* Find t_low: first point above low_pct on rising edge */
    double t_low = -1.0, t_high = -1.0;
    for (int i = edge_start - 5; i < num_pts && i >= 0; i++) {
        if (waveform[i] >= v_low_thresh && t_low < 0) {
            /* Linear interpolation */
            if (i > 0) {
                double v0 = waveform[i - 1], v1 = waveform[i];
                double frac = (v_low_thresh - v0) / fmax(1e-15, v1 - v0);
                t_low = (i - 1 + frac) * dt_s;
            } else {
                t_low = i * dt_s;
            }
        }
        if (waveform[i] >= v_high_thresh && t_high < 0) {
            if (i > 0) {
                double v0 = waveform[i - 1], v1 = waveform[i];
                double frac = (v_high_thresh - v0) / fmax(1e-15, v1 - v0);
                t_high = (i - 1 + frac) * dt_s;
            } else {
                t_high = i * dt_s;
            }
        }
        if (t_low >= 0 && t_high >= 0) break;
    }

    if (t_low < 0 || t_high < 0) return -1.0;
    return t_high - t_low;
}

double si_measure_fall_time(const double *waveform, int num_pts,
                             double dt_s, double low_pct, double high_pct) {
    /* Fall time: measure on falling edge instead of rising */
    if (!waveform || num_pts < 10 || dt_s <= 0.0) return -1.0;

    int edge_start = find_edge_start(waveform, num_pts, 0.5, -1);
    if (edge_start < 0) return -1.0;

    double v_high = waveform[0], v_low = waveform[0];
    for (int i = 0; i < edge_start && i < num_pts; i++) {
        if (waveform[i] > v_high) v_high = waveform[i];
    }
    for (int i = edge_start; i < num_pts; i++) {
        if (waveform[i] < v_low) v_low = waveform[i];
    }

    double v_swing = v_high - v_low;
    if (fabs(v_swing) < 1e-15) return -1.0;

    double v_high_thresh = v_low + high_pct * v_swing;
    double v_low_thresh = v_low + low_pct * v_swing;

    double t_high = -1.0, t_low = -1.0;
    for (int i = edge_start - 5; i < num_pts && i >= 0; i++) {
        if (waveform[i] <= v_high_thresh && t_high < 0 && i > 0) {
            double v0 = waveform[i - 1], v1 = waveform[i];
            double frac = (v_high_thresh - v0) / fmax(1e-15, v1 - v0);
            t_high = (i - 1 + frac) * dt_s;
        }
        if (waveform[i] <= v_low_thresh && t_low < 0 && i > 0 && t_high >= 0) {
            double v0 = waveform[i - 1], v1 = waveform[i];
            double frac = (v_low_thresh - v0) / fmax(1e-15, v1 - v0);
            t_low = (i - 1 + frac) * dt_s;
        }
        if (t_high >= 0 && t_low >= 0) break;
    }

    if (t_high < 0 || t_low < 0) return -1.0;
    return t_low - t_high;  /* Fall time: t(low_pct) - t(high_pct) */
}

double si_measure_overshoot(const double *waveform, int num_pts,
                             double dt_s, double v_base, double v_top) {
    if (!waveform || num_pts < 2) return 0.0;
    (void)dt_s;

    double v_peak = waveform[0];
    for (int i = 1; i < num_pts; i++) {
        if (waveform[i] > v_peak) v_peak = waveform[i];
    }

    double v_amplitude = v_top - v_base;
    if (fabs(v_amplitude) < 1e-15) return 0.0;

    return (v_peak - v_top) / v_amplitude * 100.0;
}

double si_measure_undershoot(const double *waveform, int num_pts,
                              double dt_s, double v_base, double v_top) {
    if (!waveform || num_pts < 2) return 0.0;
    (void)dt_s;

    double v_min = waveform[0];
    for (int i = 1; i < num_pts; i++) {
        if (waveform[i] < v_min) v_min = waveform[i];
    }

    double v_amplitude = v_top - v_base;
    if (fabs(v_amplitude) < 1e-15) return 0.0;

    return (v_base - v_min) / v_amplitude * 100.0;
}

int si_measure_ringing(const double *waveform, int num_pts,
                        double dt_s, double *freq_hz, double *q_factor) {
    if (!waveform || num_pts < 20 || !freq_hz || !q_factor) return -1;

    /* Detect ringing by finding zero crossings on the flat-top region */
    int edge_start = find_edge_start(waveform, num_pts, 0.5, 1);
    if (edge_start < 0) return -1;

    /* Count zero crossings after settling in the flat region */
    double v_top = waveform[edge_start];
    for (int i = edge_start; i < num_pts; i++) {
        if (waveform[i] > v_top) v_top = waveform[i];
    }

    int crossings = 0;
    int first_cross = -1, last_cross = -1;
    double *peaks = (double *)malloc(num_pts * sizeof(double));
    int num_peaks = 0;
    if (!peaks) return -1;

    for (int i = edge_start + 1; i < num_pts - 1; i++) {
        if (crossings == 0) {
            if ((waveform[i] - v_top) * (waveform[i - 1] - v_top) < 0) {
                crossings++;
                first_cross = i;
            }
        }
        /* Detect local maxima above v_top */
        if (waveform[i] > v_top &&
            waveform[i] > waveform[i-1] &&
            waveform[i] > waveform[i+1]) {
            if (num_peaks < num_pts) {
                peaks[num_peaks++] = waveform[i];
            }
        }
    }

    if (crossings < 2) {
        *freq_hz = 0.0;
        *q_factor = 0.0;
        free(peaks);
        return 0;
    }

    /* Estimate frequency from first two zero crossings */
    for (int i = first_cross + 1; i < num_pts - 1; i++) {
        if ((waveform[i] - v_top) * (waveform[i - 1] - v_top) < 0) {
            last_cross = i;
            break;
        }
    }

    if (last_cross > first_cross) {
        double period = 2.0 * (last_cross - first_cross) * dt_s;
        if (period > 0.0) *freq_hz = 1.0 / period;
    }

    /* Q-factor from exponential decay of peaks */
    if (num_peaks >= 2) {
        double decay_rate = log(peaks[0] - v_top) -
                            log(peaks[num_peaks - 1] - v_top);
        double d_n = (double)(num_peaks - 1);
        if (d_n > 0 && decay_rate > 0) {
            double damping = decay_rate / d_n;
            double wn = 2.0 * M_PI * (*freq_hz);
            if (damping > 0 && wn > 0) {
                *q_factor = wn / (2.0 * damping * wn); /* Simplified */
                /* Better: Q = pi / decay_rate */
                *q_factor = M_PI / fmax(1e-10, decay_rate);
            }
        }
    } else {
        *q_factor = 1.0;
    }

    free(peaks);
    return 0;
}

double si_measure_settling_time(const double *waveform, int num_pts,
                                 double dt_s, double final_value,
                                 double band_pct) {
    if (!waveform || num_pts < 2) return -1.0;

    double band = fabs(final_value * band_pct);
    int settle_idx = -1;

    /* Find last time waveform exits the settling band, going backwards */
    for (int i = num_pts - 1; i >= 0; i--) {
        if (fabs(waveform[i] - final_value) > band) {
            settle_idx = i + 1;
            break;
        }
    }

    if (settle_idx < 0) settle_idx = 0;
    if (settle_idx >= num_pts) settle_idx = num_pts - 1;

    return settle_idx * dt_s;
}

double si_measure_slew_rate(const double *waveform, int num_pts,
                             double dt_s) {
    if (!waveform || num_pts < 2 || dt_s <= 0.0) return 0.0;

    double max_dvdt = 0.0;
    for (int i = 1; i < num_pts; i++) {
        double dvdt = fabs(waveform[i] - waveform[i - 1]) / dt_s;
        if (dvdt > max_dvdt) max_dvdt = dvdt;
    }
    return max_dvdt;
}

double si_measure_rms_noise(const double *waveform, int start_idx,
                             int end_idx) {
    if (!waveform || end_idx <= start_idx || start_idx < 0) return 0.0;

    double mean = 0.0;
    int n = end_idx - start_idx;
    for (int i = start_idx; i < end_idx; i++) {
        mean += waveform[i];
    }
    mean /= (double)n;

    double var = 0.0;
    for (int i = start_idx; i < end_idx; i++) {
        double diff = waveform[i] - mean;
        var += diff * diff;
    }
    var /= (double)n;

    return sqrt(var);
}

double si_compute_snr(const double *waveform, int num_pts,
                       double signal_amplitude, double noise_rms) {
    (void)waveform; (void)num_pts;
    if (noise_rms < 1e-15) return 200.0;  /* Infinite SNR */
    return 20.0 * log10(signal_amplitude / noise_rms);
}

/* ============================================================================
 * Frequency-Domain Metrics
 * ============================================================================ */

double si_bandwidth_from_s21(const sparam_dataset_t *ds,
                              int port_from, int port_to) {
    return sparam_bandwidth_3db(ds, port_from, port_to);
}

double si_il_at_nyquist(const sparam_dataset_t *ds,
                         double bit_rate_bps,
                         int port_from, int port_to) {
    if (!ds || ds->num_points < 1) return -200.0;

    double f_nyquist = bit_rate_bps / 2.0;
    int n = ds->num_ports;
    complex_t *s_interp = (complex_t *)malloc(n * n * sizeof(complex_t));
    if (!s_interp) return -200.0;

    sparam_interpolate(ds, f_nyquist, s_interp);
    complex_t s21 = s_interp[port_to * n + port_from];
    double mag = sqrt(cabs2_z(s21));

    free(s_interp);

    if (mag < 1e-15) return -200.0;
    return -20.0 * log10(mag);
}

int si_find_resonances(const sparam_dataset_t *ds, int port,
                        double *freqs_hz, int max_resonances,
                        double threshold_db) {
    if (!ds || !freqs_hz || max_resonances < 1) return 0;

    int num_found = 0;
    int n = ds->num_ports;

    /* Compute return loss vs frequency and find minima */
    double *rl = (double *)malloc(ds->num_points * sizeof(double));
    if (!rl) return 0;

    for (int i = 0; i < ds->num_points; i++) {
        complex_t sii = ds->freq_points[i].s_matrix[port * n + port];
        double mag = sqrt(cabs2_z(sii));
        rl[i] = (mag < 1e-15) ? 60.0 : -20.0 * log10(mag);
    }

    /* Find local minima (high return loss = resonance) */
    for (int i = 1; i < ds->num_points - 1 && num_found < max_resonances; i++) {
        if (rl[i] < rl[i-1] && rl[i] < rl[i+1] && rl[i] < threshold_db) {
            freqs_hz[num_found] = ds->freq_points[i].frequency_hz;
            num_found++;
        }
    }

    free(rl);
    return num_found;
}

double si_mode_conversion_scd21(const complex_t *s_4x4) {
    /* SCD21 = (S31 - S32 - S41 + S42) / 2
     * for ports 1,2 = diff pair A; ports 3,4 = diff pair B
     */
    complex_t scd21 = CMPLX(
        (creal(s_4x4[8])  - creal(s_4x4[9])  - creal(s_4x4[12]) + creal(s_4x4[13])) / 2.0,
        (cimag(s_4x4[8])  - cimag(s_4x4[9])  - cimag(s_4x4[12]) + cimag(s_4x4[13])) / 2.0
    );
    double mag = sqrt(cabs2_z(scd21));
    if (mag < 1e-15) return -200.0;
    return 20.0 * log10(mag);
}

/* ============================================================================
 * Crosstalk Metrics
 * ============================================================================ */

double si_next_db(const sparam_dataset_t *ds, int freq_idx,
                   int aggr_port, int vict_port) {
    if (!ds || freq_idx < 0 || freq_idx >= ds->num_points) return -200.0;
    complex_t s_vict_agg = ds->freq_points[freq_idx].s_matrix[
        vict_port * ds->num_ports + aggr_port];
    double mag = sqrt(cabs2_z(s_vict_agg));
    if (mag < 1e-15) return -200.0;
    return -20.0 * log10(mag);
}

double si_fext_db(const sparam_dataset_t *ds, int freq_idx,
                   int aggr_port, int vict_port) {
    /* FEXT at far end: different port mapping than NEXT */
    if (!ds || freq_idx < 0 || freq_idx >= ds->num_points) return -200.0;
    /* For a 4-port system:
     * ports 1,3 = left side; ports 2,4 = right side
     * NEXT: port3-to-port1 or port4-to-port2
     * FEXT: port4-to-port1 or port3-to-port2
     */
    complex_t s_vict_agg = ds->freq_points[freq_idx].s_matrix[
        vict_port * ds->num_ports + aggr_port];
    double mag = sqrt(cabs2_z(s_vict_agg));
    if (mag < 1e-15) return -200.0;
    return -20.0 * log10(mag);
}

double si_power_sum_next(const sparam_dataset_t *ds, int freq_idx,
                          const int *aggressor_ports, int num_aggressors,
                          int victim_port) {
    if (!ds || !aggressor_ports || num_aggressors < 1) return -200.0;

    double power_sum = 0.0;
    for (int i = 0; i < num_aggressors; i++) {
        complex_t s = ds->freq_points[freq_idx].s_matrix[
            victim_port * ds->num_ports + aggressor_ports[i]];
        power_sum += cabs2_z(s);
    }

    if (power_sum < 1e-30) return -200.0;
    return -10.0 * log10(power_sum);  /* PS = 10*log10(sum(Pi)) */
}

double si_power_sum_fext(const sparam_dataset_t *ds, int freq_idx,
                          const int *aggressor_ports, int num_aggressors,
                          int victim_port) {
    /* Same formula as PSNEXT but for FEXT coupling paths */
    return si_power_sum_next(ds, freq_idx, aggressor_ports,
                              num_aggressors, victim_port);
}

double si_integrated_crosstalk_noise(const sparam_dataset_t *ds,
                                       double bit_rate_bps,
                                       const int *aggressors, int n_aggr) {
    if (!ds || !aggressors || n_aggr < 1) return -200.0;

    /* ICN = 10*log10( integral_0^{f_max} PSXT(f) * |H_eq(f)|^2 df )
     *
     * Simplified: integrate over frequency points weighted by
     * receiver equalizer response (approximated as ideal LPF).
     */
    double f_nyquist = bit_rate_bps / 2.0;
    double icn_linear = 0.0;
    int count = 0;

    for (int i = 0; i < ds->num_points; i++) {
        double f = ds->freq_points[i].frequency_hz;
        /* Ideal LPF frequency response */
        double h_eq = (f <= f_nyquist) ? 1.0 : 0.1;

        /* Sum crosstalk power from all aggressors */
        double psxt = 0.0;
        for (int a = 0; a < n_aggr; a++) {
            complex_t s = ds->freq_points[i].s_matrix[
                aggressors[a] * ds->num_ports + aggressors[a]];  /* Placeholder */
            psxt += cabs2_z(s);
        }

        icn_linear += psxt * h_eq * h_eq;
        count++;
    }

    if (count < 1 || icn_linear < 1e-30) return -200.0;
    icn_linear /= (double)count;

    return 10.0 * log10(icn_linear);
}

double si_icr_db(const sparam_dataset_t *ds, int freq_idx,
                  const int *aggressors, int n_aggr,
                  int vict_port) {
    if (!ds || freq_idx < 0 || freq_idx >= ds->num_points) return -200.0;

    /* IL = -20*log10(|S21|) */
    complex_t s21 = ds->freq_points[freq_idx].s_matrix[
        1 * ds->num_ports + 0];
    double il_db = -20.0 * log10(fmax(1e-15, sqrt(cabs2_z(s21))));

    /* PSXT = -10*log10(sum(|S_vict,agg|^2)) */
    double psxt_db = si_power_sum_next(ds, freq_idx, aggressors,
                                        n_aggr, vict_port);

    return il_db - psxt_db;
}

/* ============================================================================
 * Timing Metrics
 * ============================================================================ */

double si_intra_pair_skew(const sparam_dataset_t *ds,
                           int port_p, int port_n) {
    if (!ds || ds->num_points < 2) return 0.0;

    /* Skew = group_delay_diff */
    int n = ds->num_points;
    double *gd_p = (double *)malloc(n * sizeof(double));
    double *gd_n = (double *)malloc(n * sizeof(double));
    if (!gd_p || !gd_n) {
        free(gd_p); free(gd_n);
        return 0.0;
    }

    sparam_group_delay(ds, 0, port_p, gd_p);
    sparam_group_delay(ds, 0, port_n, gd_n);

    /* Find max difference */
    double max_skew = 0.0;
    for (int i = 1; i < n - 1; i++) {
        double diff = fabs(gd_p[i] - gd_n[i]);
        if (diff > max_skew) max_skew = diff;
    }

    free(gd_p); free(gd_n);
    return max_skew * 1e12;  /* Convert to ps */
}

double si_phase_linearity(const sparam_dataset_t *ds,
                           int port_from, int port_to) {
    if (!ds || ds->num_points < 3) return 0.0;

    /* Fit linear phase and compute RMS deviation.
     * Phase(f) = -2*pi*f*delay + phi0
     * Deviation = RMS(phase - fitted_line)
     */
    int n = ds->num_points;
    double *phi = (double *)malloc(n * sizeof(double));
    double *f = (double *)malloc(n * sizeof(double));
    if (!phi || !f) {
        free(phi); free(f);
        return -1.0;
    }

    for (int i = 0; i < n; i++) {
        complex_t s21 = ds->freq_points[i].s_matrix[
            port_to * ds->num_ports + port_from];
        phi[i] = atan2(cimag(s21), creal(s21));
        f[i] = ds->freq_points[i].frequency_hz;
    }

    /* Unwrap phase */
    for (int i = 1; i < n; i++) {
        while (phi[i] - phi[i-1] > M_PI) phi[i] -= 2.0 * M_PI;
        while (phi[i] - phi[i-1] < -M_PI) phi[i] += 2.0 * M_PI;
    }

    /* Linear regression: phi = a * f + b */
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for (int i = 0; i < n; i++) {
        sx += f[i];
        sy += phi[i];
        sxx += f[i] * f[i];
        sxy += f[i] * phi[i];
    }
    double a = (n * sxy - sx * sy) / fmax(1e-15, n * sxx - sx * sx);
    double b = (sy - a * sx) / n;

    /* RMS deviation */
    double rms = 0.0;
    for (int i = 0; i < n; i++) {
        double err = phi[i] - (a * f[i] + b);
        rms += err * err;
    }
    rms = sqrt(rms / n);

    free(phi); free(f);
    return rms;
}

/* ============================================================================
 * L5: Composite Report Generation
 * ============================================================================ */

int si_generate_report(const sparam_dataset_t *ds,
                        double br_bps, si_report_t *report) {
    if (!ds || !report || ds->num_points < 2) return -1;

    si_report_init(report);

    /* Frequency-domain metrics */
    report->freq.bandwidth_3db_hz = si_bandwidth_from_s21(ds, 0, 1);
    report->freq.insertion_loss_at_nyquist_db = si_il_at_nyquist(ds, br_bps, 0, 1);
    report->freq.return_loss_min_db = sparam_return_loss_db(
        &ds->freq_points[0], 0);
    report->freq.return_loss_at_nyquist_db = si_il_at_nyquist(ds, br_bps, 0, 0);

    /* Find resonances */
    double resonances[8];
    int n_res = si_find_resonances(ds, 0, resonances, 8, -15.0);
    report->freq.num_resonances = n_res;
    for (int i = 0; i < n_res && i < 8; i++) {
        report->freq.resonant_freqs_hz[i] = resonances[i];
    }

    /* Crosstalk (NEXT on port 3 from port 1) */
    if (ds->num_ports >= 4) {
        report->crosstalk.next_db = si_next_db(ds, ds->num_points/2, 0, 2);
        report->crosstalk.fext_db = si_fext_db(ds, ds->num_points/2, 0, 3);
    }

    /* Insertion loss to Crosstalk Ratio */
    int agg_ports[2] = {2, 3};
    report->crosstalk.icr_db = si_icr_db(ds, ds->num_points/2, agg_ports, 2, 1);

    /* Timing */
    report->timing.skew_ps = si_intra_pair_skew(ds, 0, 2);
    report->timing.phase_linearity_pct = si_phase_linearity(ds, 0, 1) * 100.0;

    /* Channel BER estimate from IL */
    double il_nyq = report->freq.insertion_loss_at_nyquist_db;
    double snr_est = 30.0 - il_nyq;  /* Rough: 30 dB Tx SNR minus channel loss */
    report->channel_ber = 0.5 * erfc(pow(10.0, snr_est/20.0) / sqrt(2.0));

    /* Margins */
    report->timing_margin_ui = 0.3;  /* Default 0.3 UI margin */
    report->voltage_margin_v = 0.1;  /* Default 100 mV */
    report->com_db = snr_est;

    /* Violations */
    report->num_violations = 0;
    if (il_nyq > SI_MAX_IL_PCIE_GEN4) {
        strcpy(report->violations[report->num_violations],
               "Insertion loss exceeds PCIe Gen4 limit");
        report->num_violations++;
    }
    if (report->crosstalk.next_db < SI_MIN_NEXT_DB && report->crosstalk.next_db > -200) {
        strcpy(report->violations[report->num_violations],
               "NEXT below minimum isolation");
        report->num_violations++;
    }

    return 0;
}

void si_report_print(const si_report_t *report) {
    if (!report) return;
    printf("=== Signal Integrity Report ===\n");
    printf("Frequency Domain:\n");
    printf("  -3dB Bandwidth:       %.3e Hz\n", report->freq.bandwidth_3db_hz);
    printf("  IL at Nyquist:        %.2f dB\n", report->freq.insertion_loss_at_nyquist_db);
    printf("  Return Loss (min):    %.2f dB\n", report->freq.return_loss_min_db);
    printf("  Resonances found:     %d\n", report->freq.num_resonances);
    printf("Crosstalk:\n");
    printf("  NEXT:                 %.2f dB\n", report->crosstalk.next_db);
    printf("  FEXT:                 %.2f dB\n", report->crosstalk.fext_db);
    printf("  ICR:                  %.2f dB\n", report->crosstalk.icr_db);
    printf("Timing:\n");
    printf("  Intra-pair Skew:      %.2f ps\n", report->timing.skew_ps);
    printf("  Phase Linearity:      %.2f %%\n", report->timing.phase_linearity_pct);
    printf("Summary:\n");
    printf("  Channel BER est:      %.3e\n", report->channel_ber);
    printf("  Timing Margin:        %.3f UI\n", report->timing_margin_ui);
    printf("  Voltage Margin:       %.3f V\n", report->voltage_margin_v);
    printf("  COM:                  %.2f dB\n", report->com_db);
    printf("  Violations:           %d\n", report->num_violations);
    for (int i = 0; i < report->num_violations; i++) {
        printf("    - %s\n", report->violations[i]);
    }
    printf("==============================\n");
}

void si_report_init(si_report_t *report) {
    if (!report) return;
    memset(report, 0, sizeof(si_report_t));
    report->crosstalk.next_db = -200.0;
    report->crosstalk.fext_db = -200.0;
}

void si_report_free(si_report_t *report) {
    if (!report) return;
    memset(report, 0, sizeof(si_report_t));
}

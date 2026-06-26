/**
 * example_jitter_measurement.c — Period/TIE/C2C Jitter Measurement Demo
 *
 * Demonstrates time-domain jitter measurement on a simulated 100 MHz clock
 * with Gaussian RJ (sigma=1ps) and sinusoidal PJ (100 kHz, 2ps pk-pk).
 */
#include "clock_jitter_types.h"
#include "jitter_measurement.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

int main(void) {
    printf("=== Jitter Measurement Demo: 100 MHz Clock ===\n\n");
    double f0 = 100e6, T0 = 1.0 / f0;
    int n_edges = 10001;
    double *timestamps = malloc(n_edges * sizeof(double));
    if (!timestamps) return 1;

    srand(42);
    double rj_sigma = 1e-12, pj_amp = 1e-12, pj_freq = 100e3;
    for (int i = 0; i < n_edges; i++) {
        double ideal = i * T0;
        double rj = rj_sigma * ((double)rand()/RAND_MAX - 0.5) * 12.0;
        double pj = pj_amp * sin(2.0 * JITTER_PI * pj_freq * ideal);
        timestamps[i] = ideal + rj + pj;
    }

    jitter_result_t period_result;
    jitter_meas_init(&period_result, NULL);
    jitter_measure_period(timestamps, n_edges, T0, &period_result);
    printf("Period Jitter:\n");
    printf("  RMS:       %.3f ps\n", period_result.rms_s * 1e12);
    printf("  Peak-Peak: %.3f ps\n", period_result.peak_peak_s * 1e12);
    printf("  Mean:      %.3f fs\n", period_result.mean_s * 1e15);

    jitter_result_t tie_result;
    jitter_measure_tie(timestamps, n_edges, T0, &tie_result);
    printf("\nTIE Jitter (first 10 samples):\n");
    for (int i = 0; i < 10 && i < tie_result.sample_count; i++)
        printf("  TIE[%d] = %.3f ps\n", i, tie_result.values[i] * 1e12);

    jitter_histogram_t hist;
    jitter_histogram_build(period_result.values, (int)period_result.sample_count, &hist);
    printf("\nHistogram: %d bins, bin_width=%.3f fs\n", hist.num_bins, hist.bin_width_s * 1e15);
    printf("  Data mean=%.3f fs, sigma=%.3f ps\n", hist.data_mean_s * 1e15, hist.data_sigma_s * 1e12);

    free(timestamps);
    printf("\n=== Demo Complete ===\n");
    return 0;
}

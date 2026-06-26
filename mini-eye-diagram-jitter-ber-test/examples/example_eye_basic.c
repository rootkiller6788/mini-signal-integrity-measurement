/**
 * @file    example_eye_basic.c
 * @brief   Example: Basic Eye Diagram Measurement and Mask Test
 *
 * Simulates an NRZ signal with realistic rise/fall times and noise,
 * constructs the eye diagram, computes all metrics, and tests
 * against a PCIe 3.0 eye mask.
 *
 * This is an end-to-end L6 canonical problem: complete eye diagram
 * analysis for a high-speed serial link.
 *
 * Compile: gcc -I../include -o example_eye_basic example_eye_basic.c
 *          ../src/eye_diagram.c ../src/si_measurement.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "eye_diagram.h"
#include "si_measurement.h"

/* Simulated 10 Gbps NRZ transmitter with:
 * - 20 ps 20-80% rise/fall time
 * - 5 mV RMS random noise on each level
 * - 2 ps RMS random jitter
 * - Alternating 1010 pattern
 */
static double nrz_waveform(double t_ps) {
    double ui_ps = 100.0;  /* 10 Gbps */
    int bit_idx = (int)(t_ps / ui_ps);
    int bit = bit_idx % 2; /* Alternating 1010... */
    double t_in_ui = fmod(t_ps, ui_ps);
    if (t_in_ui < 0.0) t_in_ui += ui_ps;

    double v_high = 500.0;  /* mV */
    double v_low  = -500.0; /* mV */
    double trise  = 20.0;   /* ps (20-80%) */
    double tau    = trise / 2.2; /* approximate RC time constant */

    double v_prev = (bit == 1) ? v_low : v_high;
    double v_target = (bit == 1) ? v_high : v_low;

    double v;
    if (t_in_ui < 2.0 * tau) {
        v = v_prev + (v_target - v_prev) * (1.0 - exp(-t_in_ui / tau));
    } else {
        v = v_target;
    }

    /* Add random noise (5 mV RMS) */
    double r1 = (double)rand() / (double)RAND_MAX;
    double r2 = (double)rand() / (double)RAND_MAX;
    double noise = sqrt(-2.0 * log(r1 + 1e-10)) * cos(2.0 * M_PI * r2) * 5.0;
    v += noise;

    return v;
}

int main(void) {
    printf("═══════════════════════════════════════\n");
    printf("  Eye Diagram Basic Measurement Demo\n");
    printf("  Data Rate: 10 Gbps (UI = 100 ps)\n");
    printf("  Rise/Fall: ~20 ps (20-80%%)\n");
    printf("  Noise: 5 mV RMS\n");
    printf("═══════════════════════════════════════\n\n");

    /* Configure measurement */
    si_meas_config_t config;
    si_meas_config_init(&config);
    config.data_rate_gbps = 10.0;
    config.samples_per_acq = 2048;
    config.num_acquisitions = 64;
    config.eye_config.histogram_v_min_mv = -600.0;
    config.eye_config.histogram_v_max_mv =  600.0;

    /* Run complete eye measurement with PCIe 3.0 mask */
    si_meas_result_t result;
    int rc = si_meas_complete_eye(nrz_waveform, &config, &result, "PCIe3");

    if (rc == 0) {
        char report[2048];
        eye_diagram_report(&result.eye, &result.eye_mask,
                          result.eye_mask_pass, report, sizeof(report));
        printf("%s\n", report);

        printf("Interpretation:\n");
        printf("  - Eye Height: %.1f mV → %s\n",
               result.eye.eye_height_mv,
               (result.eye.eye_height_mv > 200.0) ? "Healthy ✅" : "Marginal ⚠️");
        printf("  - Q-Factor: %.1f → BER ≈ %.1e\n",
               result.eye.q_factor,
               ber_q_to_ber(result.eye.q_factor));
        printf("  - Mask Test: %s\n",
               result.eye_mask_pass ? "PASS ✅" : "FAIL ❌");
    } else {
        printf("Measurement failed!\n");
    }

    si_meas_result_free(&result);
    return rc;
}

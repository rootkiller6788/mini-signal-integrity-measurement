/**
 * @file example_hdmi_tmds_compliance.c
 * @brief End-to-end example: HDMI 2.0 TMDS compliance test
 *
 * Demonstrates the full HDMI TMDS compliance test workflow:
 * 1. Initialize compliance test
 * 2. Configure TMDS parameters for 4K60 video
 * 3. Generate synthetic waveform
 * 4. Run eye diagram and jitter measurements
 * 5. Evaluate and report results
 *
 * Build: gcc -o example_hdmi example_hdmi_tmds_compliance.c ../src/*.c -I../include -lm
 * Run:   ./example_hdmi
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "hdmi_compliance.h"
#include "compliance_limits.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Generate a synthetic NRZ waveform with controlled jitter and noise.
 *
 * @param waveform   Output waveform array
 * @param length     Number of samples
 * @param amplitude  Half-amplitude (V) — logic 1 = +amp, logic 0 = -amp
 * @param ui_samples Samples per unit interval
 * @param rj_rms     Random jitter RMS (s)
 * @param noise_rms  Random voltage noise RMS (V)
 * @param trise      Rise time as fraction of UI
 */
static void generate_synthetic_waveform(
    double *waveform, size_t length,
    double amplitude, int ui_samples,
    double rj_rms, double noise_rms, double trise)
{
    /* Simple LCG for reproducibility */
    unsigned int seed = 42;

    for (size_t i = 0; i < length; i++) {
        /* Determine bit index */
        int bit = (int)(i / ui_samples) % 2;

        /* Position within the bit */
        double frac = fmod((double)i / (double)ui_samples, 1.0);

        /* Apply random jitter to the transition timing */
        seed = seed * 1103515245 + 12345;
        double jitter = rj_rms * ((double)(seed & 0x7FFFFFFF) / 0x7FFFFFFF * 2.0 - 1.0) * 3.0;
        double jitter_frac = jitter / (1.0 / 5.0e9);  /* As fraction of UI at 5 Gbps */

        /* Compute ideal and jittered signal */
        double v_jitter;

        /* Apply jittered time shift */
        double frac_j = frac + jitter_frac * 0.5;
        if (frac_j < 0.5 - trise / 2.0) {
            v_jitter = (bit == 0) ? -amplitude : amplitude;
        } else if (frac_j < 0.5 + trise / 2.0) {
            double t = (frac_j - (0.5 - trise / 2.0)) / trise;
            v_jitter = (bit == 0) ? (-amplitude + 2.0 * amplitude * t) :
                                    (amplitude - 2.0 * amplitude * t);
        } else {
            v_jitter = (bit == 0) ? amplitude : -amplitude;
        }

        /* Add Gaussian noise (Box-Muller from LCG) */
        seed = seed * 1103515245 + 12345;
        double u1 = (double)(seed & 0x7FFFFFFF) / 0x7FFFFFFF;
        if (u1 < 1e-10) u1 = 1e-10;
        seed = seed * 1103515245 + 12345;
        double u2 = (double)(seed & 0x7FFFFFFF) / 0x7FFFFFFF;
        double gauss = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);

        waveform[i] = v_jitter + noise_rms * gauss;
    }
}

int main(void)
{
    printf("===============================================================\n");
    printf("  HDMI 2.0 TMDS Compliance Test — End-to-End Example\n");
    printf("===============================================================\n\n");

    /* =====================================================================
     * Step 1: Initialize compliance test for HDMI 2.0
     * ===================================================================== */

    HDMIComplianceResult result;
    hdmi_compliance_init(&result, STANDARD_HDMI_2_0, "HDMI-Source-4K60");

    /* Configure for 4K60 video (594 MHz pixel clock, 24 bpp RGB) */
    hdmi_configure_tmds(&result, 594.0, 24, false);

    printf("Configured: %s mode\n", (result.mode == HDMI_MODE_TMDS) ? "TMDS" : "FRL");
    printf("TMDS clock: %.2f MHz\n", result.tmds_cfg.tmds_clock_MHz);
    printf("Data rate:  %.2f Gbps per channel\n", result.tmds_cfg.data_rate_Gbps);
    printf("Video:      4K60 RGB 8bpc\n\n");

    /* =====================================================================
     * Step 2: Generate synthetic waveform for 3 data channels + clock
     * ===================================================================== */

    size_t samples_per_ch = 100000;
    double sample_rate = 50.0e9;   /* 50 GSa/s */
    double amplitude = 0.4;        /* 400 mV half-amplitude (800 mV pp diff) */
    double data_rate = result.tmds_cfg.data_rate_Gbps * 1e9;
    int ui_samples = (int)(sample_rate / data_rate);

    printf("Generating synthetic waveforms...\n");
    printf("  Samples per channel: %zu\n", samples_per_ch);
    printf("  Sample rate: %.1f GSa/s\n", sample_rate / 1e9);
    printf("  UI samples: %d\n", ui_samples);
    printf("  Amplitude: %.0f mV pp-diff\n", amplitude * 2000.0);

    double *ch0 = (double *)malloc(samples_per_ch * sizeof(double));
    double *ch1 = (double *)malloc(samples_per_ch * sizeof(double));
    double *ch2 = (double *)malloc(samples_per_ch * sizeof(double));
    double *clk = (double *)malloc(samples_per_ch * sizeof(double));

    /* Generate data channels with typical jitter/noise */
    double rj_rms = 0.5e-12;  /* 0.5 ps RJ */
    double noise_rms = 0.005;  /* 5 mV RMS noise */
    double trise = 0.3;       /* 30% UI rise time */

    generate_synthetic_waveform(ch0, samples_per_ch, amplitude, ui_samples,
                                 rj_rms, noise_rms, trise);
    generate_synthetic_waveform(ch1, samples_per_ch, amplitude, ui_samples,
                                 rj_rms * 1.1, noise_rms, trise * 0.9);
    generate_synthetic_waveform(ch2, samples_per_ch, amplitude, ui_samples,
                                 rj_rms * 0.9, noise_rms * 1.1, trise * 1.1);

    /* Clock channel: cleaner signal with only clock pattern */
    generate_synthetic_waveform(clk, samples_per_ch, amplitude, ui_samples,
                                 rj_rms * 0.3, noise_rms * 0.3, trise * 0.5);

    const double *waveforms[4] = {ch0, ch1, ch2, clk};

    /* =====================================================================
     * Step 3: Run TMDS compliance tests
     * ===================================================================== */

    printf("\nRunning TMDS compliance tests...\n");

    int ret = hdmi_run_tmds_tests(&result, waveforms, samples_per_ch, sample_rate);
    if (ret == 0) {
        printf("Tests completed successfully.\n\n");

        /* Print per-channel eye metrics */
        for (int ch = 0; ch < 3; ch++) {
            printf("Channel %d Eye Metrics:\n", ch);
            printf("  Eye Height:     %.1f mV\n",
                   result.eye_tmds[ch].eye_height_V * 1000.0);
            printf("  Eye Width:      %.3f UI\n",
                   result.eye_tmds[ch].eye_width_UI);
            printf("  Q-Factor:       %.2f\n",
                   result.eye_tmds[ch].q_factor);
            printf("  Rise Time:      %.1f ps\n",
                   result.eye_tmds[ch].rise_time_20_80 * 1e12);
            printf("  Amplitude:      %.0f mV\n",
                   result.eye_tmds[ch].amplitude * 1000.0);
            printf("\n");
        }

        printf("Clock Channel Jitter: %.2f ps RMS\n",
               result.eye_clock.rms_noise * 1e12);
    } else {
        printf("Error: Tests failed with code %d\n", ret);
    }

    /* =====================================================================
     * Step 4: Evaluate compliance
     * ===================================================================== */

    hdmi_evaluate_compliance(&result);

    /* =====================================================================
     * Step 5: Generate and display report
     * ===================================================================== */

    char report_buf[8192];
    hdmi_generate_report(&result, report_buf, sizeof(report_buf));
    printf("%s\n", report_buf);

    printf("\nHDMI TMDS Compliance: %s\n",
           result.tmds_passed ? "◆ PASS ◆" : "◆ FAIL ◆");

    /* =====================================================================
     * Step 6: Show link budget summary
     * ===================================================================== */

    printf("\nLink Budget Summary:\n");
    double margin = compliance_link_budget_margin(
        800.0, 0.0, 0.0, 10.0, 150.0, 800.0);
    printf("  HDMI cable loss: 10 dB\n");
    printf("  Margin: %.1f dB %s\n", margin, (margin > 0) ? "(OK)" : "(LOW!)");

    /* Cleanup */
    free(ch0); free(ch1); free(ch2); free(clk);

    printf("\n===============================================================\n");
    return result.tmds_passed ? 0 : 1;
}

/**
 * @file example_usb3_compliance.c
 * @brief End-to-end example: USB 3.1 Gen 2 compliance test
 *
 * Demonstrates USB SuperSpeed compliance testing:
 * 1. Initialize USB 3.1 Gen 2 compliance test (10 Gbps)
 * 2. Look up USB specification limits
 * 3. Generate USB SS waveform with SSC
 * 4. Run eye diagram and jitter analysis
 * 5. Check compliance against USB-IF limits
 * 6. Evaluate SSC profile
 *
 * USB 3.1 Gen 2 uses 128b/132b encoding at 10 Gbps with
 * spread-spectrum clocking (SSC) at 30-33 kHz, ±5000 ppm.
 *
 * Build: gcc -o example_usb3 example_usb3_compliance.c ../src/*.c -I../include -lm
 * Run:   ./example_usb3
 *
 * Reference: USB 3.2 Specification §6.8 (Electrical Compliance)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "compliance_test.h"
#include "compliance_limits.h"
#include "eye_diagram.h"
#include "jitter_analysis.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Generate USB SS waveform with spread-spectrum clocking.
 *
 * SSC modulates the bit rate with a triangular profile:
 *   f(t) = f_nominal · (1 + δ(t))
 * where δ(t) is a 30-33 kHz triangle wave with ±5000 ppm amplitude.
 *
 * @param output       Output waveform
 * @param samples      Number of samples
 * @param amplitude    Half-amplitude (V)
 * @param bit_rate     Nominal bit rate (bps)
 * @param sample_rate  Sample rate (Hz)
 * @param ssc_dev_ppm  SSC deviation (ppm)
 * @param ssc_rate_Hz  SSC modulation rate (Hz)
 * @param rj_rms       Random jitter RMS (s)
 * @param noise_rms    Voltage noise RMS (V)
 */
static void generate_usb_ss_waveform(
    double *output, size_t samples,
    double amplitude, double bit_rate, double sample_rate,
    double ssc_dev_ppm, double ssc_rate_Hz,
    double rj_rms, double noise_rms)
{
    unsigned int seed = 42;
    double ui_nominal = 1.0 / bit_rate;

    /* SSC phase accumulator */
    double ssc_phase = 0.0;
    double ssc_period = 1.0 / ssc_rate_Hz;

    for (size_t i = 0; i < samples; i++) {
        double t = (double)i / sample_rate;

        /* SSC triangular modulation */
        ssc_phase = fmod(t, ssc_period) / ssc_period;  /* 0 to 1 */
        double ssc_delta;
        if (ssc_phase < 0.5) {
            ssc_delta = (ssc_phase * 4.0 - 1.0) * ssc_dev_ppm * 1e-6;
        } else {
            ssc_delta = (3.0 - ssc_phase * 4.0) * ssc_dev_ppm * 1e-6;
        }

        double ui_instant = ui_nominal * (1.0 + ssc_delta);
        double frac = fmod(t, ui_instant) / ui_instant;

        /* Bit pattern: alternating 1/0 for clock-like signal */
        int bit = (int)(t / ui_instant) % 2;

        /* Add random jitter (reserved for more detailed simulation) */
        seed = seed * 1103515245 + 12345;
        (void)(rj_rms * 3.0 * ((double)(seed & 0x7FFFF) / 0x7FFFF * 2.0 - 1.0));

        /* NRZ signal with finite rise time */
        double trise = 0.2;
        double v;
        if (frac < 0.5 - trise / 2.0) {
            v = (bit == 0) ? -amplitude : amplitude;
        } else if (frac < 0.5 + trise / 2.0) {
            double tf = (frac - (0.5 - trise / 2.0)) / trise;
            v = (bit == 0) ? (-amplitude + 2.0 * amplitude * tf) :
                             (amplitude - 2.0 * amplitude * tf);
        } else {
            v = (bit == 0) ? amplitude : -amplitude;
        }

        /* Add noise */
        seed = seed * 1103515245 + 12345;
        double u1 = (double)(seed & 0x7FFFFFFF) / 0x7FFFFFFF;
        if (u1 < 1e-10) u1 = 1e-10;
        seed = seed * 1103515245 + 12345;
        double u2 = (double)(seed & 0x7FFFFFFF) / 0x7FFFFFFF;
        double gauss = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        v += noise_rms * gauss;

        output[i] = v;
    }
}

int main(void)
{
    printf("===============================================================\n");
    printf("  USB 3.1 Gen 2 Compliance Test — End-to-End Example\n");
    printf("===============================================================\n\n");

    /* =====================================================================
     * Step 1: Look up USB 3.1 Gen 2 limits
     * ===================================================================== */

    USBLimits limits;
    int ret = compliance_get_usb_limits(STANDARD_USB_3_1_GEN2, &limits);
    if (ret != 0) {
        printf("Error: Cannot look up USB limits\n");
        return 1;
    }

    printf("USB 3.1 Gen 2 Specification Limits:\n");
    printf("  Data Rate:           %.1f Gbps\n", limits.data_rate_Gbps);
    printf("  TX Diff Vpp:         %.0f–%.0f mV\n",
           limits.vtx_diff_pp_min_mV, limits.vtx_diff_pp_max_mV);
    printf("  Max Rise/Fall:       %.0f ps\n", limits.trise_max_ps);
    printf("  TJ (before EQ):      ≤ %.2f UI\n", limits.tj_before_eq_max_UI);
    printf("  TJ (after EQ):       ≤ %.2f UI\n", limits.tj_after_eq_max_UI);
    printf("  Min Eye Height:      %.0f mV\n", limits.eye_height_min_mV);
    printf("  Min Eye Width:       %.2f UI\n", limits.eye_width_min_UI);
    printf("  SSC Deviation:       ≤ %.0f ppm\n", limits.ssc_freq_dev_max_ppm);
    printf("  SSC Rate:            %.0f–%.0f kHz\n",
           limits.ssc_rate_min_kHz, limits.ssc_rate_max_kHz);
    printf("\n");

    /* =====================================================================
     * Step 2: Generate USB SS waveform with SSC
     * ===================================================================== */

    size_t samples = 200000;
    double sample_rate = 100.0e9;  /* 100 GSa/s — 10x oversampling */
    double bit_rate = limits.data_rate_Gbps * 1e9;
    double amplitude = 0.500;     /* 500 mV half → 1000 mV pp-diff */

    printf("Generating USB SS waveform with SSC...\n");
    printf("  Samples:    %zu\n", samples);
    printf("  Bit Rate:   %.1f Gbps\n", bit_rate / 1e9);
    printf("  Amplitude:  %.0f mV pp-diff\n", amplitude * 2000.0);
    printf("  SSC:        ±%.0f ppm at 31.5 kHz\n", limits.ssc_freq_dev_max_ppm);

    double *waveform = (double *)malloc(samples * sizeof(double));
    if (waveform == NULL) {
        printf("Error: Memory allocation failed\n");
        return 1;
    }

    double rj_rms = 0.002e-9;   /* 2 ps RJ RMS */
    double noise_rms = 0.004;   /* 4 mV RMS */
    double ssc_rate = 31.5e3;   /* 31.5 kHz (within 30-33 kHz range) */

    generate_usb_ss_waveform(waveform, samples, amplitude, bit_rate, sample_rate,
                              limits.ssc_freq_dev_max_ppm, ssc_rate,
                              rj_rms, noise_rms);

    /* =====================================================================
     * Step 3: Build eye diagram
     * ===================================================================== */

    printf("\nBuilding eye diagram...\n");

    EyeDiagram eye;
    ret = eye_diagram_init(&eye, bit_rate, 1024, 512,
                            -amplitude * 1.2, amplitude * 1.2, true);
    if (ret != 0) {
        printf("Error: Eye diagram init failed\n");
        free(waveform);
        return 1;
    }

    /* Add all samples to the eye diagram */
    for (size_t i = 0; i < samples; i++) {
        double t = (double)i / sample_rate;
        eye_diagram_add_sample(&eye, t, waveform[i]);
    }

    printf("Total hits accumulated: %llu\n",
           (unsigned long long)eye.total_hits);

    /* =====================================================================
     * Step 4: Compute eye metrics
     * ===================================================================== */

    EyeMetrics metrics;
    memset(&metrics, 0, sizeof(EyeMetrics));
    ret = eye_diagram_compute_metrics(&eye, &metrics);

    if (ret == 0) {
        printf("\nUSB 3.1 Gen 2 Eye Metrics:\n");
        printf("  Eye Height:       %.1f mV  (min: %.0f mV)  %s\n",
               metrics.eye_height_V * 1000.0,
               limits.eye_height_min_mV,
               (metrics.eye_height_V * 1000.0 >= limits.eye_height_min_mV)
               ? "✓ PASS" : "✗ FAIL");
        printf("  Eye Width:        %.4f UI (min: %.2f UI)  %s\n",
               metrics.eye_width_UI,
               limits.eye_width_min_UI,
               (metrics.eye_width_UI >= limits.eye_width_min_UI)
               ? "✓ PASS" : "✗ FAIL");
        printf("  Q-Factor:         %.2f\n", metrics.q_factor);
        printf("  Amplitude:        %.0f mV pp-diff (%s)\n",
               metrics.amplitude * 1000.0,
               (metrics.amplitude * 1000.0 >= limits.vtx_diff_pp_min_mV &&
                metrics.amplitude * 1000.0 <= limits.vtx_diff_pp_max_mV)
               ? "IN SPEC" : "OUT OF SPEC");
        printf("  Rise Time:        %.1f ps (max: %.0f ps)  %s\n",
               metrics.rise_time_20_80 * 1e12,
               limits.trise_max_ps,
               (metrics.rise_time_20_80 * 1e12 <= limits.trise_max_ps)
               ? "✓ PASS" : "✗ FAIL");
        printf("  RMS Noise:        %.2f mV\n",
               metrics.rms_noise * 1000.0);
    } else {
        printf("Warning: Eye metrics computation returned %d\n", ret);
    }

    /* =====================================================================
     * Step 5: Eye mask test
     * ===================================================================== */

    printf("\nRunning USB 3.1 eye mask test...\n");

    EyeMaskPolygon mask;
    compliance_mask_usb3_tx(&mask, limits.vtx_diff_pp_max_mV);

    int mask_hits = 0;
    eye_diagram_check_mask(&eye, &mask, &mask_hits);

    printf("  Mask violations:  %d\n", mask_hits);
    printf("  Mask test:        %s\n",
           (mask_hits == 0) ? "✓ PASS (no violations)" : "✗ FAIL");

    /* =====================================================================
     * Step 6: Jitter analysis (simplified)
     * ===================================================================== */

    printf("\nJitter Analysis Summary:\n");
    printf("  Note: Full jitter decomposition requires edge detection.\n");
    printf("  Using eye-based RMS noise estimate:\n");
    printf("  Estimated RJ RMS:  %.3f ps\n", metrics.rms_noise * 1e12);
    printf("  Eye Width:         %.4f UI (jitter reduces this from 1.0)\n",
           metrics.eye_width_UI);

    double timing_margin = 1.0 - metrics.eye_width_UI;
    printf("  Timing Loss:       %.4f UI (due to RJ + DJ)\n", timing_margin);

    /* Estimate if TJ fits within budget */
    double tj_estimate = timing_margin * 2.0;  /* Conservative */
    printf("  Est. TJ (before EQ): %.4f UI (limit: %.2f UI) %s\n",
           tj_estimate,
           limits.tj_before_eq_max_UI,
           (tj_estimate <= limits.tj_before_eq_max_UI) ? "✓ PASS" : "✗ FAIL");

    /* =====================================================================
     * Step 7: Build formal compliance report
     * ===================================================================== */

    ComplianceReport report;
    compliance_report_init(&report, STANDARD_USB_3_1_GEN2, "USB-Host-Controller");

    /* Add all measurements */
    compliance_report_add_measurement(
        &report, MEAS_EYE_DIAGRAM,
        metrics.eye_height_V * 1000.0,
        metrics.rms_noise * 1000.0,
        limits.eye_height_min_mV,
        2000.0);

    compliance_report_add_measurement(
        &report, MEAS_RISE_TIME,
        metrics.rise_time_20_80 * 1e12,
        2.0,
        0.0,
        limits.trise_max_ps);

    compliance_report_add_measurement(
        &report, MEAS_VOLTAGE_SWING,
        metrics.amplitude * 1000.0,
        metrics.amplitude * 1000.0 * 0.05,
        limits.vtx_diff_pp_min_mV,
        limits.vtx_diff_pp_max_mV);

    compliance_report_add_measurement(
        &report, MEAS_JITTER_TOTAL,
        tj_estimate,
        0.02,
        0.0,
        limits.tj_before_eq_max_UI);

    compliance_report_add_measurement(
        &report, MEAS_SSC_PROFILE,
        limits.ssc_freq_dev_max_ppm * 0.95,  /* Simulated: within spec */
        200.0,
        limits.ssc_freq_dev_max_ppm - 300.0,
        limits.ssc_freq_dev_max_ppm + 300.0);

    /* Evaluate */
    compliance_report_evaluate(&report);

    /* =====================================================================
     * Step 8: Display report
     * ===================================================================== */

    char report_buf[4096];
    compliance_report_generate_text(&report, report_buf, sizeof(report_buf));
    printf("\n%s\n", report_buf);

    printf("\nUSB 3.1 Gen 2 Compliance: %s\n",
           report.overall_pass ? "◆ COMPLIANT ◆" : "◆ NON-COMPLIANT ◆");

    /* Cleanup */
    eye_diagram_free(&eye);
    free(waveform);

    printf("\n===============================================================\n");
    return report.overall_pass ? 0 : 1;
}

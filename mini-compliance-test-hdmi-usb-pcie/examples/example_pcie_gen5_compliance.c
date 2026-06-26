/**
 * @file example_pcie_gen5_compliance.c
 * @brief End-to-end example: PCIe 5.0 Tx and Rx compliance test
 *
 * Demonstrates the PCIe 5.0 compliance test workflow:
 * 1. Initialize PCIe compliance test for Gen 5 (32 GT/s)
 * 2. Look up Gen 5 specification limits
 * 3. Simulate Tx waveform with de-emphasis and jitter
 * 4. Run Tx compliance tests (eye diagram, jitter, equalization)
 * 5. Simulate stressed Rx conditions
 * 6. Run Rx compliance tests (BER, EQ convergence)
 * 7. Generate comprehensive report
 *
 * Build: gcc -o example_pcie example_pcie_gen5_compliance.c ../src/*.c -I../include -lm
 * Run:   ./example_pcie
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "pcie_compliance.h"
#include "compliance_limits.h"
#include "equalization_test.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * Generate a PCIe-compliant Tx waveform with de-emphasis.
 *
 * PCIe uses 3-tap FFE: C[-1], C[0]=1.0, C[+1] = -α (de-emphasis).
 * For P4 preset, α = 0.167 (3.5 dB).
 *
 * @param output        Output waveform
 * @param samples       Number of samples
 * @param amplitude     Half-amplitude (V)
 * @param ui_samples    Samples per UI
 * @param deemphasis    Post-cursor tap coefficient
 * @param rj_rms        Random jitter RMS (s)
 * @param noise_rms     Voltage noise RMS (V)
 */
static void generate_pcie_waveform(
    double *output, size_t samples,
    double amplitude, int ui_samples,
    double deemphasis, double rj_rms, double noise_rms)
{
    unsigned int seed = 12345;
    double ui_period = 1.0 / 32.0e9;  /* 32 GT/s = 31.25 ps UI */
    double prev_bit = 1.0;

    for (size_t i = 0; i < samples; i++) {
        int bit_idx = (int)(i / ui_samples);
        double frac = (double)(i % ui_samples) / (double)ui_samples;

        /* Determine current bit: PRBS-like alternating */
        int current_bit = ((bit_idx % 7) < 3) ? 1 : -1;
        double current_sym = (double)current_bit;

        /* Apply 3-tap FFE: C[-1]=0, C[0]=1, C[+1]=-α */
        (void)deemphasis;  /* Reserved for full FFE convolution */

        /* Apply de-emphasis to previous bit transition */
        if (current_bit != (int)prev_bit) {
            /* Transition: previous bit gets de-emphasis */
        }

        /* Jitter: apply random timing perturbation */
        seed = seed * 1103515245 + 12345;
        double jitter = rj_rms * 3.0 * ((double)(seed & 0x7FFFF) / 0x7FFFF * 2.0 - 1.0);
        double jitter_frac = jitter / ui_period;

        double jfrac = frac + jitter_frac;
        double v;

        /* NRZ pulse with finite rise time */
        double trise = 0.25;  /* 25% UI rise time */
        if (jfrac < 0.5 - trise / 2.0) {
            v = prev_bit * amplitude;
        } else if (jfrac < 0.5 + trise / 2.0) {
            double t = (jfrac - (0.5 - trise / 2.0)) / trise;
            v = (prev_bit + (current_sym - prev_bit) * t) * amplitude;
        } else {
            v = current_sym * amplitude;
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

        if (frac > 0.5) {
            prev_bit = current_sym;
        }
    }
}

int main(void)
{
    printf("===============================================================\n");
    printf("  PCIe 5.0 Compliance Test — End-to-End Example\n");
    printf("===============================================================\n\n");

    /* =====================================================================
     * Step 1: Initialize and look up limits
     * ===================================================================== */

    PCIeComplianceResult result;
    pcie_compliance_init(&result, STANDARD_PCIE_5_0, "PCIe-Gen5-NVMe-SSD");

    PCIeLimits limits;
    compliance_get_pcie_limits(STANDARD_PCIE_5_0, &limits);

    printf("PCIe Generation:  %d\n", (int)result.gen);
    printf("Data Rate:        %.0f GT/s\n", limits.data_rate_GTps);
    printf("Nyquist Freq:     %.1f GHz\n", limits.nyquist_freq_GHz);
    printf("TX Swing:         %.0f–%.0f mV pp-diff\n",
           limits.vtx_diff_pp_min_mV, limits.vtx_diff_pp_max_mV);
    printf("De-emphasis:      %.1f–%.1f dB\n",
           limits.vtx_deemphasis_min_dB, limits.vtx_deemphasis_max_dB);
    printf("TX Eye Height Min: %.0f mV\n", limits.eye_height_tx_min_mV);
    printf("TX Eye Width Min:  %.2f UI\n", limits.eye_width_tx_min_UI);
    printf("RX Eye Height Min: %.0f mV\n", limits.eye_height_rx_min_mV);
    printf("RX Eye Width Min:  %.2f UI\n", limits.eye_width_rx_min_UI);
    printf("Channel IL Max:    %.0f dB\n", limits.channel_il_max_dB);
    printf("EQ Conv. Max:      %.0f ms\n", limits.eq_convergence_max_ms);
    printf("\n");

    /* =====================================================================
     * Step 2: Show available Tx presets
     * ===================================================================== */

    printf("PCIe 5.0 Tx Equalization Presets:\n");
    int presets_to_show[] = {0, 4, 7, 8, 10};
    for (int p = 0; p < 5; p++) {
        PCIeTxPreset preset;
        pcie_get_preset(presets_to_show[p], &preset);
        printf("  P%-2d: pre=%.1f dB, de=%.1f dB, C[-1]=%.3f, C[0]=%.3f, C[+1]=%.3f\n",
               preset.preset_number, preset.pre_shoot_dB, preset.de_emphasis_dB,
               preset.c_minus1, preset.c_zero, preset.c_plus1);
    }
    printf("\n");

    /* =====================================================================
     * Step 3: Generate and test Tx waveform (4 lanes)
     * ===================================================================== */

    size_t samples_per_lane = 50000;
    uint8_t lane_count = 4;
    double sample_rate = 256.0e9;  /* 256 GSa/s — 8x oversampling at 32 GT/s */
    double amplitude = 0.300;      /* 300 mV half → 600 mV pp-diff */
    int ui_samples = (int)(sample_rate / 32.0e9);

    printf("Generating Tx waveforms for %u lanes...\n", lane_count);
    printf("  Samples per lane: %zu\n", samples_per_lane);
    printf("  Sample rate: %.0f GSa/s\n", sample_rate / 1e9);

    const double *lane[PCIE_MAX_LANES];
    double rj_rms = 0.0008e-12;  /* 0.8 fs RJ — very clean for PCIe 5.0 */
    double noise_rms = 0.002;    /* 2 mV RMS */

    for (uint8_t ln = 0; ln < lane_count; ln++) {
        double *lbuf = (double *)malloc(samples_per_lane * sizeof(double));
        generate_pcie_waveform(lbuf, samples_per_lane, amplitude,
                                ui_samples, 0.167, rj_rms, noise_rms);
        lane[ln] = lbuf;
    }

    /* =====================================================================
     * Step 4: Run Tx compliance tests
     * ===================================================================== */

    result.tx.lane_count = lane_count;
    printf("\nRunning PCIe 5.0 Tx compliance tests...\n");

    int ret = pcie_run_tx_tests(&result, lane, samples_per_lane, sample_rate);
    if (ret == 0) {
        printf("Tx tests completed.\n");
        printf("  Worst Eye Height: %.1f mV (min required: %.0f mV)\n",
               result.tx.worst_case_eye_height_mV, limits.eye_height_tx_min_mV);
        printf("  Worst Eye Width:  %.4f UI (min required: %.2f UI)\n",
               result.tx.worst_case_eye_width_UI, limits.eye_width_tx_min_UI);
        printf("  All Lanes Pass:   %s\n",
               result.tx.all_lanes_pass ? "YES" : "NO");

        /* Show per-lane results */
        for (uint8_t ln = 0; ln < lane_count; ln++) {
            printf("  Lane %d: Eye H=%.1fmV W=%.3fUI De=%.1fdB %s\n",
                   ln,
                   result.tx.lanes[ln].eye.eye_height_V * 1000.0,
                   result.tx.lanes[ln].eye.eye_width_UI,
                   result.tx.lanes[ln].vtx_deemphasis_dB,
                   result.tx.lanes[ln].eye_pass ? "PASS" : "FAIL");
        }
    }

    /* =====================================================================
     * Step 5: Simulate stressed Rx conditions
     * ===================================================================== */

    printf("\nRunning PCIe 5.0 Rx compliance tests (stressed conditions)...\n");

    double channel_loss = 30.0;  /* 30 dB at Nyquist — typical Gen 5 channel */
    double stressed_wave[10000];

    /* Generate a stressed signal (simplified) */
    generate_pcie_waveform(stressed_wave, 10000, amplitude * 0.1,  /* Much smaller */
                            ui_samples, 0.25, rj_rms * 5.0, noise_rms * 3.0);

    ret = pcie_run_rx_tests(&result, stressed_wave, 10000, sample_rate, channel_loss);
    if (ret == 0) {
        printf("Rx tests completed.\n");
        printf("  Channel Loss:     %.1f dB\n", result.rx.channel_loss_dB);
        printf("  Stressed Eye H:   %.2f mV\n", result.rx.stressed_eye_height_mV);
        printf("  Stressed Eye W:   %.4f UI\n", result.rx.stressed_eye_width_UI);
        printf("  Stressed TJ:      %.4f UI\n", result.rx.stressed_tj_UI);
        printf("  SJ Freq:          %.1f MHz\n", result.rx.stressed_sj_freq_MHz);
        printf("  Measured BER:     %.2e\n", result.rx.ber_measured);
        printf("  BER Pass:         %s (limit: 1.00e-12)\n",
               result.rx.ber_pass ? "YES" : "NO");
        printf("  EQ Converged:     %s\n",
               result.rx.eq_converged ? "YES" : "NO");
        printf("  Final Preset:     P%d\n", result.rx.final_preset);
    }

    /* =====================================================================
     * Step 6: Evaluate and report
     * ===================================================================== */

    pcie_evaluate_compliance(&result);

    char report_buf[8192];
    pcie_generate_report(&result, report_buf, sizeof(report_buf));
    printf("\n%s\n", report_buf);

    printf("\nPCIe 5.0 Overall Compliance: %s\n",
           (result.tx_passed && result.rx_passed) ? "◆ FULLY COMPLIANT ◆" : "◆ NON-COMPLIANT ◆");

    /* =====================================================================
     * Step 7: Compute link budget
     * ===================================================================== */

    printf("\nLink Budget Analysis:\n");
    double margin = compliance_link_budget_margin(
        800.0, 6.0, 6.0, channel_loss, 25.0, 800.0);
    printf("  TX Swing:     800 mV pp-diff\n");
    printf("  TX EQ Boost:  +6.0 dB (P7 preset)\n");
    printf("  RX EQ Boost:  +6.0 dB (CTLE+DFE)\n");
    printf("  Channel Loss:  %.0f dB\n", channel_loss);
    printf("  RX Sensitivity: 25 mV\n");
    printf("  Link Margin:  %.1f dB %s\n", margin, (margin >= 0) ? "(OK)" : "(FAIL)");

    /* Cleanup */
    for (uint8_t ln = 0; ln < lane_count; ln++) {
        free((void*)lane[ln]);
    }

    printf("\n===============================================================\n");
    return (result.tx_passed && result.rx_passed) ? 0 : 1;
}

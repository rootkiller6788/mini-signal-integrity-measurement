/**
 * @file ex_compliance.c
 * @brief Example: Run compliance tests against industry standards
 *
 * Demonstrates running a full compliance test suite for a differential
 * pair against multiple standards (PCIe Gen5, USB 3.2 Gen2, HDMI 2.1).
 */

#include "dp_skew_defs.h"
#include "dp_skew_compliance.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>

int main(void)
{
    printf("=============================================================\n");
    printf("  Differential Pair Compliance Testing Example\n");
    printf("=============================================================\n\n");

    /* Simulate a measured differential pair:
     * - 2.8 ps intra-pair skew (measured by TDR)
     * - 95 ohm differential impedance
     * - 28 dB insertion loss at Nyquist (16 GHz for 32 GT/s)
     * - -12 dB return loss
     * - -30 dB mode conversion
     */

    dp_skew_result_t skew_result;
    memset(&skew_result, 0, sizeof(skew_result));
    skew_result.skew_ps = 2.8;
    skew_result.skew_type = DP_SKEW_INTRA_PAIR;
    skew_result.measurement_method = "TDR edge alignment";
    skew_result.velocity_factor = DP_VEL_FR4;

    /* Build simulated S-parameter data */
    dp_sparam_4port_t sp_data[10];
    double freqs[10];
    for (int i = 0; i < 10; i++) {
        freqs[i] = 2.0 + i * 2.0; /* 2 to 20 GHz */
        double il = -3.0 - 2.5 * sqrt(freqs[i]); /* Model: skin effect loss */
        double il_linear = pow(10.0, il / 20.0);
        double phase = -2.0 * M_PI * freqs[i] * 0.05; /* 50 ps delay */

        sp_data[i].s_dd = il_linear * (cos(phase) + I * sin(phase));
        sp_data[i].s_cc = 0.0;
        sp_data[i].s_cd = 0.02; /* -34 dB mode conversion */
        sp_data[i].s_dc = 0.02;
    }

    dp_sparam_matrix_t sparam;
    sparam.data = sp_data;
    sparam.freq_ghz = freqs;
    sparam.num_freq_points = 10;
    sparam.f_start_ghz = 2.0;
    sparam.f_stop_ghz = 20.0;
    sparam.z0_diff = 100.0;
    sparam.z0_comm = 25.0;
    sparam.cable_delay_ps = 0.0;
    sparam.is_deembedded = true;

    /* Test against multiple standards */
    dp_compliance_std_t standards[] = {
        DP_COMPL_PCIE_GEN5,
        DP_COMPL_PCIE_GEN4,
        DP_COMPL_PCIE_GEN3,
        DP_COMPL_USB32_GEN2,
        DP_COMPL_USB32_GEN1,
        DP_COMPL_10GBE_KR,
        DP_COMPL_DDR5
    };
    const char *std_labels[] = {
        "PCIe Gen5 (32 GT/s)",
        "PCIe Gen4 (16 GT/s)",
        "PCIe Gen3 (8 GT/s)",
        "USB 3.2 Gen2 (10 Gbps)",
        "USB 3.2 Gen1 (5 Gbps)",
        "10GBASE-KR",
        "DDR5 Differential Clock"
    };
    int n_standards = 7;

    printf("Test Configuration:\n");
    printf("  Intra-pair skew:    %.1f ps\n", skew_result.skew_ps);
    printf("  Diff impedance:     ~95 ohm\n");
    printf("  Insertion loss:     ~28 dB at 16 GHz\n");
    printf("  Return loss:        ~-12 dB\n");
    printf("  Mode conversion:    ~-34 dB\n\n");

    printf("Compliance Results:\n");
    printf("  %-30s %-6s %-6s %-6s %-6s %-6s %-8s\n",
           "Standard", "Skew", "Zdiff", "IL", "RL", "ModeC", "Verdict");

    for (int s = 0; s < n_standards; s++) {
        dp_compliance_report_t report;
        int ret = dp_compliance_run(standards[s], &skew_result,
                                     &sparam, NULL, &report);
        if (ret == 0) {
            printf("  %-30s %-6s %-6s %-6s %-6s %-6s %-8s\n",
                   std_labels[s],
                   report.skew_pass ? "PASS" : "FAIL",
                   report.impedance_pass ? "PASS" : "FAIL",
                   report.loss_pass ? "PASS" : "FAIL",
                   report.return_loss_pass ? "PASS" : "FAIL",
                   report.mode_conv_pass ? "PASS" : "FAIL",
                   report.overall_pass ? "PASS ?" : "FAIL ?");
        }
    }

    /* Detailed report for one standard */
    printf("\n");
    printf("=== Detailed Compliance Report ===\n");
    dp_compliance_report_t detail_report;
    dp_compliance_run(DP_COMPL_PCIE_GEN5, &skew_result, &sparam,
                       NULL, &detail_report);

    char report_buffer[4096];
    dp_compliance_format_report(&detail_report, report_buffer,
                                 sizeof(report_buffer));
    printf("%s", report_buffer);

    /* PCIe jitter budget */
    printf("\n=== PCIe Gen5 Jitter Budget Analysis ===\n");
    char budget_buf[1024];
    dp_compliance_pcie_jitter_budget(2.8, budget_buf);
    printf("%s", budget_buf);

    /* USB 3.2 link margin */
    printf("\n=== USB 3.2 Gen2 Link Margin ===\n");
    double margin;
    if (dp_compliance_usb32_link_margin(20.0, -12.0, 2.8, &margin) == 0) {
        printf("  Link margin: %.1f dB\n", margin);
        printf("  Verdict: %s\n", margin > 3.0 ? "PASS (healthy margin)"
                                             : "FAIL/MARGINAL");
    }

    /* Serpentine design for skew compensation */
    printf("\n=== Serpentine Design for Skew Compensation ===\n");
    dp_serpentine_t serpentine;
    if (dp_compliance_design_serpentine(2.8, DP_VEL_FR4, &serpentine) == 0) {
        printf("  Target delay:    %.2f ps\n", serpentine.target_delay_ps);
        printf("  Total length:    %.2f mm\n", serpentine.total_length_mm);
        printf("  Segments:        %d\n", serpentine.num_segments);
        printf("  Added delay:     %.2f ps\n", serpentine.added_delay_ps);
        printf("  Insertion loss:  %.3f dB\n", serpentine.insertion_loss_db);
        printf("  Impedance ?:     %.1f%%\n", serpentine.impedance_perturbation_pct);
    }

    /* DDR5 timing margin */
    printf("\n=== DDR5 Clock Timing Margin ===\n");
    double timing_margin;
    if (dp_compliance_ddr5_timing_margin(4200.0, 1.5, 5.0, &timing_margin) == 0) {
        printf("  DDR5-8400 (4200 MHz clock)\n");
        printf("  Timing margin: %.1f ps\n", timing_margin);
        printf("  Verdict: %s\n", timing_margin > 10.0 ? "PASS" : "FAIL/MARGINAL");
    }

    printf("\n=============================================================\n");
    printf("  Example complete.\n");
    printf("=============================================================\n");
    return 0;
}

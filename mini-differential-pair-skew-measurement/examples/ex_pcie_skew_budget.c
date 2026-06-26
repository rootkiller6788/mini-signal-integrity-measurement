/**
 * @file ex_pcie_skew_budget.c
 * @brief Example: PCIe Gen5 skew budget and serpentine optimization
 *
 * Computes the full skew budget for a PCIe Gen5 link and determines
 * whether a serpentine delay structure is needed. Demonstrates
 * coupling between channel topology, manufacturing tolerances,
 * and compliance margins.
 *
 * Application: Pre-layout simulation for PCIe add-in card (AIC) design,
 * determining if glass-weave skew mitigation is needed.
 */

#include "dp_skew_defs.h"
#include "dp_skew_compliance.h"
#include "dp_skew_tdr.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>

int main(void)
{
    printf("=============================================================\n");
    printf("  PCIe Gen5 Add-in Card Skew Budget Analysis\n");
    printf("=============================================================\n\n");

    /* Board stackup parameters (typical PCIe AIC) */
    double trace_length = 150.0;       /* 150 mm from edge finger to CPU */
    double trace_width = 0.12;         /* 0.12 mm trace width */
    double trace_spacing = 0.15;       /* 0.15 mm intra-pair spacing */
    double dk = 3.65;                  /* ?r for low-loss PCB material */
    double df = 0.005;                 /* tan ? for low-loss material */
    double glass_weave_dk_var = 0.08;  /* ?r variation from glass weave */

    printf("PCB Stackup Parameters:\n");
    printf("  Trace length:         %.1f mm\n", trace_length);
    printf("  Trace width:          %.2f mm\n", trace_width);
    printf("  Intra-pair spacing:   %.2f mm\n", trace_spacing);
    printf("  Dielectric constant:  %.2f\n", dk);
    printf("  Loss tangent:         %.4f\n", df);
    printf("  Glass weave ??r:     %.3f\n\n", glass_weave_dk_var);

    /* Compute dielectric skew from glass weave effect */
    double dielectric_skew = dp_tdr_dielectric_skew(trace_length, dk,
                                                      glass_weave_dk_var);
    printf("Skew Sources:\n");
    printf("  Glass weave (dielectric):  %.3f ps\n", dielectric_skew);

    /* Connector skew */
    double connector_skew = 1.0;  /* Typical PCIe connector skew */
    printf("  Connector mismatch:        %.1f ps\n", connector_skew);

    /* Manufacturing tolerance skew */
    double mfg_tolerance_mm = 0.02; /* ?20 ?m etch tolerance */
    double velocity_factor = 0.48;   /* Approximate for this material */
    double mfg_skew = (mfg_tolerance_mm * 1e-3)
                    / (DP_C_LIGHT * velocity_factor) * 1e12 * 2.0;
    printf("  Manufacturing tolerance:   %.3f ps (?%.0f ?m)\n",
           mfg_skew, mfg_tolerance_mm * 1000);

    /* Total uncorrelated skew (RSS combination) */
    double total_skew_rss = sqrt(dielectric_skew * dielectric_skew
                                 + connector_skew * connector_skew
                                 + mfg_skew * mfg_skew);
    printf("  Total (RSS):               %.3f ps\n\n", total_skew_rss);

    /* Check against PCIe Gen5 limit */
    double pcie5_limit;
    dp_compliance_get_skew_limit(DP_COMPL_PCIE_GEN5, &pcie5_limit);

    printf("PCIe Gen5 Skew Limit: %.1f ps\n", pcie5_limit);
    printf("Measured total skew:  %.3f ps\n", total_skew_rss);
    printf("Remaining margin:     %.3f ps\n", pcie5_limit - total_skew_rss);

    if (total_skew_rss > pcie5_limit) {
        printf("VERDICT: EXCEEDS LIMIT ? Serpentine delay matching required.\n\n");

        /* Design serpentine to compensate */
        double excess_skew = total_skew_rss - pcie5_limit;
        dp_serpentine_t serpentine;
        dp_compliance_design_serpentine(excess_skew, velocity_factor,
                                         &serpentine);

        printf("Serpentine Compensation Design:\n");
        printf("  Excess skew to compensate: %.3f ps\n", excess_skew);
        printf("  Coupled length to add:   %.2f mm\n",
               serpentine.total_length_mm);
        printf("  Number of folds:         %d\n", serpentine.num_segments);
        printf("  Segment length:          %.1f mm\n",
               serpentine.segment_length_mm);
        printf("  Segment spacing:         %.1f mm\n",
               serpentine.segment_spacing_mm);
        printf("  Corner radius:           %.2f mm\n",
               serpentine.corner_radius_mm);
        printf("  Added delay:             %.3f ps\n",
               serpentine.added_delay_ps);
        printf("  Added insertion loss:    %.4f dB\n",
               serpentine.insertion_loss_db);
        printf("  Impedance perturbation:  %.1f%%\n",
               serpentine.impedance_perturbation_pct);
        printf("  Physical footprint:      %.1f ? %.1f mm\n",
               serpentine.total_length_mm / serpentine.num_segments,
               serpentine.num_segments * serpentine.segment_spacing_mm);

        /* Check that serpentine loss doesn't eat into the IL budget */
        dp_compliance_report_t report;
        dp_skew_result_t skew_res;
        memset(&skew_res, 0, sizeof(skew_res));
        skew_res.skew_ps = total_skew_rss;

        dp_compliance_run(DP_COMPL_PCIE_GEN5, &skew_res, NULL, NULL, &report);
        char buf[4096];
        dp_compliance_format_report(&report, buf, sizeof(buf));
        printf("\n%s\n", buf);

    } else {
        printf("VERDICT: WITHIN LIMIT ? No serpentine needed.\n");
    }

    /* Compute timing margin with DDR5-style budget */
    printf("\nTiming Budget Comparison (various standards):\n");
    printf("  %-20s %-15s %-15s %-15s\n",
           "Standard", "Skew Limit", "Measured", "Margin");

    double margins[][2] = {
        {DP_SKEW_PCIE_GEN5_MAX, 0},
        {DP_SKEW_PCIE_GEN4_MAX, 0},
        {DP_SKEW_PCIE_GEN3_MAX, 0},
        {DP_SKEW_USB3_1_MAX,    0},
        {DP_SKEW_HDMI_2_1_MAX,  0},
        {DP_SKEW_10GBE_MAX,     0},
        {DP_SKEW_DDR5_CLK_MAX,  0}
    };
    const char *mnames[] = {
        "PCIe Gen5", "PCIe Gen4", "PCIe Gen3",
        "USB 3.1", "HDMI 2.1", "10GbE", "DDR5 Clock"
    };
    for (int i = 0; i < 7; i++) {
        double limit = margins[i][0];
        double margin_ps = limit - total_skew_rss;
        const char *verdict = margin_ps > 0 ? "PASS" : "FAIL";
        printf("  %-20s %-15.1f %-15.3f %-15s\n",
               mnames[i], limit, total_skew_rss, verdict);
    }

    printf("\n=============================================================\n");
    printf("  Example complete.\n");
    printf("=============================================================\n");
    return 0;
}

/**
 * @file ex_tdr_skew.c
 * @brief Example: Measure intra-pair skew using TDR
 *
 * This example demonstrates the complete TDR-based skew measurement workflow:
 * 1. Generate synthetic TDR step waveforms for P and N legs
 * 2. Simulate TDR reflections from a differential pair with known skew
 * 3. Measure the intra-pair skew
 * 4. Convert skew to equivalent length mismatch for PCB re-layout
 *
 * Application: TDR test for USB, PCIe, HDMI differential pair compliance.
 */

#include "dp_skew_defs.h"
#include "dp_skew_tdr.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

int main(void)
{
    printf("=============================================================\n");
    printf("  TDR-Based Intra-Pair Skew Measurement Example\n");
    printf("=============================================================\n\n");

    /* Configuration */
    double tdr_rise_time = 35.0;     /* 35 ps TDR step (typical for 20 GHz TDR) */
    double t_step = 0.5;             /* 0.5 ps sampling interval */
    double z0 = 50.0;                /* 50 ohm system impedance */
    double velocity_factor = DP_VEL_FR4; /* FR-4 microstrip */
    double t_window = 2000.0;        /* 2 ns time window */
    size_t n_pts = (size_t)(t_window / t_step);

    printf("TDR Configuration:\n");
    printf("  Rise time:       %.1f ps\n", tdr_rise_time);
    printf("  Sample interval: %.1f ps\n", t_step);
    printf("  Time window:     %.0f ps\n", t_window);
    printf("  Number of points: %zu\n", n_pts);
    printf("  System impedance: %.0f ohm\n", z0);
    printf("  Velocity factor:  %.2f (FR-4)\n\n", velocity_factor);

    /* Allocate waveforms */
    dp_waveform_point_t *incident = malloc(n_pts * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *reflected_p = malloc(n_pts * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *reflected_n = malloc(n_pts * sizeof(dp_waveform_point_t));
    assert(incident && reflected_p && reflected_n);

    /* Generate TDR step */
    dp_tdr_generate_step(incident, n_pts, 0.0, t_step,
                          1.0, tdr_rise_time, 200.0);

    /* Simulate differential pair:
     * P leg: 50? line, 200 ps delay, open at end
     * N leg: 50? line, 205 ps delay, open at end
     * ? 5 ps intra-pair skew
     */
    double known_skew = 5.0; /* ps */

    dp_tdr_simulate_reflection(incident, n_pts, z0, 1e9,
                                200.0, 0.98, reflected_p, 3);

    dp_tdr_simulate_reflection(incident, n_pts, z0, 1e9,
                                200.0 + known_skew, 0.98, reflected_n, 3);

    printf("Simulated differential pair:\n");
    printf("  P leg delay: 200.0 ps\n");
    printf("  N leg delay: %.1f ps\n", 200.0 + known_skew);
    printf("  Known skew:  %.1f ps\n\n", known_skew);

    /* Measure skew */
    dp_skew_result_t result;
    int ret = dp_tdr_measure_intra_pair_skew(reflected_p, reflected_n,
                                              n_pts, 0.5, 1, &result);

    if (ret == 0) {
        printf("Measurement Results:\n");
        printf("  Measured skew:       %8.3f ps\n", result.skew_ps);
        printf("  Skew as %% of UI:     %8.3f %% (at 10 Gbps ref)\n",
               result.skew_percent_ui);
        printf("  Length mismatch:     %8.4f mm\n", result.skew_delay_mm);
        printf("  95%% confidence:      ?%7.4f ps\n", result.confidence_95pct);
        printf("  Method:              %s\n", result.measurement_method);

        /* Length conversion for various PCB materials */
        printf("\n  Equivalent length mismatch by material:\n");
        printf("    FR-4 microstrip:   %.4f mm\n",
               dp_tdr_skew_to_length_mismatch(fabs(result.skew_ps), DP_VEL_FR4));
        printf("    FR-4 stripline:    %.4f mm\n",
               dp_tdr_skew_to_length_mismatch(fabs(result.skew_ps), DP_VEL_FR4_STRIPLINE));
        printf("    Teflon (PTFE):     %.4f mm\n",
               dp_tdr_skew_to_length_mismatch(fabs(result.skew_ps), DP_VEL_TEFLON));
        printf("    Rogers 4350B:      %.4f mm\n",
               dp_tdr_skew_to_length_mismatch(fabs(result.skew_ps), DP_VEL_ROGERS_4350));

        /* Skew tolerance check against various standards */
        printf("\n  Compliance check against standards:\n");
        double standards[][2] = {
            {DP_SKEW_PCIE_GEN5_MAX, 0},
            {DP_SKEW_PCIE_GEN4_MAX, 0},
            {DP_SKEW_PCIE_GEN3_MAX, 0},
            {DP_SKEW_USB3_1_MAX,    0},
            {DP_SKEW_10GBE_MAX,     0},
            {DP_SKEW_HDMI_2_1_MAX,  0},
            {DP_SKEW_DDR5_CLK_MAX,  0}
        };
        const char *std_names[] = {
            "PCIe Gen5", "PCIe Gen4", "PCIe Gen3",
            "USB 3.1", "10GbE KR", "HDMI 2.1", "DDR5 Clock"
        };
        for (int i = 0; i < 7; i++) {
            double limit = standards[i][0];
            const char *status = (fabs(result.skew_ps) <= limit) ? "PASS" : "FAIL";
            printf("    %-12s: limit=%.1f ps, measured=%.1f ps ? [%s]\n",
                   std_names[i], limit, fabs(result.skew_ps), status);
        }
    } else {
        printf("  ERROR: Skew measurement failed.\n");
    }

    /* Also demonstrate dielectric skew */
    printf("\nDielectric Skew Analysis (Fiber-Weave Effect):\n");
    double trace_length = 100.0; /* mm */
    double er_nom = 4.2;
    double er_var = 0.15; /* ?r variation due to glass weave */
    double diel_skew = dp_tdr_dielectric_skew(trace_length, er_nom, er_var);
    printf("  Trace length:       %.1f mm\n", trace_length);
    printf("  Nominal ?r:         %.2f\n", er_nom);
    printf("  ?r variation:       %.2f\n", er_var);
    printf("  Estimated skew:     %.3f ps\n", diel_skew);
    printf("  Equivalent length:  %.4f mm\n",
           dp_tdr_skew_to_length_mismatch(diel_skew, velocity_factor));

    /* Cleanup */
    free(incident);
    free(reflected_p);
    free(reflected_n);

    printf("\n=============================================================\n");
    printf("  Example complete.\n");
    printf("=============================================================\n");
    return 0;
}

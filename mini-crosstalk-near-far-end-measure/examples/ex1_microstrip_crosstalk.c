/*
 * ex1_microstrip_crosstalk.c - Microstrip Coupled Line Simulation
 *
 * L6 canonical example: Simulates NEXT and FEXT for edge-coupled
 * microstrip lines and generates a frequency sweep.
 *
 * Build: gcc -I../include ex1_microstrip_crosstalk.c ../src/coupled_tline.c
 *            ../src/crosstalk_measure.c -lm -o ex1_microstrip_crosstalk
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "coupled_tline.h"
#include "crosstalk_measure.h"

int main(void)
{
    microstrip_geometry_t geom;
    pul_parameters_t pul;
    crosstalk_sweep_t sweep;
    coupling_coefficients_t coeffs;
    mode_impedances_t modes;
    uint32_t i;

    printf("=== Example 1: Microstrip Coupled Line Crosstalk ===\n\n");

    /* FR-4 microstrip geometry */
    geom.trace_width_m      = 150e-6;   /* 6 mil trace */
    geom.trace_spacing_m    = 150e-6;   /* 6 mil spacing */
    geom.trace_thickness_m  = 35e-6;    /* 1 oz copper */
    geom.substrate_height_m = 200e-6;   /* 8 mil dielectric */
    geom.epsilon_r          = 4.3;      /* FR-4 */
    geom.loss_tangent       = 0.02;
    geom.coupling_length_m  = 0.1;      /* 10 cm */

    printf("Geometry:\n");
    printf("  Trace width:     %.0f um\n", geom.trace_width_m * 1e6);
    printf("  Trace spacing:   %.0f um\n", geom.trace_spacing_m * 1e6);
    printf("  Substrate height: %.0f um\n", geom.substrate_height_m * 1e6);
    printf("  Epsilon_r:       %.1f\n", geom.epsilon_r);
    printf("  Coupling length: %.1f cm\n", geom.coupling_length_m * 100.0);

    /* Compute PUL parameters */
    if (compute_microstrip_pul(&geom, &pul) != 0) {
        printf("ERROR: Failed to compute PUL parameters\n");
        return 1;
    }

    printf("\nPer-Unit-Length Parameters:\n");
    printf("  L_self:   %.1f nH/m\n", pul.L.l_self * 1e9);
    printf("  L_mutual: %.1f nH/m\n", pul.L.l_mutual * 1e9);
    printf("  C_self:   %.1f pF/m\n", pul.C.c_self * 1e12);
    printf("  C_mutual: %.1f pF/m\n", pul.C.c_mutual * 1e12);

    /* Coupling coefficients */
    compute_coupling_coefficients(&pul, &coeffs);
    printf("\nCoupling Coefficients:\n");
    printf("  k_capacitive: %.4f\n", coeffs.k_capacitive);
    printf("  k_inductive:  %.4f\n", coeffs.k_inductive);

    /* Mode impedances */
    if (compute_mode_impedances(&pul, &modes) == 0) {
        printf("\nMode Impedances:\n");
        printf("  Z_even: %.1f ohm\n", modes.z_even);
        printf("  Z_odd:  %.1f ohm\n", modes.z_odd);
        printf("  vp_even: %.2e m/s\n", modes.vp_even);
        printf("  vp_odd:  %.2e m/s\n", modes.vp_odd);
        printf("  vp ratio: %.4f\n", compute_velocity_mismatch(&modes));
    }

    /* Frequency sweep */
    printf("\nFrequency Sweep (NEXT / FEXT):\n");
    printf("  %-12s  %-10s  %-10s  %-10s\n",
           "Freq [GHz]", "NEXT [dB]", "FEXT [dB]", "IL [dB]");

    if (simulate_crosstalk_sweep(&pul, 100e6, 10e9, 21, 50.0, &sweep) == 0) {
        /* Print every 5th point */
        for (i = 0; i < sweep.num_points; i += 5) {
            printf("  %10.3f  %10.2f  %10.2f  %10.2f\n",
                   sweep.points[i].frequency_hz / 1e9,
                   sweep.points[i].next_db,
                   sweep.points[i].fext_db,
                   sweep.points[i].insertion_loss_db);
        }
        free(sweep.points);
    }

    printf("\n=== End of Example 1 ===\n");
    return 0;
}

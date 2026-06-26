/**
 * example_pcb_trace.c - PCB Trace TDR Impedance Measurement
 * L6 Canonical Problem: impedance profile of a fabricated PCB trace.
 * Demonstrates microstrip trace characterization per IPC-TM-650.
 * Reference: Toyota, ISO, Tesla supplier quality requirements.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "tdr_core.h"
#include "tdr_impedance_profile.h"

static void gen_wf(double *wf, size_t n, double vs, double z0, double vf, double dt)
{
    double c = 0.299792458;
    for (size_t i = 0; i < n; i++) {
        double d = vf * c * (i * dt) / 2.0;
        double z = 50;
        if (d >= 20 && d < 30) z = 60;
        else if (d >= 40 && d < 50) z = 40;
        else if (d >= 60 && d < 70) z = 35;
        else if (d >= 80) z = 10000;
        wf[i] = vs * (1.0 + (z - z0)/(z + z0));
    }
}

int main(void)
{
    printf("=== PCB Trace TDR Impedance Measurement ===\n\n");
    TDR_Params p; tdr_params_init(&p);
    p.step_amplitude_v = 0.2;
    p.reference_impedance = 50;
    p.velocity_factor = tdr_velocity_factor_from_epsr(4.0);
    p.sample_interval_ps = 1.0;
    p.num_samples = 1024;

    TDR_Result *r = tdr_result_alloc(&p);
    double *wf = (double*)calloc(p.num_samples, sizeof(double));
    if (!r || !wf) { printf("Alloc failed\n"); return 1; }

    gen_wf(wf, p.num_samples, p.step_amplitude_v,
           p.reference_impedance, p.velocity_factor, p.sample_interval_ps);

    int n = tdr_profile_direct_method(r, wf);
    printf("Processed %d points, total distance: %.2f mm\n",
           n, r->total_distance_mm);
    printf("Z_min=%.1f Z_max=%.1f Z_mean=%.1f Z_std=%.2f\n",
           r->z_min_ohm, r->z_max_ohm, r->z_mean_ohm, r->z_stddev_ohm);

    int nd = tdr_detect_discontinuities(r, 10, 5);
    printf("\nDetected %d discontinuities:\n", nd);
    for (int i = 0; i < nd && i < 10; i++) {
        const char *tp = "Step";
        if (r->discontinuities[i].type == TDR_DISC_SHUNT_CAPACITIVE) tp = "Shunt C";
        if (r->discontinuities[i].type == TDR_DISC_OPEN_CIRCUIT) tp = "Open";
        printf("  [%d] %.1fmm: %s, %.1f -> %.1f Ohm\n", i,
               r->discontinuities[i].distance_mm, tp,
               r->discontinuities[i].z_before_ohm,
               r->discontinuities[i].z_after_ohm);
    }

    printf("\nProfile (first 15 points):\n");
    printf("%8s  %8s  %8s\n", "Dist(mm)", "Z(Ohm)", "Gamma");
    for (int i = 0; i < 15; i++)
        printf("%8.2f  %8.2f  %+8.4f\n",
               r->samples[i].distance_mm, r->samples[i].impedance,
               r->samples[i].reflection_coefficient);

    free(wf); tdr_result_free(r);
    printf("\n=== PCB trace impedance measurement complete ===\n");
    return 0;
}

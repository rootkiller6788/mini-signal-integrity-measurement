/**
 * example_connector.c - RF Connector Characterization using TDR
 * L6 Canonical Problem: characterizing SMA/BNC connector impedance,
 * parasitic C/L, and return loss at high frequency.
 * Per IEC 61169, NASA, SpaceX standards for RF connectors.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "tdr_core.h"
#include "tdr_impedance_profile.h"

static void sim_con(double *wf, size_t n, double vs, double z0, double vf, double dt)
{
    double c = 0.299792458;
    for (size_t i = 0; i < n; i++) {
        double d = vf * c * (i * dt) / 2.0;
        double z = z0;
        if (d >= 5 && d < 8) z = 45;
        else if (d >= 8 && d < 15) z = 55;
        else if (d >= 15 && d < 25) z = 52;
        else if (d >= 25 && d < 35) z = 48;
        wf[i] = vs * (1.0 + (z - z0)/(z + z0));
    }
}

int main(void)
{
    printf("=== RF Connector TDR Characterization ===\n\n");

    TDR_Params p; tdr_params_init(&p);
    p.step_amplitude_v = 0.2; p.reference_impedance = 50;
    p.velocity_factor = tdr_velocity_factor_from_epsr(2.1);
    p.sample_interval_ps = 0.5; p.num_samples = 512;

    TDR_Result *r = tdr_result_alloc(&p);
    double *wf = (double*)calloc(p.num_samples, sizeof(double));
    if (!r || !wf) { printf("Alloc failed\n"); return 1; }

    sim_con(wf, p.num_samples, p.step_amplitude_v,
            p.reference_impedance, p.velocity_factor, p.sample_interval_ps);

    tdr_profile_direct_method(r, wf);
    int nd = tdr_detect_discontinuities(r, 5, 1);

    printf("Connector profile: Z_min=%.1f, Z_max=%.1f, Z_mean=%.1f, Z_std=%.2f\n",
           r->z_min_ohm, r->z_max_ohm, r->z_mean_ohm, r->z_stddev_ohm);
    printf("VSWR_max=%.2f\n", r->vswr_max);

    printf("\nDetected %d features:\n", nd);
    for (int i = 0; i < nd; i++) {
        printf("  %.2f mm: %.1f -> %.1f Ohm",
               r->discontinuities[i].distance_mm,
               r->discontinuities[i].z_before_ohm,
               r->discontinuities[i].z_after_ohm);
        if (r->discontinuities[i].type == TDR_DISC_SHUNT_CAPACITIVE)
            printf(" [C ~ %.3f pF]", r->discontinuities[i].estimated_parasitic);
        if (r->discontinuities[i].type == TDR_DISC_SERIES_INDUCTIVE)
            printf(" [L ~ %.3f nH]", r->discontinuities[i].estimated_parasitic);
        printf("\n");
    }

    double max_g = 0;
    for (size_t i = 0; i < r->num_samples; i++)
        if (fabs(r->samples[i].reflection_coefficient) > max_g)
            max_g = fabs(r->samples[i].reflection_coefficient);
    printf("\nWorst-case return loss: %.1f dB\n", tdr_return_loss_db(max_g));

    /* Estimate launch impedance from first stable region */
    double launch_z = 0; int cnt = 0;
    for (size_t i = 0; i < r->num_samples/4; i++) {
        launch_z += r->samples[i].impedance; cnt++;
    }
    if (cnt > 0) launch_z /= cnt;
    printf("Connector launch impedance: %.2f Ohm\n", launch_z);

    free(wf); tdr_result_free(r);
    printf("\n=== Connector characterization complete ===\n");
    return 0;
}

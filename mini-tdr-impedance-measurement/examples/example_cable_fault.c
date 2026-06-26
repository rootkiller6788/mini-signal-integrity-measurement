/**
 * example_cable_fault.c - Cable Fault Location using TDR
 * L6 Canonical Problem: locating faults (open, short, damage) in cables.
 * Critical for RF cable maintenance, automotive harness (ISO 6722/Toyota),
 * aerospace wiring (NASA-STD-8739.4, Boeing, F-35), and telecom field service.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "tdr_core.h"
#include "tdr_impedance_profile.h"

int main(void)
{
    printf("=== Cable Fault Location using TDR ===\n\n");
    double c = 0.299792458, vf = 0.66, z0 = 50, vs = 0.4;

    TDR_Params p; tdr_params_init(&p);
    p.step_amplitude_v = vs; p.reference_impedance = z0;
    p.velocity_factor = vf; p.sample_interval_ps = 2.0; p.num_samples = 2048;

    TDR_Result *r = tdr_result_alloc(&p);
    double *wf = (double*)calloc(p.num_samples, sizeof(double));
    if (!r || !wf) { printf("Alloc failed\n"); return 1; }

    for (size_t i = 0; i < p.num_samples; i++) {
        double d = vf * c * (i * p.sample_interval_ps) / 2.0;
        double z = 50;
        if (d >= 2000 && d < 2010) z = 30;  /* crushed section */
        else if (d >= 4000) z = 100000;      /* open circuit (cut) */
        wf[i] = vs * (1.0 + (z - z0)/(z + z0));
    }

    int n = tdr_profile_direct_method(r, wf);
    printf("Measured %d points over %.1f mm\n", n, r->total_distance_mm);
    printf("\nCable: VF=%.2f, t_pd=%.2f ps/mm, spatial_res=%.2f mm\n",
           vf, tdr_propagation_delay_ps_per_mm(vf),
           tdr_spatial_resolution(p.step_risetime_ps, vf));

    int nd = tdr_detect_discontinuities(r, 15, 10);
    printf("\nDetected %d fault(s):\n", nd);
    for (int i = 0; i < nd; i++) {
        const char *ft = "Unknown";
        if (r->discontinuities[i].type == TDR_DISC_OPEN_CIRCUIT) ft = "OPEN (cut)";
        if (r->discontinuities[i].type == TDR_DISC_SHORT_CIRCUIT) ft = "SHORT";
        if (r->discontinuities[i].type == TDR_DISC_IMPEDANCE_STEP) ft = "Damage";
        printf("  Fault at %.1f mm (%s): Z %.1f -> %.1f Ohm\n",
               r->discontinuities[i].distance_mm, ft,
               r->discontinuities[i].z_before_ohm,
               r->discontinuities[i].z_after_ohm);
        printf("    = %.1f inches = %.1f feet\n",
               r->discontinuities[i].distance_mm / 25.4,
               r->discontinuities[i].distance_mm / 304.8);
    }
    free(wf); tdr_result_free(r);
    printf("\n=== Cable fault location complete ===\n");
    return 0;
}

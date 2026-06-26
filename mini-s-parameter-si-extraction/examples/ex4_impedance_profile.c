#include "tdr.h"
#include "s_parameter.h"
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== TDR Impedance Profile Example ===\n\n");
    int n_freq = 128;
    sparam_dataset_t *ds = sparam_dataset_alloc(n_freq, 1, 50.0);

    double vp = 1.5e8, d_disc = 0.05, d_width = 0.02, z_disc = 75.0;
    double gamma_disc = (z_disc - 50.0) / (z_disc + 50.0);

    for (int i = 0; i < n_freq; i++) {
        double f = 0.05e9 + i * (20e9 / n_freq);
        double w = 2.0 * M_PI * f;
        double tau1 = 2.0 * d_disc / vp;
        double tau2 = 2.0 * (d_disc + d_width) / vp;
        double phase1 = -w * tau1, phase2 = -w * tau2;
        ds->freq_points[i].frequency_hz = f;
        ds->freq_points[i].s_matrix[0] = CMPLX(
            gamma_disc*cos(phase1) - gamma_disc*cos(phase2),
            gamma_disc*sin(phase1) - gamma_disc*sin(phase2));
    }

    printf("PCB trace: 50->75->50 ohm, Gamma at disc=%.3f\n\n", gamma_disc);

    tdr_config_t config;
    tdr_config_init(&config);
    config.source_impedance = 50.0;
    config.propagation_velocity = vp;
    config.use_window = 1;
    config.window_beta = 6.0;

    int n_samples = 512;
    tdr_profile_t *profile = tdr_profile_alloc(n_samples);

    if (tdr_from_s11(ds, &config, profile) == 0) {
        printf("Peak Z: %.2f, Min Z: %.2f, Mean Z: %.2f ohm\n\n",
               profile->peak_impedance, profile->min_impedance, profile->mean_impedance);

        tdr_discontinuity_t events[10];
        int n_events = tdr_detect_discontinuities(profile, 5.0, events, 10);
        printf("Detected %d discontinuities:\n", n_events);
        for (int i = 0; i < n_events; i++) {
            printf("  #%d: d=%.3f cm, Z: %.1f->%.1f ohm, type=%s\n",
                   i+1, events[i].distance_m*100,
                   events[i].impedance_before, events[i].impedance_after,
                   events[i].is_inductive ? "inductive" : "capacitive");
        }

        double res = tdr_spatial_resolution(20e9, vp);
        double max_range = tdr_max_range(20e9/n_freq, vp);
        printf("\nSpatial res: %.2f mm, Max range: %.2f m\n", res*1000, max_range);
    }

    tdr_profile_free(profile);
    sparam_dataset_free(ds);
    printf("\n=== Complete ===\n");
    return 0;
}
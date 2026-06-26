#include "s_parameter.h"
#include "deembed.h"
#include "tdr.h"
#include "eye_diagram.h"
#include "si_metrics.h"
#include "network_params.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("========================================\n");
    printf("  SI Workflow Demo: S-Parameter -> Eye\n");
    printf("========================================\n\n");

    int npts = 128;
    sparam_dataset_t *ds = sparam_dataset_alloc(npts, 4, 50.0);
    for (int i = 0; i < npts; i++) {
        double f = 0.1e9 + i * 0.15e9;
        double il = -0.5 * sqrt(f/1e9);
        double mag_s21 = pow(10.0, il/20.0);
        double phase = -2.0*M_PI*f*200e-12;
        ds->freq_points[i].frequency_hz = f;
        for (int p = 0; p < 4; p++)
            ds->freq_points[i].s_matrix[p*4+p] = CMPLX(0.02, 0.0);
        ds->freq_points[i].s_matrix[2*4+0] = CMPLX(mag_s21*cos(phase), mag_s21*sin(phase));
        ds->freq_points[i].s_matrix[3*4+1] = CMPLX(mag_s21*cos(phase), mag_s21*sin(phase));
    }

    printf("Step 1: Dataset: %d ports, %d points\n\n", ds->num_ports, ds->num_points);

    mixed_mode_sparam_t smm;
    complex_t s_se[16] = {0};
    for (int j = 0; j < 4; j++)
        for (int k = 0; k < 4; k++)
            s_se[j*4+k] = ds->freq_points[0].s_matrix[j*4+k];
    sparam_se_to_mixedmode(s_se, &smm);
    printf("Step 2: Mixed-Mode: SDD21=%.4f+j%.4f\n\n",
           creal(smm.sdd21), cimag(smm.sdd21));

    eye_config_t ecfg;
    eye_config_init(&ecfg, 10e9);
    eye_result_t *eres = eye_result_alloc();
    eye_diagram_from_sparam(ds, &ecfg, eres);
    printf("Step 3: Eye (10Gbps): H=%.3fV, W=%.3fUI, Q=%.2f, BER=%.3e\n\n",
           eres->eye_height_v, eres->eye_width_ui, eres->q_factor, eres->ber_estimate);

    si_report_t report;
    si_generate_report(ds, 10e9, &report);
    printf("Step 4: SI Report:\n");
    si_report_print(&report);

    tdr_config_t tcfg;
    tdr_config_init(&tcfg);
    tcfg.propagation_velocity = 1.5e8;
    sparam_dataset_t *tdr_ds = sparam_dataset_alloc(npts, 1, 50.0);
    for (int i = 0; i < npts; i++) {
        tdr_ds->freq_points[i].frequency_hz = ds->freq_points[i].frequency_hz;
        tdr_ds->freq_points[i].s_matrix[0] = ds->freq_points[i].s_matrix[0];
    }
    tdr_profile_t *tprof = tdr_profile_alloc(256);
    tdr_from_s11(tdr_ds, &tcfg, tprof);
    printf("\nStep 5: TDR: Peak Z=%.1f, Min Z=%.1f ohm\n",
           tprof->peak_impedance, tprof->min_impedance);

    complex_t s2p[4] = {CMPLX(0.1,-0.05), CMPLX(0.8,0.02),
                         CMPLX(0.8,0.02), CMPLX(0.1,-0.05)};
    double K = sparam_rollett_k_factor(s2p);
    printf("Step 6: Rollett K=%.3f (%sstable)\n", K, K>1.0?"":"not ");

    tdr_profile_free(tprof);
    sparam_dataset_free(tdr_ds);
    eye_result_free(eres);
    sparam_dataset_free(ds);

    printf("\n========================================\n");
    printf("  SI Workflow Complete\n");
    printf("========================================\n");
    return 0;
}
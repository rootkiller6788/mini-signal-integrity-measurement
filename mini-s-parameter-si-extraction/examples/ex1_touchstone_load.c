#include "s_parameter.h"
#include "network_params.h"
#include "si_metrics.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(int argc, char **argv) {
    const char *filename = (argc > 1) ? argv[1] : "example.s2p";
    printf("=== S-Parameter Touchstone Analysis ===\nFile: %s\n\n", filename);

    sparam_dataset_t *ds = sparam_load_touchstone(filename);
    if (!ds) {
        printf("No Touchstone file found. Generating synthetic 2-port data.\n\n");
        int npts = 100;
        ds = sparam_dataset_alloc(npts, 2, 50.0);
        for (int i = 0; i < npts; i++) {
            double f = 0.1e9 + i * 0.1e9;
            double rc = 3e9 / f;
            double den = 1.0 + 4.0 * rc * rc;
            ds->freq_points[i].frequency_hz = f;
            ds->freq_points[i].s_matrix[0*2+0] = CMPLX(-1.0/den, -2.0*rc/den);
            ds->freq_points[i].s_matrix[1*2+0] = CMPLX(2.0*rc*2.0*rc/den, 2.0*rc/den);
            ds->freq_points[i].s_matrix[0*2+1] = ds->freq_points[i].s_matrix[1*2+0];
            ds->freq_points[i].s_matrix[1*2+1] = ds->freq_points[i].s_matrix[0*2+0];
        }
    }

    printf("S-Parameter Dataset: %d ports, %d points, Z0=%.1f ohm\n",
           ds->num_ports, ds->num_points, ds->z0_ohm);
    printf("Freq range: %.2e - %.2e Hz\n\n",
           ds->freq_points[0].frequency_hz,
           ds->freq_points[ds->num_points-1].frequency_hz);

    sparam_point_t *sp0 = &ds->freq_points[0];
    printf("At f=%.3e Hz:\n", sp0->frequency_hz);
    printf("  S11 = %.4f+j%.4f\n", creal(sp0->s_matrix[0]), cimag(sp0->s_matrix[0]));
    printf("  S21 = %.4f+j%.4f\n", creal(sp0->s_matrix[2]), cimag(sp0->s_matrix[2]));
    printf("  IL = %.2f dB, RL = %.2f dB\n",
           sparam_insertion_loss_db(sp0), sparam_return_loss_db(sp0, 0));

    int mid = ds->num_points / 2;
    complex_t s_mid[4];
    for (int i = 0; i < 4; i++) s_mid[i] = ds->freq_points[mid].s_matrix[i];
    double K = sparam_rollett_k_factor(s_mid);
    printf("\nAt mid-band: Rollett K = %.4f (%sstable)\n", K, (K>1.0)?"":"not ");

    double bw = sparam_bandwidth_3db(ds, 0, 1);
    printf("-3dB Bandwidth: %.3e Hz (%.3f GHz)\n", bw, bw/1e9);

    double *gd = (double *)malloc(ds->num_points * sizeof(double));
    sparam_group_delay(ds, 0, 1, gd);
    printf("Group delay at mid-band: %.3e s\n", gd[mid]);

    abcd_params_t abcd;
    np_s_to_abcd_2port(s_mid, 50.0, &abcd);
    printf("\nABCD: A=%.4f+j%.4f B=%.4f+j%.4f\n",
           creal(abcd.A), cimag(abcd.A), creal(abcd.B), cimag(abcd.B));

    printf("IL at max freq: %.2f dB\n",
           sparam_insertion_loss_db(&ds->freq_points[ds->num_points-1]));

    sparam_save_touchstone(ds, "output.s2p");
    printf("\nSaved to output.s2p\n");

    free(gd);
    sparam_dataset_free(ds);
    printf("=== Analysis Complete ===\n");
    return 0;
}
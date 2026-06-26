#include "eye_diagram.h"
#include "s_parameter.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Eye Diagram Analysis Example ===\n\n");
    double bit_rate = 10e9;
    eye_config_t cfg;
    eye_config_init(&cfg, bit_rate);

    int npts = 256;
    sparam_dataset_t *ds = sparam_dataset_alloc(npts, 2, 50.0);
    double length_m = 0.10, alpha_at_5ghz = 0.5;

    for (int i = 0; i < npts; i++) {
        double f = 0.01e9 + i * (20e9 / npts);
        double alpha = alpha_at_5ghz * sqrt(f / 5e9) * length_m;
        double beta = 2.0 * M_PI * f / 1.5e8;
        double phase = -beta * length_m;
        double mag_s21 = exp(-alpha);
        ds->freq_points[i].frequency_hz = f;
        ds->freq_points[i].s_matrix[0*2+0] = CMPLX(0.0, 0.0);
        ds->freq_points[i].s_matrix[1*2+0] = CMPLX(mag_s21*cos(phase), mag_s21*sin(phase));
        ds->freq_points[i].s_matrix[0*2+1] = ds->freq_points[i].s_matrix[1*2+0];
        ds->freq_points[i].s_matrix[1*2+1] = CMPLX(0.0, 0.0);
    }

    printf("Channel: %.1f cm FR4, Bit rate: %.1f Gbps (UI=%.1f ps)\n\n",
           length_m*100, bit_rate/1e9, cfg.ui_s*1e12);

    eye_result_t *result = eye_result_alloc();
    eye_diagram_from_sparam(ds, &cfg, result);

    printf("Eye Height: %.3f V (%.1f%%), Width: %.2f ps (%.3f UI)\n",
           result->eye_height_v,
           100.0*result->eye_height_v/result->eye_amplitude_v,
           result->eye_width_s*1e12, result->eye_width_ui);
    printf("Q-Factor: %.2f, BER est: %.3e\n", result->q_factor, result->ber_estimate);
    printf("Total Jitter: %.2f ps (BER=1e-12)\n", result->tj_pp_s*1e12);

    double com = eye_channel_operating_margin(ds, &cfg);
    printf("COM: %.2f dB\n", com);

    eye_mask_t pcie_mask = eye_mask_get_standard("PCIe_Gen3");
    double mv, ms;
    eye_check_mask(NULL, 0, 0, &pcie_mask, &mv, &ms);
    printf("PCIe Mask Margin: V=%.3f T=%.3f\n", mv, ms);

    eye_result_free(result);
    sparam_dataset_free(ds);
    printf("\n=== Complete ===\n");
    return 0;
}
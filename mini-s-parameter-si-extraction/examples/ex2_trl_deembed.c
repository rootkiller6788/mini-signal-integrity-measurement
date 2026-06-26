#include "deembed.h"
#include "network_params.h"
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== TRL De-embedding Example ===\n\n");
    double z0 = 50.0, freq = 2.0e9;
    complex_t s_dut_true = CMPLX(-0.8181818, 0.0);

    complex_t s_meas[4] = {s_dut_true, CMPLX(0.0,0.0), CMPLX(0.0,0.0), CMPLX(0.0,0.0)};
    complex_t s_meas_ext[4];
    deembed_port_extension(s_meas, -5.0, freq, s_meas_ext);

    printf("True DUT S11:        %.4f\n", creal(s_dut_true));
    printf("Measured S11:        %.4f+j%.4f\n", creal(s_meas_ext[0]), cimag(s_meas_ext[0]));

    complex_t s_open = CMPLX(1.0, 0.0), s_short = CMPLX(-1.0, 0.0);
    complex_t s_dut_os;
    deembed_open_short_1port(s_meas_ext[0], s_open, s_short, z0, &s_dut_os);
    printf("De-embedded (OS):    %.4f+j%.4f\n", creal(s_dut_os), cimag(s_dut_os));

    complex_t s_load = CMPLX(0.0, 0.0), s_dut_osl;
    deembed_osl_1port(s_meas_ext[0], s_open, s_short, s_load, z0, &s_dut_osl);
    printf("De-embedded (OSL):   %.4f+j%.4f\n", creal(s_dut_osl), cimag(s_dut_osl));

    double err_os = fabs(creal(s_dut_os) - creal(s_dut_true));
    double err_osl = fabs(creal(s_dut_osl) - creal(s_dut_true));
    printf("\nError: OS=%.6f, OSL=%.6f\n", err_os, err_osl);
    printf("=== Complete ===\n");
    return 0;
}
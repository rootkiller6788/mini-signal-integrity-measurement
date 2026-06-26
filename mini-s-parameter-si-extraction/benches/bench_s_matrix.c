#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include "s_parameter.h"
#include "network_params.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static double get_time_ms(void) {
    return (double)clock() / (CLOCKS_PER_SEC / 1000.0);
}

int main(void) {
    printf("=== S-Matrix Operation Benchmarks ===\n\n");
    int iterations = 100000;
    double t_start, t_end;

    complex_t s[4] = {CMPLX(0.1, -0.05), CMPLX(0.8, 0.02),
                      CMPLX(0.8, 0.02), CMPLX(0.15, -0.03)};
    complex_t a[2] = {CMPLX(1.0, 0.0), CMPLX(0.0, 0.0)};
    complex_t b[2];

    t_start = get_time_ms();
    for (int i = 0; i < iterations; i++)
        sparam_matrix_vector_multiply(s, 2, a, b);
    t_end = get_time_ms();
    printf("Matrix-vector multiply: %.2f ms (%d iter)\n", t_end - t_start, iterations);

    t_start = get_time_ms();
    for (int i = 0; i < iterations; i++) {
        complex_t result[4];
        sparam_cascade_2port(s, s, result, 50.0);
    }
    t_end = get_time_ms();
    printf("2-port cascade:         %.2f ms (%d iter)\n", t_end - t_start, iterations);

    complex_t z[4];
    t_start = get_time_ms();
    for (int i = 0; i < iterations; i++)
        np_s_to_z_2port(s, 50.0, z);
    t_end = get_time_ms();
    printf("S-to-Z conversion:      %.2f ms (%d iter)\n", t_end - t_start, iterations);

    t_start = get_time_ms();
    int pc = 0;
    for (int i = 0; i < iterations; i++)
        if (sparam_check_passivity(s, 2, 0.01)) pc++;
    t_end = get_time_ms();
    printf("Passivity check:        %.2f ms (%d iter, %d passive)\n", t_end - t_start, iterations, pc);

    t_start = get_time_ms();
    for (int i = 0; i < iterations; i++)
        sparam_rollett_k_factor(s);
    t_end = get_time_ms();
    printf("Rollett K-factor:       %.2f ms (%d iter)\n", t_end - t_start, iterations);

    printf("\n=== Benchmarks Complete ===\n");
    return 0;
}
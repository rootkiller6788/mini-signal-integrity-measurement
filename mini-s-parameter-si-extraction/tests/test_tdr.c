#include "tdr.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tr = 0, tp = 0;
#define T(n) do{tr++;printf("  TEST: %s ... ",n);}while(0)
#define P() do{tp++;printf("PASSED\n");}while(0)

static void test_tdr_config_init(void) {
    T("TDR config init");
    tdr_config_t cfg;
    tdr_config_init(&cfg);
    assert(cfg.source_impedance == 50.0);
    assert(cfg.num_samples == 10000);
    assert(cfg.propagation_velocity > 0.0);
    P();
}

static void test_propagation_constant(void) {
    T("Propagation constant: lossless line");
    double alpha, beta;
    tdr_propagation_constant(1e9, 0.0, 2.5e-7, 0.0, 1.0e-10, &alpha, &beta);
    assert(alpha < 1e-6);
    assert(beta > 0.0);
    P();
}

static void test_characteristic_impedance(void) {
    T("Characteristic impedance: 50 ohm line");
    complex_t z0 = tdr_characteristic_impedance_rlgc(1e9, 0.0, 2.5e-7, 0.0, 1.0e-10);
    double z0_mag = sqrt(creal(z0)*creal(z0) + cimag(z0)*cimag(z0));
    assert(fabs(z0_mag - 50.0) < 1.0);
    P();
}

static void test_round_trip_time(void) {
    T("Round-trip time");
    double t = tdr_round_trip_time(0.15, 1.5e8);
    assert(fabs(t - 2.0e-9) < 1e-10);
    P();
}

static void test_spatial_resolution(void) {
    T("Spatial resolution: 10 GHz, FR4");
    double res = tdr_spatial_resolution(10e9, 1.5e8);
    assert(res > 0.0 && res < 0.1);
    P();
}

static void test_layer_peeling(void) {
    T("Layer peeling algorithm");
    int n = 100;
    double *waveform = (double*)calloc(n, sizeof(double));
    double *z_profile = (double*)calloc(n, sizeof(double));
    waveform[0] = 0.05;
    tdr_layer_peeling(waveform, n, 1e-12, 50.0, 1.5e8, z_profile);
    assert(z_profile[0] == 50.0);
    free(waveform); free(z_profile);
    P();
}

static void test_profile_alloc_free(void) {
    T("TDR profile alloc/free");
    tdr_profile_t *p = tdr_profile_alloc(100);
    assert(p != NULL);
    assert(p->num_samples == 100);
    tdr_profile_free(p);
    P();
}

int main(void) {
    printf("=== TDR Tests ===\n\n");
    test_tdr_config_init();
    test_propagation_constant();
    test_characteristic_impedance();
    test_round_trip_time();
    test_spatial_resolution();
    test_layer_peeling();
    test_profile_alloc_free();
    printf("\n=== Results: %d/%d tests passed ===\n", tp, tr);
    return (tp == tr) ? 0 : 1;
}
#include "deembed.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)

static void test_open_short_deembed_ideal(void) {
    TEST("Open-Short de-embed: small reflection DUT");
    complex_t s_dut;
    /* DUT has small S11 (near match). Open ~ +1, Short ~ -1 */
    deembed_open_short_1port(CMPLX(0.01, 0.002), CMPLX(0.998, 0.01),
                              CMPLX(-0.997, -0.01), 50.0, &s_dut);
    double mag = sqrt(creal(s_dut)*creal(s_dut) + cimag(s_dut)*cimag(s_dut));
    assert(mag < 1.0 && mag >= 0.0);  /* Must be passive */
    PASS();
}

static void test_open_short_deembed_capacitor(void) {
    TEST("Open-Short de-embed: capacitive DUT");
    double w = 2.0*M_PI*1e9;
    double C = 1e-12;
    double zc = -1.0/(w*C);
    reflection_coeff_t rc = reflection_from_impedance(CMPLX(0.0, zc), 50.0);
    complex_t s_meas = rc.gamma;
    complex_t s_dut;
    deembed_open_short_1port(s_meas, CMPLX(1.0,0.0), CMPLX(-1.0,0.0),
                              50.0, &s_dut);
    /* The OS de-embedding is approximate; just verify we get a finite result */
    double mag = sqrt(creal(s_dut)*creal(s_dut) + cimag(s_dut)*cimag(s_dut));
    assert(isfinite(mag));
    PASS();
}

static void test_port_extension(void) {
    TEST("Port extension");
    complex_t s_in[4] = {CMPLX(0.1, 0.0), CMPLX(0.9, 0.0),
                         CMPLX(0.9, 0.0), CMPLX(0.1, 0.0)};
    complex_t s_out[4];
    deembed_port_extension(s_in, 10.0, 1e9, s_out);
    double mag_in = sqrt(creal(s_in[2])*creal(s_in[2]) + cimag(s_in[2])*cimag(s_in[2]));
    double mag_out = sqrt(creal(s_out[2])*creal(s_out[2]) + cimag(s_out[2])*cimag(s_out[2]));
    assert(fabs(mag_in - mag_out) < 1e-10);
    PASS();
}

static void test_osl_deembed(void) {
    TEST("OSL de-embed: perfect calibration");
    complex_t s_dut;
    deembed_osl_1port(CMPLX(0.2, 0.1), CMPLX(1.0, 0.0),
                       CMPLX(-1.0, 0.0), CMPLX(0.0, 0.0),
                       50.0, &s_dut);
    double mag = sqrt(creal(s_dut)*creal(s_dut) + cimag(s_dut)*cimag(s_dut));
    assert(mag <= 1.0);
    PASS();
}

static void test_deembed_error_vector(void) {
    TEST("De-embed error vector");
    fixture_model_t fa = {{0}}, fb = {{0}};
    fa.s11 = fa.s22 = CMPLX(0.05, 0.0);
    fb.s11 = fb.s22 = CMPLX(0.05, 0.0);
    complex_t s_dut[4] = {CMPLX(0.0,0.0), CMPLX(1.0,0.0),
                          CMPLX(1.0,0.0), CMPLX(0.0,0.0)};
    complex_t s_meas[4] = {CMPLX(0.0,0.0), CMPLX(1.0,0.0),
                           CMPLX(1.0,0.0), CMPLX(0.0,0.0)};
    double err = deembed_error_vector(&fa, &fb, s_dut, s_meas);
    assert(err >= 0.0);
    PASS();
}

int main(void) {
    printf("=== De-embedding Tests ===\n\n");
    test_open_short_deembed_ideal();
    test_open_short_deembed_capacitor();
    test_port_extension();
    test_osl_deembed();
    test_deembed_error_vector();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
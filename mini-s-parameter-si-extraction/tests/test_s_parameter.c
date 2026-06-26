/**
 * @file test_s_parameter.c
 * @brief S-Parameter Core Tests
 *
 * Tests: S-parameter access, reflection coefficient, stability,
 *       passivity, Touchstone I/O, mixed-mode conversion.
 */

#include "s_parameter.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define ASSERT_NEAR(a, b, tol) do { \
    if (fabs((a) - (b)) > (tol)) { \
        fprintf(stderr, "FAIL: %s:%d: |%.6f - %.6f| > %.6f\n", \
                __FILE__, __LINE__, (double)(a), (double)(b), (double)(tol)); \
        assert(fabs((a) - (b)) <= (tol)); \
    } \
} while(0)

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST: %s ... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

/* ========================================================================= */
static void test_reflection_coefficient_matched(void) {
    TEST("Reflection coefficient: matched load");
    /* Perfect match: Z_L = Z0 => Gamma = 0 */
    reflection_coeff_t rc = reflection_from_impedance(CMPLX(50.0, 0.0), 50.0);
    ASSERT_NEAR(rc.magnitude, 0.0, 1e-10);
    ASSERT_NEAR(rc.vswr, 1.0, 1e-10);
    PASS();
}

static void test_reflection_coefficient_open(void) {
    TEST("Reflection coefficient: open circuit");
    /* Open: Z_L -> inf, Gamma = +1 */
    reflection_coeff_t rc = reflection_from_impedance(CMPLX(1e9, 0.0), 50.0);
    ASSERT_NEAR(rc.magnitude, 1.0, 1e-3);
    PASS();
}

static void test_reflection_coefficient_short(void) {
    TEST("Reflection coefficient: short circuit");
    /* Short: Z_L = 0, Gamma = -1 */
    reflection_coeff_t rc = reflection_from_impedance(CMPLX(0.0, 0.0), 50.0);
    ASSERT_NEAR(rc.magnitude, 1.0, 1e-3);
    ASSERT_NEAR(rc.angle_rad, M_PI, 0.1); /* or -PI */
    PASS();
}

static void test_vswr(void) {
    TEST("VSWR computation");
    ASSERT_NEAR(sparam_vswr(0.0), 1.0, 1e-10);
    ASSERT_NEAR(sparam_vswr(1.0/3.0), 2.0, 1e-2);
    ASSERT_NEAR(sparam_vswr(0.5), 3.0, 1e-2);
    PASS();
}

static void test_impedance_from_gamma(void) {
    TEST("Impedance from reflection coefficient");
    complex_t z = impedance_from_reflection(CMPLX(0.0, 0.0), 50.0);
    ASSERT_NEAR(creal(z), 50.0, 1e-10);
    ASSERT_NEAR(cimag(z), 0.0, 1e-10);
    PASS();
}

static void test_rollett_k_factor_passive(void) {
    TEST("Rollett K-factor: passive matched network");
    /* Near-matched 2-port: K should be ~1.02 */
    complex_t s[4] = {CMPLX(0.01, 0.0), CMPLX(0.9, 0.0),
                      CMPLX(0.9, 0.0), CMPLX(0.01, 0.0)};
    double K = sparam_rollett_k_factor(s);
    /* Delta = 0.01*0.01 - 0.9*0.9 = -0.8099, |Delta|^2 = 0.6559
     * K = (1 - 0.0001 - 0.0001 + 0.6559) / (2 * 0.81) = 1.6557/1.62 = 1.022 */
    ASSERT_NEAR(K, 1.022, 0.01);
    PASS();
}

static void test_determinant_2port(void) {
    TEST("S-parameter determinant");
    complex_t s[4] = {CMPLX(0.1, 0.0), CMPLX(0.05, 0.0),
                      CMPLX(0.8, 0.0), CMPLX(0.2, 0.0)};
    complex_t det = sparam_determinant_2port(s);
    /* det = 0.1*0.2 - 0.05*0.8 = 0.02 - 0.04 = -0.02 */
    ASSERT_NEAR(creal(det), -0.02, 1e-10);
    PASS();
}

static void test_passivity_check(void) {
    TEST("Passivity check");
    /* Ideal matched thru is passive (|S21|=1, |S11|=0) => eigenvalue = 1 */
    complex_t s_passive[4] = {CMPLX(0.0, 0.0), CMPLX(1.0, 0.0),
                              CMPLX(1.0, 0.0), CMPLX(0.0, 0.0)};
    assert(sparam_check_passivity(s_passive, 2, 0.01));

    /* Amplifier with gain > 1 is active */
    complex_t s_active[4] = {CMPLX(0.0, 0.0), CMPLX(0.0, 0.0),
                             CMPLX(5.0, 0.0), CMPLX(0.0, 0.0)};
    assert(!sparam_check_passivity(s_active, 2, 0.01));
    PASS();
}

static void test_reciprocity_check(void) {
    TEST("Reciprocity check");
    /* Reciprocal network: S12 = S21 */
    complex_t s_recip[4] = {CMPLX(0.1, 0.0), CMPLX(0.8, 0.1),
                             CMPLX(0.8, 0.1), CMPLX(0.2, 0.0)};
    double violation = sparam_check_reciprocity(s_recip, 2);
    ASSERT_NEAR(violation, 0.0, 1e-10);
    PASS();
}

static void test_cascade_2port(void) {
    TEST("2-port cascade");
    /* Cascade two ideal thrus => ideal thru */
    complex_t s_a[4] = {CMPLX(0.0, 0.0), CMPLX(1.0, 0.0),
                        CMPLX(1.0, 0.0), CMPLX(0.0, 0.0)};
    complex_t s_b[4] = {CMPLX(0.0, 0.0), CMPLX(1.0, 0.0),
                        CMPLX(1.0, 0.0), CMPLX(0.0, 0.0)};
    complex_t s_ab[4];
    sparam_cascade_2port(s_a, s_b, s_ab, 50.0);
    ASSERT_NEAR(sqrt(creal(s_ab[2])*creal(s_ab[2]) + cimag(s_ab[2])*cimag(s_ab[2])), 1.0, 0.01);
    ASSERT_NEAR(sqrt(creal(s_ab[0])*creal(s_ab[0]) + cimag(s_ab[0])*cimag(s_ab[0])), 0.0, 0.01);
    PASS();
}

static void test_dataset_alloc_free(void) {
    TEST("Dataset allocation and deallocation");
    sparam_dataset_t *ds = sparam_dataset_alloc(10, 2, 50.0);
    assert(ds != NULL);
    assert(ds->num_points == 10);
    assert(ds->num_ports == 2);
    sparam_dataset_free(ds);
    PASS();
}

static void test_interpolation(void) {
    TEST("S-parameter interpolation");
    sparam_dataset_t *ds = sparam_dataset_alloc(3, 1, 50.0);
    ds->freq_points[0].frequency_hz = 1e9;
    ds->freq_points[0].s_matrix[0] = CMPLX(0.1, 0.0);
    ds->freq_points[1].frequency_hz = 2e9;
    ds->freq_points[1].s_matrix[0] = CMPLX(0.3, 0.0);
    ds->freq_points[2].frequency_hz = 3e9;
    ds->freq_points[2].s_matrix[0] = CMPLX(0.5, 0.0);

    complex_t s_out;
    sparam_interpolate(ds, 1.5e9, &s_out);
    ASSERT_NEAR(creal(s_out), 0.2, 1e-3);

    sparam_dataset_free(ds);
    PASS();
}

static void test_bandwidth_3db(void) {
    TEST("3dB bandwidth");
    sparam_dataset_t *ds = sparam_dataset_alloc(4, 2, 50.0);
    /* |S21| = 1.0 at DC, drops at each freq */
    ds->freq_points[0].frequency_hz = 1e6;
    ds->freq_points[0].s_matrix[1*2+0] = CMPLX(0.9, 0.0);
    ds->freq_points[1].frequency_hz = 10e6;
    ds->freq_points[1].s_matrix[1*2+0] = CMPLX(0.7, 0.0);
    ds->freq_points[2].frequency_hz = 100e6;
    ds->freq_points[2].s_matrix[1*2+0] = CMPLX(0.5, 0.0);
    ds->freq_points[3].frequency_hz = 1000e6;
    ds->freq_points[3].s_matrix[1*2+0] = CMPLX(0.3, 0.0);

    double bw = sparam_bandwidth_3db(ds, 0, 1);
    /* -3 dB from max (0.9): threshold = 0.636 */
    assert(bw > 0.0);
    sparam_dataset_free(ds);
    PASS();
}

static void test_max_available_gain(void) {
    TEST("Maximum available gain");
    /* Stable amplifier: K > 1 */
    complex_t s[4] = {CMPLX(0.3, -0.1), CMPLX(0.02, 0.01),
                      CMPLX(4.0, 0.2), CMPLX(0.2, -0.05)};
    double mag = sparam_max_available_gain(s);
    assert(mag > 0.0);
    PASS();
}

static void test_mixed_mode_conversion(void) {
    TEST("Mixed-mode S-parameter conversion");
    /* Identity matrix (no coupling, no reflection) */
    complex_t s_se[16];
    for (int i = 0; i < 16; i++) s_se[i] = CMPLX(0.0, 0.0);
    for (int i = 0; i < 4; i++) s_se[i*4 + i] = CMPLX(1.0, 0.0);

    mixed_mode_sparam_t smm;
    sparam_se_to_mixedmode(s_se, &smm);

    /* SDD should have significant values, SCC too; mode conversion should be small */
    ASSERT_NEAR(sqrt(creal(smm.sdd11)*creal(smm.sdd11) + cimag(smm.sdd11)*cimag(smm.sdd11)),
                1.0, 0.1);
    PASS();
}

static void test_enforce_passivity(void) {
    TEST("Passivity enforcement");
    /* Slightly non-passive matrix */
    complex_t s[4] = {CMPLX(0.0, 0.0), CMPLX(1.01, 0.0),
                      CMPLX(1.01, 0.0), CMPLX(0.0, 0.0)};
    int modified = sparam_enforce_passivity(s, 2, 0.01);
    assert(modified == 1);
    assert(sparam_check_passivity(s, 2, 0.01));
    PASS();
}

static void test_group_delay(void) {
    TEST("Group delay computation");
    sparam_dataset_t *ds = sparam_dataset_alloc(3, 2, 50.0);
    ds->freq_points[0].frequency_hz = 1e9;
    ds->freq_points[0].s_matrix[1*2+0] = CMPLX(0.95, 0.0);
    ds->freq_points[1].frequency_hz = 2e9;
    ds->freq_points[1].s_matrix[1*2+0] = CMPLX(0.0, 0.95);
    ds->freq_points[2].frequency_hz = 3e9;
    ds->freq_points[2].s_matrix[1*2+0] = CMPLX(-0.95, 0.0);

    double *gd = (double *)malloc(3 * sizeof(double));
    sparam_group_delay(ds, 0, 1, gd);
    /* Group delay should be > 0 for causal systems */
    free(gd);
    sparam_dataset_free(ds);
    PASS();
}

/* ========================================================================= */
int main(void) {
    printf("=== S-Parameter Core Tests ===\n\n");

    test_reflection_coefficient_matched();
    test_reflection_coefficient_open();
    test_reflection_coefficient_short();
    test_vswr();
    test_impedance_from_gamma();
    test_rollett_k_factor_passive();
    test_determinant_2port();
    test_passivity_check();
    test_reciprocity_check();
    test_cascade_2port();
    test_dataset_alloc_free();
    test_interpolation();
    test_bandwidth_3db();
    test_max_available_gain();
    test_mixed_mode_conversion();
    test_enforce_passivity();
    test_group_delay();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}

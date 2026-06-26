/** @file test_core.c
 * @brief Core PDN Impedance Tests
 * Tests all fundamental PDN impedance functions with assert-based verification.
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_capacitor.h"
#include "../include/pdn_vrm.h"
#include "../include/pdn_plane.h"
#include "../include/pdn_target.h"
#include "../include/pdn_resonance.h"
#include "../include/pdn_measurement.h"
#include "../include/pdn_network.h"

#define EPS 1e-9

/* Test L2: Ideal RLC impedance */
static void test_ideal_rlc(void) {
    /* Resistor: Z = R + j0 */
    complex_z_t zr = z_resistor(100.0);
    assert(fabs(zr.real - 100.0) < EPS);
    assert(fabs(zr.imag - 0.0) < EPS);

    /* Inductor at 1 MHz: Z = j*2*PI*1e6*1e-6 = j*6.283 */
    complex_z_t zl = z_inductor(1e-6, 1e6);
    assert(fabs(zl.real - 0.0) < EPS);
    assert(fabs(zl.imag - 6.2831853) < 0.01);

    /* Capacitor at 1 MHz: Z = -j/(2*PI*1e6*1e-9) = -j*159.155 */
    complex_z_t zc = z_capacitor(1e-9, 1e6);
    assert(fabs(zc.real - 0.0) < EPS);
    assert(fabs(zc.imag + 159.155) < 1.0);

    printf("  PASS: test_ideal_rlc\n");
}

/* Test L3: Real capacitor model */
static void test_real_capacitor(void) {
    real_cap_t cap = cap_create(100e-9, 0.03, 0.5e-9, 16.0, "X7R", "0402");

    /* At SRF: impedance should be purely resistive = ESR */
    double srf = cap_srf_hz(100e-9, 0.5e-9);
    complex_z_t z_at_srf = z_real_capacitor(&cap, srf);
    assert(fabs(z_at_srf.real - 0.03) < 0.01);
    assert(fabs(z_at_srf.imag) < 0.01);

    /* Below SRF (1 MHz): should be capacitive */
    assert(cap_is_capacitive(&cap, 1e6) == 1);

    /* Above SRF (100 MHz): should be inductive */
    assert(cap_is_capacitive(&cap, 100e6) == 0);

    printf("  PASS: test_real_capacitor (SRF=%.1f MHz)\n", srf/1e6);
}

/* Test L3: Series and parallel combinations */
static void test_series_parallel(void) {
    complex_z_t z1 = cz_make(10.0, 20.0);
    complex_z_t z2 = cz_make(5.0, -10.0);

    /* Series: (10+5) + j(20-10) = 15 + j10 */
    complex_z_t zs = z_series(z1, z2);
    assert(fabs(zs.real - 15.0) < EPS);
    assert(fabs(zs.imag - 10.0) < EPS);

    /* Two 50 Ohm resistors in parallel: 25 Ohm */
    complex_z_t z50 = cz_make(50.0, 0.0);
    complex_z_t zp = z_parallel(z50, z50);
    assert(fabs(zp.real - 25.0) < EPS);
    assert(fabs(zp.imag - 0.0) < EPS);

    /* Parallel_n: 4 identical Z in parallel = Z/4 */
    complex_z_t zpn = z_parallel_n(z50, 4);
    assert(fabs(zpn.real - 12.5) < EPS);

    printf("  PASS: test_series_parallel\n");
}

/* Test L4: VRM impedance */
static void test_vrm_impedance(void) {
    vrm_model_t vrm = vrm_create(1.0, 10.0, 0.005, 100e-9, 50000.0, 60.0);

    /* At 1 kHz (within bandwidth): impedance should be very low */
    complex_z_t z_low = z_vrm(&vrm, 1e3);
    double mag_low = cz_mag(z_low);
    assert(mag_low < 0.01); /* < 10 mOhm within bandwidth */

    /* At 1 MHz (above bandwidth): impedance should be higher */
    complex_z_t z_high = z_vrm(&vrm, 1e6);
    double mag_high = cz_mag(z_high);
    assert(mag_high > mag_low);

    printf("  PASS: test_vrm_impedance\n");
}

/* Test L4: Target impedance */
static void test_target_impedance(void) {
    /* 1.0V, 5% ripple, 1A -> Ztarget = 0.05 Ohm */
    double zt = ztarget_constant(1.0, 5.0, 1.0);
    assert(fabs(zt - 0.05) < EPS);

    /* Verify: all zeros fails */
    freq_point_t profile[3];
    profile[0].mag_z = 0.01; profile[0].freq = 1e3;
    profile[1].mag_z = 0.06; profile[1].freq = 1e6; /* > 0.05 -> FAIL */
    profile[2].mag_z = 0.02; profile[2].freq = 1e9;
    assert(pdn_verify_against_target(profile, 3, 0.05) == 0);

    /* Fix the failing point */
    profile[1].mag_z = 0.04;
    assert(pdn_verify_against_target(profile, 3, 0.05) == 1);

    printf("  PASS: test_target_impedance\n");
}

/* Test L5: Resonance detection */
static void test_resonance_detection(void) {
    /* Create a profile with a clear peak */
    freq_point_t profile[10];
    for(int i=0;i<10;i++){
        profile[i].freq = 1e6 * (i+1);
        profile[i].mag_z = (i==5) ? 1.0 : 0.1;
    }
    double peaks[5];
    int np = find_resonances(profile, 10, peaks, 5);
    assert(np >= 1);
    assert(fabs(peaks[0] - 6e6) < 1e6);

    printf("  PASS: test_resonance_detection\n");
}

/* Test L5: Capacitor library */
static void test_capacitor_library(void) {
    const cap_lib_entry_t *lib = cap_get_library();
    assert(lib != NULL);

    /* Check first and last entries */
    assert(fabs(lib[0].model.capacitance - 100e-12) < 1e-15);
    assert(fabs(lib[23].model.capacitance - 470e-6) < 1e-9);

    /* Test find by value */
    const real_cap_t *found = cap_find_by_value(100e-9);
    assert(found != NULL);
    assert(fabs(found->capacitance - 100e-9) < 1e-11);

    printf("  PASS: test_capacitor_library\n");
}

/* Test L5: Plane capacitance */
static void test_plane_capacitance(void) {
    plane_pair_t plane;
    plane.area_m2 = 0.01;       /* 100 cm^2 */
    plane.thickness_m = 0.0001; /* 4 mil */
    plane.epsilon_r = 4.3;

    double c = plane_capacitance(&plane);
    /* Expected: 8.854e-12 * 4.3 * 0.01 / 0.0001 = 3.81 nF */
    double expected = 8.854e-12 * 4.3 * 0.01 / 0.0001;
    assert(fabs(c - expected) < 1e-12);

    printf("  PASS: test_plane_capacitance (C=%.3f nF)\n", c*1e9);
}

/* Test L5: VNA measurement conversion */
static void test_vna_measurement(void) {
    /* For a 1 Ohm DUT at 50 Ohm system:
       S21 = Zdut / (Zdut + 25) = 1/26 = 0.03846 */
    double _Complex s21 = 1.0/(1.0+25.0) + 0.0*I;
    complex_z_t z_meas = z_from_s21_shunt(s21, 50.0);
    assert(fabs(z_meas.real - 1.0) < 0.01);

    printf("  PASS: test_vna_measurement\n");
}

/* Test L6: Complete PDN assembly */
static void test_pdn_assembly(void) {
    pdn_system_t pdn;
    pdn_system_init_default(&pdn, 1.0, 1.0);

    /* Add one MLCC bank */
    real_cap_t cap100n = cap_create(100e-9, 0.03, 0.5e-9, 16.0, "X7R", "0402");
    decap_bank_t bank;
    bank.cap_model = cap100n;
    bank.quantity = 10;
    bank.mounting_l_h = 0.5e-9;
    pdn.n_mlcc_banks = 1;
    pdn.mlcc_banks = &bank;

    /* Compute impedance at 10 MHz */
    complex_z_t z = pdn_impedance_at_freq(&pdn, 10e6);
    double mag = cz_mag(z);
    /* Should be reasonably low with 10x 100nF caps */
    assert(mag < 10.0);
    assert(mag > 0.0);

    printf("  PASS: test_pdn_assembly (|Z| at 10 MHz = %.4f Ohm)\n", mag);
}

/* Test L5: DC bias derating */
static void test_dc_bias_derating(void) {
    double c_eff = cap_dc_bias_derating(100e-9, 8.0, 16.0, "X7R");
    /* At 50% of rated V, X7R loses ~25% */
    assert(c_eff < 100e-9);
    assert(c_eff > 50e-9);

    /* C0G should have almost no derating */
    double c_c0g = cap_dc_bias_derating(100e-12, 25.0, 50.0, "C0G");
    assert(c_c0g > 95e-12);

    printf("  PASS: test_dc_bias_derating\n");
}

int main(void) {
    printf("=== PDN Impedance Core Tests ===\n");
    test_ideal_rlc();
    test_real_capacitor();
    test_series_parallel();
    test_vrm_impedance();
    test_target_impedance();
    test_resonance_detection();
    test_capacitor_library();
    test_plane_capacitance();
    test_vna_measurement();
    test_pdn_assembly();
    test_dc_bias_derating();
    printf("=== All tests passed ===\n");
    return 0;
}

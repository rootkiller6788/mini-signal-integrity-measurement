/*
 * test_crosstalk.c - Tests for mini-crosstalk-near-far-end-measure
 *
 * Assert-based tests for all core APIs.
 * Tests cover L1-L7 knowledge levels.
 *
 * Usage: make test
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "crosstalk_defs.h"
#include "coupled_tline.h"
#include "crosstalk_measure.h"
#include "tdr_analysis.h"
#include "s_parameter_utils.h"

#define TOL 1e-9
#define TOL_DB 0.01

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)

/*
 * L1: Mode impedance computation from PUL parameters
 *
 * Theorem: Z_even = sqrt((L_self+L_m)/(C_self-C_m))
 *          Z_odd  = sqrt((L_self-L_m)/(C_self+C_m))
 *
 * For a typical microstrip: L=300nH/m, C=100pF/m, k_l=k_c=0.2
 */
static void test_compute_mode_impedances(void)
{
    pul_parameters_t pul;
    mode_impedances_t modes;
    int ret;

    TEST("compute_mode_impedances");
    pul.L.l_self  = 300e-9;
    pul.L.l_mutual = 60e-9;   /* k_l = 0.2 */
    pul.C.c_self  = 100e-12;
    pul.C.c_mutual = 20e-12;  /* k_c = 0.2 */
    pul.length = 0.1;

    ret = compute_mode_impedances(&pul, &modes);
    CHECK(ret == 0, "return code");
    CHECK(modes.z_even > modes.z_odd, "Z_even > Z_odd");
    CHECK(modes.z_even > 0.0, "Z_even > 0");
    CHECK(modes.z_odd > 0.0, "Z_odd > 0");
    CHECK(fabs(modes.z_even - 67.0) < 5.0, "Z_even ~ 67 ohm (approx)");
    CHECK(fabs(modes.z_odd - 47.0) < 5.0, "Z_odd ~ 47 ohm (approx)");
}

/*
 * L1: Coupling coefficient extraction
 *
 * Theorem: k_c = C_mutual/C_self, k_l = L_mutual/L_self
 */
static void test_coupling_coefficients(void)
{
    pul_parameters_t pul;
    coupling_coefficients_t coeffs;

    TEST("coupling_coefficients");
    pul.L.l_self  = 300e-9;
    pul.L.l_mutual = 60e-9;
    pul.C.c_self  = 100e-12;
    pul.C.c_mutual = 20e-12;

    compute_coupling_coefficients(&pul, &coeffs);
    CHECK(fabs(coeffs.k_capacitive - 0.2) < TOL, "k_c = 0.2");
    CHECK(fabs(coeffs.k_inductive - 0.2) < TOL, "k_l = 0.2");
    CHECK(coeffs.dominant_type == CROSS_COUPLING_MIXED, "mixed type");
}

/*
 * L2: Velocity mismatch computation
 *
 * Theorem: For inhomogeneous media, vp_ratio != 1.0
 * For homogeneous media, vp_ratio = 1.0 exactly.
 */
static void test_velocity_mismatch(void)
{
    mode_impedances_t modes;
    double vp_ratio;

    TEST("velocity_mismatch");
    modes.vp_even = 1.5e8;  /* typical microstrip */
    modes.vp_odd  = 1.53e8; /* slightly faster for odd mode */

    vp_ratio = compute_velocity_mismatch(&modes);
    CHECK(fabs(vp_ratio - 1.02) < 0.01, "vp_ratio ~ 1.02");
}

/*
 * L3: Modal transformation
 *
 * Theorem: T * T = 2*I (transformation is self-inverse up to scaling)
 *          physical_to_modal ∘ modal_to_physical = identity
 */
static void test_modal_transformation(void)
{
    double T[4], Vm[2], Vp[2], Vm2[2];

    TEST("modal_transformation");
    T[0] = 1.0; T[1] = 1.0; T[2] = 1.0; T[3] = -1.0;

    Vp[0] = 3.0; Vp[1] = 1.0;
    physical_to_modal(T, Vp, Vm);
    /* V_even = (3+1)/2 = 2, V_odd = (3-1)/2 = 1 */
    CHECK(fabs(Vm[0] - 2.0) < TOL, "V_even = 2");
    CHECK(fabs(Vm[1] - 1.0) < TOL, "V_odd = 1");

    /* Round-trip: modal → physical → modal */
    modal_to_physical(T, Vm, Vp);
    physical_to_modal(T, Vp, Vm2);
    CHECK(fabs(Vm2[0] - Vm[0]) < TOL, "round-trip even");
    CHECK(fabs(Vm2[1] - Vm[1]) < TOL, "round-trip odd");
}

/*
 * L4: Reciprocity check
 *
 * Theorem: For passive coupled lines, S_ij = S_ji.
 */
static void test_reciprocity_check(void)
{
    s4p_matrix_t s4p;
    TEST("reciprocity_check");

    memset(&s4p, 0, sizeof(s4p));
    s4p.s31 = 0.01 + I * 0.0;
    s4p.s13 = 0.01 + I * 0.0;  /* equal → reciprocal */
    s4p.s41 = 0.005;
    s4p.s14 = 0.005;
    s4p.s21 = 0.9;
    s4p.s12 = 0.9;
    s4p.s23 = 0.0; s4p.s32 = 0.0;
    s4p.s24 = 0.0; s4p.s42 = 0.0;
    s4p.s34 = 0.0; s4p.s43 = 0.0;
    s4p.s11 = 0.0; s4p.s22 = 0.0; s4p.s33 = 0.0; s4p.s44 = 0.0;

    CHECK(check_reciprocity(&s4p, 1e-6) == 1, "reciprocal");

    /* Break reciprocity */
    s4p.s31 = 0.02;
    CHECK(check_reciprocity(&s4p, 1e-6) == 0, "not reciprocal");
}

/*
 * L5: S4P simulation produces NEXT and FEXT
 *
 * Theorem: For microstrip lines, both NEXT and FEXT are nonzero.
 * For lossless stripline, FEXT ~ 0.
 */
static void test_simulate_coupled_line_s4p(void)
{
    pul_parameters_t pul;
    s4p_matrix_t s4p;
    crosstalk_point_t point;

    TEST("simulate_coupled_line_s4p");
    pul.L.l_self  = 300e-9;
    pul.L.l_mutual = 60e-9;
    pul.C.c_self  = 100e-12;
    pul.C.c_mutual = 20e-12;
    pul.length = 0.1;
    pul.Rdc = 0.0;
    pul.Gdc = 0.0;

    simulate_coupled_line_s4p(&pul, 1e9, 50.0, &s4p);
    extract_next_fext_from_s4p(&s4p, &point, 1e-6);

    CHECK(point.next_db < 0.0, "NEXT is negative (loss)");
    CHECK(point.next_db > -100.0, "NEXT is finite");
    CHECK(point.fext_db < 0.0, "FEXT is negative");
    CHECK(point.insertion_loss_db < 2.0, "insertion loss reasonable");
}

/*
 * L5: Power-sum crosstalk
 *
 * Theorem: PSNEXT = 10*log10(sum(10^(NEXT_i/10)))
 * For a single aggressor, PSNEXT = NEXT.
 */
static void test_power_sum_crosstalk(void)
{
    double next_vals[] = {-40.0, -42.0, -38.0};
    double psnext;

    TEST("power_sum_crosstalk");
    psnext = compute_power_sum_next(next_vals, 3);
    /* Three aggressors: sum_linear ≈ 10^(-4) + 10^(-4.2) + 10^(-3.8) ≈ 2.21e-4 */
    /* PSNEXT ≈ 10*log10(2.21e-4) ≈ -36.56 dB */
    CHECK(psnext > -40.0 && psnext < -30.0, "PSNEXT reasonable");
}

/*
 * L5: Integrated Crosstalk Noise (ICN)
 */
static void test_icn(void)
{
    crosstalk_sweep_t sweep;
    integrated_crosstalk_t icn;
    crosstalk_point_t *pts;
    uint32_t n = 10;
    uint32_t i;

    TEST("integrated_crosstalk_noise");
    pts = (crosstalk_point_t *)calloc(n, sizeof(crosstalk_point_t));
    for (i = 0; i < n; i++) {
        pts[i].frequency_hz = 1e9 + (double)i * 1e8;
        pts[i].next_db = -60.0;
        pts[i].fext_db = -65.0;
    }
    sweep.num_points = n;
    sweep.freq_start_hz = 1e9;
    sweep.freq_stop_hz = 1.9e9;
    sweep.points = pts;

    compute_icn(&sweep, 1e9, 4, &icn);
    CHECK(icn.icn_next_vrms > 0.0, "ICN NEXT > 0");
    CHECK(icn.icn_fext_vrms > 0.0, "ICN FEXT > 0");
    CHECK(isfinite(icn.icn_next_vrms), "ICN NEXT finite");

    free(pts);
}

/*
 * L6: Crosstalk budget
 */
static void test_crosstalk_budget(void)
{
    crosstalk_budget_t budget;
    int ret;

    TEST("crosstalk_budget");
    init_crosstalk_budget(-40.0, 0.6, &budget); /* 60% NEXT, 40% FEXT */
    CHECK(budget.margin_next_db > -300.0, "NEXT margin set");
    CHECK(budget.margin_fext_db > -300.0, "FEXT margin set");

    ret = allocate_crosstalk(&budget, -45.0, -50.0);
    CHECK(ret == 0, "allocation OK");
    CHECK(check_crosstalk_margin(&budget) == 1, "margin positive");

    /* Exceed budget */
    ret = allocate_crosstalk(&budget, -30.0, -25.0);
    CHECK(ret == -1, "allocation exceeds budget");
    CHECK(budget.budget_exceeded == 1, "budget_exceeded flag");
}

/*
 * L7: PCIe crosstalk limits
 */
static void test_pcie_limits(void)
{
    TEST("pcie_crosstalk_limits");
    CHECK(get_pcie_crosstalk_limit(1, CROSS_NEAR_END) < -30.0, "PCIe Gen1 NEXT");
    CHECK(get_pcie_crosstalk_limit(5, CROSS_NEAR_END) < -40.0, "PCIe Gen5 NEXT");
    CHECK(get_pcie_crosstalk_limit(5, CROSS_FAR_END) < -45.0, "PCIe Gen5 FEXT");
}

/*
 * L5: FFT sanity check
 */
static void test_simple_fft(void)
{
    double complex data[8];
    int i;

    TEST("simple_fft");
    for (i = 0; i < 8; i++) data[i] = (double)i;
    simple_fft(data, 8, 0);  /* forward */
    simple_fft(data, 8, 1);  /* inverse */

    for (i = 0; i < 8; i++) {
        if (fabs(creal(data[i]) - (double)i) > 1e-12) {
            FAIL("FFT round-trip error");
            return;
        }
    }
    PASS();
}

/*
 * L2: TDR impedance profile
 */
static void test_tdr_impedance_profile(void)
{
    double waveform[100], profile_z[100], profile_dist[100];
    int i;

    TEST("tdr_impedance_profile");
    for (i = 0; i < 100; i++) {
        /* Simulate simple waveform: 0V for first half, 0.5V for second half */
        waveform[i] = (i < 50) ? 0.0 : 0.5;
    }
    compute_tdr_impedance_profile(waveform, 100, 1e-12, 1.5e8, 50.0,
                                  profile_z, profile_dist);
    /* First half = 0V: rho=0 -> Z=Z0=50. Check sample 10 */
    CHECK(profile_z[10] > 0.0 && profile_z[10] < 500.0, "Z profile valid");
}

/*
 * L5: S-to-T parameter conversion
 */
static void test_s_to_t_conversion(void)
{
    double complex s11=0.1, s21=0.9, s12=0.9, s22=0.1;
    double complex t11, t21, t12, t22;
    double complex s11b, s21b, s12b, s22b;

    TEST("s_to_t_conversion");
    CHECK(s_to_t_parameters(s11,s21,s12,s22,&t11,&t21,&t12,&t22) == 0, "S->T OK");
    CHECK(t_to_s_parameters(t11,t21,t12,t22,&s11b,&s21b,&s12b,&s22b) == 0, "T->S OK");
    CHECK(cabs(s11b - s11) < TOL, "round-trip S11");
    CHECK(cabs(s21b - s21) < TOL, "round-trip S21");
}

int main(void)
{
    printf("=== Crosstalk Measurement Tests ===\n\n");

    printf("L1 Definitions:\n");
    test_compute_mode_impedances();
    test_coupling_coefficients();

    printf("\nL2 Core Concepts:\n");
    test_velocity_mismatch();
    test_tdr_impedance_profile();

    printf("\nL3 Math Structures:\n");
    test_modal_transformation();

    printf("\nL4 Fundamental Laws:\n");
    test_reciprocity_check();

    printf("\nL5 Algorithms:\n");
    test_simulate_coupled_line_s4p();
    test_power_sum_crosstalk();
    test_icn();
    test_simple_fft();
    test_s_to_t_conversion();

    printf("\nL6 Canonical Problems:\n");
    test_crosstalk_budget();

    printf("\nL7 Applications:\n");
    test_pcie_limits();

    printf("\n=== Results: %d passed, %d failed ===\n",
           tests_passed, tests_failed);
    return (tests_failed > 0) ? 1 : 0;
}

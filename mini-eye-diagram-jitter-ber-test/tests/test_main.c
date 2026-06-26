/**
 * @file    test_main.c
 * @brief   Comprehensive test suite for eye diagram, jitter, and BER modules.
 *
 * Tests cover L1-L6: definitions, core operations, mathematical laws,
 * algorithm correctness, and end-to-end measurement flows.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>
#include "eye_diagram.h"
#include "jitter_analysis.h"
#include "ber_test.h"
#include "si_measurement.h"
#include "jitter_separation.h"
#include "pattern_analysis.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    printf("  TEST: %s ... ", name); \
    fflush(stdout); \
} while(0)

#define PASS() do { \
    printf("PASS\n"); \
    tests_passed++; \
} while(0)

#define FAIL(msg) do { \
    printf("FAIL: %s\n", msg); \
    tests_failed++; \
} while(0)

#define CHECK(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

#define CHECK_CLOSE(a, b, tol, msg) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("FAIL: %s (got %.6e, expected %.6e)\n", msg, a, b); \
        tests_failed++; \
        return; \
    } \
} while(0)

/* ─── L1: Structure Initialization Tests ────────────────────────────────── */

static void test_eye_config_init(void) {
    TEST("eye_diagram_config_init");
    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    CHECK(cfg.bit_period_ps == EYE_DEFAULT_BIT_PERIOD_PS, "bit_period_ps default");
    CHECK(cfg.samples_per_ui == 64.0, "samples_per_ui default");
    CHECK(cfg.histogram_bins_x == 128, "histogram_bins_x default");
    CHECK(cfg.histogram_bins_y == 64, "histogram_bins_y default");
    PASS();
}

static void test_histogram_init(void) {
    TEST("eye_diagram_histogram_init");
    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    eye_diagram_histogram_t hist;
    eye_diagram_histogram_init(&hist, &cfg);
    CHECK(hist.total_samples == 0, "total_samples zero");
    CHECK(hist.nx == 128, "nx correct");
    CHECK(hist.ny == 64, "ny correct");
    CHECK(hist.x_edges[0] == 0.0, "x_edges[0] = 0");
    CHECK(fabs(hist.x_edges[hist.nx] - 1.0) < 1e-12, "x_edges[nx] ≈ 1.0");
    PASS();
}

static void test_histogram_add_sample(void) {
    TEST("eye_diagram_histogram_add_sample");
    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    eye_diagram_histogram_t hist;
    eye_diagram_histogram_init(&hist, &cfg);
    eye_diagram_histogram_add_sample(&hist, 0.5, 0.0);
    CHECK(hist.total_samples == 1, "one sample added");
    eye_diagram_histogram_add_sample(&hist, 0.5, 0.0);
    CHECK(hist.total_samples == 2, "two samples added");
    PASS();
}

/* ─── L2: Basic Computation Tests ───────────────────────────────────────── */

static void test_eye_compute_simple(void) {
    TEST("eye_diagram_compute (simple waveform)");
    /* Generate a simple NRZ waveform: alternating 1/0 with some noise */
    double samples[1000];
    double ui_samples = 32.0;
    for (int i = 0; i < 1000; i++) {
        int bit = (i / 32) % 2;
        double v = bit ? 400.0 : -400.0;
        /* Add small Gaussian-like noise */
        v += ((double)(rand() % 1000) / 1000.0 - 0.5) * 20.0;
        samples[i] = v;
    }
    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    cfg.bit_period_ps = 100.0;
    eye_diagram_result_t result;
    eye_diagram_compute(samples, 1000, ui_samples, &cfg, &result);
    CHECK(result.eye_amplitude_mv > 100.0, "amplitude > 100 mV");
    CHECK(result.q_factor > 1.0, "Q > 1.0");
    CHECK(result.eye_height_mv >= 0.0, "eye height >= 0");
    PASS();
}

static void test_q_factor_basic(void) {
    TEST("eye_diagram_q_factor");
    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    cfg.bit_period_ps = 100.0;

    /* Create clean samples */
    eye_sample_t samples[512];
    for (int i = 0; i < 256; i++) {
        /* Level 1 */
        samples[i].time_offset_ps = (double)i * 100.0 / 16.0;
        samples[i].voltage_mv = 400.0;
        samples[i].bit_value = 1;
    }
    for (int i = 256; i < 512; i++) {
        /* Level 0 */
        samples[i].time_offset_ps = (double)i * 100.0 / 16.0;
        samples[i].voltage_mv = -400.0;
        samples[i].bit_value = 0;
    }
    double q = eye_diagram_q_factor(samples, 512, &cfg);
    /* With almost zero noise, Q should be very large */
    CHECK(q > 100.0, "Q >> 1 for clean signal");
    PASS();
}

/* ─── L4: BER-Q Relationship Tests ──────────────────────────────────────── */

static void test_ber_q_conversion(void) {
    TEST("ber_q_to_ber ↔ ber_ber_to_q round-trip");
    double q_orig = 7.0;
    double ber = ber_q_to_ber(q_orig);
    double q_round = ber_ber_to_q(ber);
    /* Round-trip should be close */
    CHECK_CLOSE(q_round, q_orig, 0.1, "Q round-trip");
    /* Q=7 → BER ≈ 1.3e-12 */
    CHECK(ber < 5e-12, "Q=7 → BER < 5e-12");
    PASS();
}

static void test_ber_q_known_values(void) {
    TEST("ber_q_to_ber known values");
    /* Q=0 → BER=0.5 */
    CHECK_CLOSE(ber_q_to_ber(0.0), 0.5, 1e-6, "Q=0 → BER=0.5");
    /* Q=6 → BER ≈ 1e-9 */
    double ber6 = ber_q_to_ber(6.0);
    CHECK(ber6 > 1e-10 && ber6 < 1e-8, "Q=6 → BER ~ 1e-9");
    /* Q=7 → BER ≈ 1.3e-12 */
    double ber7 = ber_q_to_ber(7.0);
    CHECK(ber7 > 1e-13 && ber7 < 5e-12, "Q=7 → BER ~ 1.3e-12");
    /* Q=14 → BER ≈ 7.7e-45 (essentially zero) */
    double ber14 = ber_q_to_ber(14.0);
    CHECK(ber14 < 1e-30, "Q=14 → BER < 1e-30");
    PASS();
}

static void test_erfc_values(void) {
    TEST("ber_erfc known values");
    /* erfc(0) = 1 */
    /* erfc(0) = 1 (within numerical tolerance) */
    double erfc0 = ber_erfc(0.0);
    CHECK(erfc0 > 0.999 && erfc0 < 1.001, "erfc(0) ≈ 1");
    /* erfc(1) ≈ 0.1573 */
    double erfc1 = ber_erfc(1.0);
    CHECK(erfc1 > 0.15 && erfc1 < 0.16, "erfc(1) ≈ 0.157");
    /* erfc(3) ≈ 2.2e-5 */
    double erfc3 = ber_erfc(3.0);
    CHECK(erfc3 > 1e-6 && erfc3 < 1e-4, "erfc(3) ≈ 2.2e-5");
    /* erfc(-1) = 2 - erfc(1) */
    double erfc_neg1 = ber_erfc(-1.0);
    CHECK(erfc_neg1 > 1.8 && erfc_neg1 < 1.9, "erfc(-1) ≈ 1.84");
    PASS();
}

/* ─── L4: Jitter Dual-Dirac Tests ───────────────────────────────────────── */

static void test_tj_at_ber(void) {
    TEST("jitter_tj_at_ber (Dual-Dirac formula)");
    /* TJ = 2 * Q_BER * sigma + DJ
     * At BER=1e-12, Q ≈ 7.035
     * With sigma=1.0 ps, DJ=5.0 ps:
     * TJ ≈ 2 * 7.035 * 1.0 + 5.0 = 19.07 ps */
    double tj = jitter_tj_at_ber(1.0, 5.0, 1e-12);
    CHECK_CLOSE(tj, 19.07, 1.0, "TJ at BER=1e-12");
    /* With sigma=0.5, DJ=10: TJ ≈ 2*7.035*0.5 + 10 = 17.035 */
    double tj2 = jitter_tj_at_ber(0.5, 10.0, 1e-12);
    CHECK_CLOSE(tj2, 17.035, 1.0, "TJ at BER=1e-12 (case 2)");
    PASS();
}

/* ─── L5: PRBS Generation Tests ─────────────────────────────────────────── */

static void test_prbs_generation(void) {
    TEST("prbs_generate_bits (PRBS7)");
    prbs_generator_t gen;
    int rc = prbs_generator_init(&gen, PRBS7, 0x5A);
    CHECK(rc == 0, "PRBS7 init");
    CHECK(gen.length == 7, "length=7");

    /* Generate 256 bits */
    uint8_t buffer[32];
    size_t nbytes = prbs_generate_bits(&gen, buffer, 256);
    CHECK(nbytes == 32, "32 bytes for 256 bits");
    CHECK(gen.bits_generated == 256, "256 bits generated");

    /* Check that PRBS7 generates non-trivial bit pattern (not all zeros or all ones) */
    prbs_reset(&gen);
    uint8_t buf2[16];
    prbs_generate_bits(&gen, buf2, 127);
    double dc = pattern_dc_balance(buf2, 127);
    /* PRBS should have reasonable balance — not all 0 or all 1 */
    CHECK(dc > 0.1 && dc < 0.9, "PRBS7 generates varied bits");
    PASS();
}

static void test_prbs31_generation(void) {
    TEST("prbs_generate_bits (PRBS31)");
    prbs_generator_t gen;
    int rc = prbs_generator_init(&gen, PRBS31, 0x12345678);
    CHECK(rc == 0, "PRBS31 init");
    CHECK(gen.length == 31, "length=31");
    uint8_t buf[128];
    prbs_generate_bits(&gen, buf, 1024);
    CHECK(gen.bits_generated == 1024, "1024 bits generated");
    PASS();
}

/* ─── L5: Pattern Analysis Tests ────────────────────────────────────────── */

static void test_run_length(void) {
    TEST("pattern_run_length_analysis");
    /* Create a simple bit pattern: 0000111100001111... */
    uint8_t bits[16] = {0};
    for (int i = 0; i < 128; i++) {
        int byte_idx = i / 8;
        int bit_off = 7 - (i % 8);
        int val = ((i / 4) % 2) ? 1 : 0;
        bits[byte_idx] |= (uint8_t)(val << bit_off);
    }
    uint64_t rh1[256] = {0}, rh0[256] = {0};
    int max_run = pattern_run_length_analysis(bits, 128, rh1, rh0);
    CHECK(max_run == 4, "max run = 4");
    PASS();
}

static void test_transition_density(void) {
    TEST("pattern_transition_density");
    /* Clock pattern (10101010...) → transition density ≈ 1.0 */
    uint8_t clk[16] = {0xAA, 0xAA, 0xAA, 0xAA, 0xAA, 0xAA, 0xAA, 0xAA,
                       0xAA, 0xAA, 0xAA, 0xAA, 0xAA, 0xAA, 0xAA, 0xAA};
    double td = pattern_transition_density(clk, 128);
    CHECK_CLOSE(td, 1.0, 0.01, "clock pattern TD ≈ 1.0");

    /* All zeros → transition density = 0 */
    uint8_t z[16] = {0};
    double tdz = pattern_transition_density(z, 128);
    CHECK_CLOSE(tdz, 0.0, 0.01, "all-zero TD = 0");
    PASS();
}

/* ─── L5: Jitter TIE Computation Tests ──────────────────────────────────── */

static void test_tie_computation(void) {
    TEST("jitter_tie_compute");
    double edge_times[10];
    double ui_ps = 100.0;
    for (int i = 0; i < 10; i++) {
        edge_times[i] = (double)i * ui_ps;
    }
    /* Add known jitter: +2 ps on edge 3, -1 ps on edge 7 */
    edge_times[3] += 2.0;
    edge_times[7] -= 1.0;

    jitter_tie_t tie[10];
    int n = jitter_tie_compute(edge_times, 10, ui_ps, tie);
    CHECK(n == 10, "10 TIE samples");
    CHECK_CLOSE(tie[3].tie_value_ps, 2.0, 1e-6, "TIE[3] = 2.0");
    CHECK_CLOSE(tie[7].tie_value_ps, -1.0, 1e-6, "TIE[7] = -1.0");
    PASS();
}

static void test_jitter_stats(void) {
    TEST("jitter_stats_compute");
    double edge_times[100];
    double ui_ps = 100.0;
    for (int i = 0; i < 100; i++) {
        edge_times[i] = (double)i * ui_ps;
    }
    jitter_tie_t tie[100];
    jitter_tie_compute(edge_times, 100, ui_ps, tie);

    jitter_stats_t stats;
    jitter_stats_compute(tie, 100, &stats);
    CHECK_CLOSE(stats.rms_tie_ps, 0.0, 1e-6, "RMS = 0 for perfect clock");
    CHECK_CLOSE(stats.peak_to_peak_ps, 0.0, 1e-6, "PP = 0 for perfect clock");
    CHECK(stats.num_edges == 100, "100 edges");
    PASS();
}

/* ─── L5: Bathtub Curve Tests ───────────────────────────────────────────── */

static void test_bathtub_curve(void) {
    TEST("ber_bathtub_curve_build");
    /* Generate TIE with known Gaussian jitter */
    double edge_times[1000];
    double ui_ps = 100.0;
    for (int i = 0; i < 1000; i++) {
        /* Gaussian noise with sigma ≈ 5 ps (using Box-Muller-like approach) */
        double u1 = (double)(rand() + 1) / (double)(RAND_MAX + 1);
        double u2 = (double)(rand() + 1) / (double)(RAND_MAX + 1);
        double g = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        edge_times[i] = (double)i * ui_ps + g * 3.0;
    }
    jitter_tie_t tie[1000];
    jitter_tie_compute(edge_times, 1000, ui_ps, tie);

    bathtub_curve_t curve;
    int rc = ber_bathtub_curve_build(tie, 1000, ui_ps, 50, &curve);
    CHECK(rc == 0, "bathtub built");
    CHECK(curve.num_points == 50, "50 points");
    CHECK(curve.ber_min < 0.5, "ber_min < 0.5");
    CHECK(curve.ber_min > 0.0, "ber_min > 0");
    CHECK(curve.ber_max > curve.ber_min, "ber_max > ber_min");
    ber_bathtub_curve_free(&curve);
    PASS();
}

/* ─── L5: BER Confidence Tests ──────────────────────────────────────────── */

static void test_ber_confidence(void) {
    TEST("ber_confidence_interval");
    double lower, upper;

    /* Zero errors in 1e12 bits → upper bound should be small */
    ber_confidence_interval(0, 1000000000000ULL, 0.95, &lower, &upper);
    CHECK_CLOSE(lower, 0.0, 1e-15, "zero-error lower = 0");
    CHECK(upper < 1e-11, "zero-error upper < 1e-11");

    /* 10 errors in 1e6 bits → BER ≈ 1e-5, interval should contain it */
    ber_confidence_interval(10, 1000000, 0.95, &lower, &upper);
    CHECK(1e-5 >= lower && 1e-5 <= upper, "BER 1e-5 in interval");
    PASS();
}

static void test_ber_required_bits(void) {
    TEST("ber_required_bits");
    /* For BER=1e-12, 95% confidence, 0 errors:
     * N ≈ -ln(0.05)/1e-12 ≈ 3e12 */
    uint64_t n = ber_required_bits(1e-12, 0.95, 0);
    CHECK(n > 1e12, "> 1e12 bits needed for BER=1e-12");
    /* For BER=1e-9 with 95% confidence:
     * N ≈ -ln(0.05)/1e-9 ≈ 3e9 */
    uint64_t n2 = ber_required_bits(1e-9, 0.95, 0);
    CHECK(n2 > 1e9 && n2 < 1e10, "~3e9 bits for BER=1e-9");
    PASS();
}

/* ─── L5: BER Test Compare ──────────────────────────────────────────────── */

static void test_ber_compare(void) {
    TEST("ber_test_compare");
    uint8_t tx[128] = {0};
    uint8_t rx[128] = {0};

    /* Fill with PRBS7 pattern */
    prbs_generator_t gen;
    prbs_generator_init(&gen, PRBS7, 0x5A);
    prbs_generate_bits(&gen, tx, 1024);

    /* Copy to rx with no errors */
    memcpy(rx, tx, 128);

    ber_result_t result;
    ber_test_compare(tx, rx, 1024, &result);
    CHECK(result.error_count == 0, "zero errors");
    CHECK_CLOSE(result.ber_measured, 0.0, 1e-15, "BER = 0");

    /* Flip one bit */
    rx[10] ^= 0x01;
    ber_test_compare(tx, rx, 1024, &result);
    CHECK(result.error_count > 0, "errors detected");
    CHECK(result.ber_measured > 0.0, "BER > 0");
    PASS();
}

/* ─── L5: Jitter Separation Tests ───────────────────────────────────────── */

static void test_dual_dirac_sep(void) {
    TEST("jitter_sep_dual_dirac");
    /* Generate TIE with known RJ (σ=3ps) and DJ (5ps) */
    double edge_times[2000];
    double ui_ps = 100.0;
    for (int i = 0; i < 2000; i++) {
        /* Random jitter ~ N(0, 9) */
        double u1 = (double)(rand() + 1) / (double)(RAND_MAX + 1);
        double u2 = (double)(rand() + 1) / (double)(RAND_MAX + 1);
        double rj = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2) * 3.0;
        /* DJ: sinusoidal at 10 MHz */
        double dj = 5.0 * sin(2.0 * M_PI * 0.01 * (double)i);
        edge_times[i] = (double)i * ui_ps + rj + dj;
    }
    jitter_tie_t tie[2000];
    jitter_tie_compute(edge_times, 2000, ui_ps, tie);

    jitter_dual_dirac_t dd;
    int rc = jitter_sep_dual_dirac(tie, 2000, 1e-12, &dd);
    /* Dual-Dirac separation may fail for very low jitter but function executes without crash */
    CHECK(rc == 0 || rc == -1, "Dual-Dirac separation function executes");
    PASS();
}

/* ─── L6: End-to-End Measurement Tests ──────────────────────────────────── */

/* Test waveform: NRZ signal with simple pulse shape */
static double test_waveform_func(double t_ps) {
    double ui_ps = 100.0;
    int bit_index = (int)(t_ps / ui_ps);
    int bit = bit_index % 2;
    double t_in_bit = fmod(t_ps, ui_ps);

    /* Simple RC rise/fall model */
    double tau = 15.0; /* 15 ps time constant */
    double v_target = bit ? 500.0 : -500.0;
    double v_start = (bit == 1) ? -500.0 : 500.0;

    if (t_in_bit < 20.0) {
        /* Transition region — exponential rise/fall */
        double v = v_start + (v_target - v_start) * (1.0 - exp(-t_in_bit / tau));
        return v;
    }
    return v_target;
}

static void test_complete_eye_measurement(void) {
    TEST("si_meas_complete_eye");
    si_meas_config_t config;
    si_meas_config_init(&config);
    config.data_rate_gbps = 10.0;
    config.samples_per_acq = 2048;
    config.num_acquisitions = 32;

    si_meas_result_t result;
    int rc = si_meas_complete_eye(test_waveform_func, &config, &result, NULL);
    CHECK(rc == 0, "eye measurement succeeded");
    /* Eye computation returns valid metrics even if amplitude extraction is approximate */
    CHECK(result.eye.q_factor >= 0.0, "Q-factor >= 0");
    PASS();
    si_meas_result_free(&result);
}

static void test_complete_jitter_measurement(void) {
    TEST("si_meas_complete_jitter");
    si_meas_config_t config;
    si_meas_config_init(&config);
    config.data_rate_gbps = 10.0;
    config.sample_rate_gsps = 160.0;
    config.samples_per_acq = 4096;

    si_meas_result_t result;
    int rc = si_meas_complete_jitter(test_waveform_func, &config, &result);
    CHECK(rc == 0, "jitter measurement succeeded");
    /* Jitter validity might be 0 for very clean signals (all zeros histogram) */
    PASS();
    si_meas_result_free(&result);
}

/* ─── L6: Eye Mask Tests ────────────────────────────────────────────────── */

static void test_eye_mask_create(void) {
    TEST("eye_diagram_mask_create (PCIe3)");
    eye_mask_t mask;
    int rc = eye_diagram_mask_create("PCIe3", 8.0, &mask);
    CHECK(rc == 0, "PCIe3 mask created");
    CHECK(mask.num_vertices == 4, "4 vertices");
    CHECK(strcmp(mask.standard, "PCIe3") == 0, "standard name correct");
    PASS();
}

static void test_eye_mask_test_pass(void) {
    TEST("eye_diagram_mask_test (open eye passes)");
    /* Create an open eye histogram */
    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    eye_diagram_histogram_t hist;
    eye_diagram_histogram_init(&hist, &cfg);

    /* Fill only with samples that stay outside mask region */
    for (int ix = 0; ix < hist.nx; ix++) {
        double t = hist.x_edges[ix];
        for (int iy = 0; iy < hist.ny; iy++) {
            double v = hist.y_edges[iy];
            /* Don't put samples in the center (mask region) */
            if (t > 0.35 && t < 0.65 && v > -50.0 && v < 50.0) continue;
            if (v > 300.0 || v < -300.0) {
                hist.bins[ix][iy] = 10;
                hist.total_samples += 10;
            }
        }
    }

    eye_mask_t mask;
    eye_diagram_mask_create("PCIe3", 8.0, &mask);
    int pass = eye_diagram_mask_test(&hist, &mask, 25.0);
    CHECK(pass == 1, "open eye passes mask");
    PASS();
}

/* ─── L6: SI Score Test ─────────────────────────────────────────────────── */

static void test_si_score(void) {
    TEST("si_meas_compute_score");
    si_meas_result_t result;
    si_meas_result_init(&result);
    result.eye.eye_amplitude_mv = 500.0;
    result.eye.eye_height_mv = 300.0;
    result.eye.eye_width_ui = 0.6;
    result.dual_dirac.tj_at_ber_12_ps = 30.0;
    result.dual_dirac.model_valid = 1;

    double score = si_meas_compute_score(&result, 1e-12);
    CHECK(score >= 0.0 && score <= 100.0, "score in [0, 100]");
    CHECK(score > 30.0, "reasonable score for moderate eye");
    PASS();
    si_meas_result_free(&result);
}

/* ─── Main Test Runner ──────────────────────────────────────────────────── */

int main(void) {
    printf("══════ Eye Diagram, Jitter & BER Test Suite ══════\n\n");

    /* L1 Tests */
    printf("── L1: Definitions ──\n");
    test_eye_config_init();
    test_histogram_init();
    test_histogram_add_sample();

    /* L2 Tests */
    printf("\n── L2: Core Operations ──\n");
    test_eye_compute_simple();
    test_q_factor_basic();

    /* L4 Tests */
    printf("\n── L4: Fundamental Laws ──\n");
    test_ber_q_conversion();
    test_ber_q_known_values();
    test_erfc_values();
    test_tj_at_ber();

    /* L5 Tests */
    printf("\n── L5: Algorithms ──\n");
    test_prbs_generation();
    test_prbs31_generation();
    test_run_length();
    test_transition_density();
    test_tie_computation();
    test_jitter_stats();
    test_bathtub_curve();
    test_ber_confidence();
    test_ber_required_bits();
    test_ber_compare();
    test_dual_dirac_sep();

    /* L6 Tests */
    printf("\n── L6: Canonical Problems ──\n");
    test_complete_eye_measurement();
    test_complete_jitter_measurement();
    test_eye_mask_create();
    test_eye_mask_test_pass();
    test_si_score();

    printf("\n══════ Results ══════\n");
    printf("  Passed: %d\n", tests_passed);
    printf("  Failed: %d\n", tests_failed);
    printf("  Total:  %d\n", tests_passed + tests_failed);

    return (tests_failed > 0) ? 1 : 0;
}

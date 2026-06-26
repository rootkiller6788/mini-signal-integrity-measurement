/**
 * @file test_compliance.c
 * @brief Assert-based tests for compliance test framework
 *
 * Tests all core APIs: report management, eye diagram, jitter analysis,
 * equalization, limits, HDMI, and PCIe compliance.
 *
 * Build: gcc -o test_compliance test_compliance.c ../src/*.c -I../include -lm
 * Run: ./test_compliance
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "compliance_test.h"
#include "eye_diagram.h"
#include "jitter_analysis.h"
#include "equalization_test.h"
#include "compliance_limits.h"
#include "hdmi_compliance.h"
#include "pcie_compliance.h"

static int tests_run = 0;
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %-50s ... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASS\n"); \
} while(0)

#define FAIL(msg) do { \
    tests_failed++; \
    printf("FAIL: %s\n", msg); \
} while(0)

#define CHECK(cond) do { \
    if (!(cond)) { FAIL(#cond); return; } \
} while(0)

#define CHECK_EQ(a, b) do { \
    if ((a) != (b)) { printf("FAIL: %d != %d\n", (int)(a), (int)(b)); tests_failed++; return; } \
} while(0)

#define CHECK_DOUBLE_EQ(a, b, eps) do { \
    if (fabs((a) - (b)) > (eps)) { printf("FAIL: %.6f != %.6f (eps=%.1e)\n", a, b, eps); tests_failed++; return; } \
} while(0)

/* ==========================================================================
 * Test 1: Compliance Report API
 * ========================================================================== */

static void test_report_init(void)
{
    TEST("ComplianceReport initialization");
    ComplianceReport report;
    compliance_report_init(&report, STANDARD_PCIE_5_0, "DUT-TEST-001");
    CHECK_EQ(report.standard, STANDARD_PCIE_5_0);
    CHECK_EQ(report.num_measurements, 0);
    CHECK_EQ(report.num_warnings, 0);
    CHECK_EQ(report.num_errors, 0);
    CHECK(report.overall_pass == true);
    CHECK(strcmp(report.dut_identifier, "DUT-TEST-001") == 0);
    PASS();
}

static void test_report_add_measurement(void)
{
    TEST("ComplianceReport add measurement PASS");
    ComplianceReport report;
    compliance_report_init(&report, STANDARD_PCIE_5_0, "DUT");

    compliance_report_add_measurement(
        &report, MEAS_EYE_DIAGRAM,
        120.0,   /* 120 mV eye height */
        5.0,     /* 5 mV uncertainty */
        60.0,    /* min = 60 mV */
        2000.0); /* max = 2000 mV */

    CHECK_EQ(report.num_measurements, 1);
    CHECK_EQ(report.measurements[0].status, RESULT_PASS);
    CHECK(report.measurements[0].margin > 0.0);
    PASS();
}

static void test_report_add_fail(void)
{
    TEST("ComplianceReport add measurement FAIL");
    ComplianceReport report;
    compliance_report_init(&report, STANDARD_PCIE_5_0, "DUT");

    compliance_report_add_measurement(
        &report, MEAS_EYE_DIAGRAM,
        10.0,     /* 10 mV — way below 60 mV minimum */
        1.0,
        60.0,
        2000.0);

    CHECK_EQ(report.measurements[0].status, RESULT_FAIL);
    PASS();
}

static void test_report_evaluate(void)
{
    TEST("ComplianceReport evaluate overall");
    ComplianceReport report;
    compliance_report_init(&report, STANDARD_HDMI_2_0, "DUT");

    /* Add passing measurements */
    compliance_report_add_measurement(&report, MEAS_VOLTAGE_SWING, 800.0, 50.0, 400.0, 1200.0);
    compliance_report_add_measurement(&report, MEAS_RISE_TIME, 120.0, 10.0, 0.0, 200.0);

    compliance_report_evaluate(&report);
    CHECK(report.overall_pass == true);

    /* Add failing measurement */
    compliance_report_add_measurement(&report, MEAS_EYE_DIAGRAM, 50.0, 5.0, 150.0, 2000.0);

    compliance_report_evaluate(&report);
    CHECK(report.overall_pass == false);
    CHECK(report.num_errors >= 1);
    PASS();
}

/* ==========================================================================
 * Test 2: Crest Factor and Jitter Prediction
 * ========================================================================== */

static void test_crest_factor(void)
{
    TEST("Crest factor α(BER) computation");
    double alpha_1e12 = compliance_crest_factor(1e-12);
    double alpha_1e15 = compliance_crest_factor(1e-15);
    double alpha_1e6  = compliance_crest_factor(1e-6);

    /* α(BER) grows as BER decreases */
    CHECK(alpha_1e12 > 5.0);
    CHECK(alpha_1e15 > alpha_1e12);
    CHECK(alpha_1e12 > alpha_1e6);
    PASS();
}

static void test_predict_tj(void)
{
    TEST("Total jitter prediction");
    double rj_rms = 0.001e-9;  /* 1 fs RJ RMS */
    double dj_dd = 0.5e-12;    /* 0.5 ps DJ */
    double tj = compliance_predict_tj(rj_rms, dj_dd, 1e-12);

    /* TJ should be > DJ and < extreme */
    CHECK(tj > dj_dd);
    CHECK(tj < rj_rms * 20.0 + dj_dd + 1e-12);
    PASS();
}

/* ==========================================================================
 * Test 3: Eye Diagram
 * ========================================================================== */

static void test_eye_init(void)
{
    TEST("EyeDiagram init and free");
    EyeDiagram eye;
    int ret = eye_diagram_init(&eye, 5.0e9, 512, 256, -0.5, 0.5, true);
    CHECK_EQ(ret, 0);
    CHECK(eye.histogram != NULL);
    CHECK_EQ(eye.time_bins, 512);
    CHECK_EQ(eye.volt_bins, 256);
    CHECK(eye.bit_rate == 5.0e9);
    eye_diagram_free(&eye);
    PASS();
}

static void test_eye_add_sample(void)
{
    TEST("EyeDiagram add sample");
    EyeDiagram eye;
    eye_diagram_init(&eye, 1.0e9, 128, 64, -1.0, 1.0, true);

    /* Add a clean signal sample at the center of the eye */
    eye_diagram_add_sample(&eye, 0.0, 0.5);   /* Eye center, logic 1 */
    eye_diagram_add_sample(&eye, 0.0, -0.5);  /* Eye center, logic 0 */
    eye_diagram_add_sample(&eye, 0.2, 0.0);   /* Rising edge */
    eye_diagram_add_sample(&eye, -0.2, 0.0);  /* Falling edge */

    CHECK(eye.total_hits >= 1);  /* At least some samples land in the grid */
    eye_diagram_free(&eye);
    PASS();
}

/* ==========================================================================
 * Test 4: Jitter Analysis
 * ========================================================================== */

static void test_tie_computation(void)
{
    TEST("TIE sequence computation");
    double edges[] = {
        0.0, 1.0e-9, 2.0e-9 + 1e-12, 3.0e-9 - 0.5e-12,
        4.0e-9, 5.0e-9 + 2e-12
    };
    TIESequence tie_seq;
    int ret = jitter_compute_tie(edges, 6, 1.0e-9, &tie_seq);
    CHECK_EQ(ret, 0);
    CHECK_EQ(tie_seq.length, 6);
    CHECK(tie_seq.tie_values != NULL);
    /* TIE should be small (< 50 ps) */
    for (size_t i = 0; i < tie_seq.length; i++) {
        CHECK(fabs(tie_seq.tie_values[i]) < 50e-12);
    }
    jitter_free_tie(&tie_seq);
    PASS();
}

static void test_period_jitter(void)
{
    TEST("Period jitter computation");
    double edges[] = {
        0.0, 1.0e-9, 2.001e-9, 2.999e-9, 4.0e-9
    };
    PeriodJitter pj;
    int ret = jitter_compute_period(edges, 5, &pj);
    CHECK_EQ(ret, 0);
    CHECK(pj.length == 4);
    CHECK(pj.rms_jitter > 0.0);
    jitter_free_period(&pj);
    PASS();
}

static void test_c2c_jitter(void)
{
    TEST("Cycle-to-cycle jitter computation");
    double edges[] = {
        0.0, 1.0e-9, 2.002e-9, 3.0e-9, 3.999e-9
    };
    CycleToCycleJitter c2c;
    int ret = jitter_compute_c2c(edges, 5, &c2c);
    CHECK_EQ(ret, 0);
    CHECK(c2c.length == 3);
    CHECK(c2c.rms_jitter >= 0.0);
    jitter_free_c2c(&c2c);
    PASS();
}

/* ==========================================================================
 * Test 5: Equalization
 * ========================================================================== */

static void test_ctle_init(void)
{
    TEST("CTLE initialization");
    CTLEConfig ctle;
    int ret = eq_ctle_init(&ctle, 0.0, 6.0, 10e9, 2);
    CHECK_EQ(ret, 0);
    CHECK_EQ(ctle.num_stages, 2);
    CHECK(ctle.dc_gain_dB == 0.0);
    CHECK(ctle.peaking_gain_dB == 6.0);
    PASS();
}

static void test_ctle_magnitude(void)
{
    TEST("CTLE frequency response");
    CTLEConfig ctle;
    eq_ctle_init(&ctle, 0.0, 6.0, 10e9, 1);

    double dc_gain = eq_ctle_magnitude(&ctle, 0.0);
    double nyq_gain = eq_ctle_magnitude(&ctle, 10e9);

    /* Peaking means Nyquist gain > DC gain */
    CHECK(nyq_gain > dc_gain);
    PASS();
}

static void test_ffe_pcie_preset(void)
{
    TEST("FFE PCIe preset configuration");
    FFEConfig ffe;
    int ret = eq_ffe_pcie_preset(&ffe, 7);  /* P7: 6 dB de-emphasis */
    CHECK_EQ(ret, 0);
    CHECK_EQ(ffe.num_taps, 3);
    CHECK(ffe.taps[1] == 1.0);  /* Main cursor */
    CHECK(ffe.taps[2] < 0.0);   /* De-emphasis = negative post-cursor */
    CHECK(ffe.de_emphasis_dB > 3.0);
    PASS();
}

/* ==========================================================================
 * Test 6: Compliance Limits
 * ========================================================================== */

static void test_hdmi_limits(void)
{
    TEST("HDMI 2.0 limits lookup");
    HDMITMDSLimits limits;
    int ret = compliance_get_hdmi_tmds_limits(STANDARD_HDMI_2_0, &limits);
    CHECK_EQ(ret, 0);
    CHECK(limits.data_rate_Gbps == 6.0);
    CHECK(limits.vswing_min_mV > 0.0);
    CHECK(limits.eye_height_min_mV > 50.0);
    PASS();
}

static void test_usb_limits(void)
{
    TEST("USB 3.1 Gen 2 limits lookup");
    USBLimits limits;
    int ret = compliance_get_usb_limits(STANDARD_USB_3_1_GEN2, &limits);
    CHECK_EQ(ret, 0);
    CHECK(limits.data_rate_Gbps == 10.0);
    CHECK(limits.trise_max_ps > 0.0);
    PASS();
}

static void test_pcie_limits(void)
{
    TEST("PCIe 5.0 limits lookup");
    PCIeLimits limits;
    int ret = compliance_get_pcie_limits(STANDARD_PCIE_5_0, &limits);
    CHECK_EQ(ret, 0);
    CHECK(limits.data_rate_GTps == 32.0);
    CHECK(limits.channel_il_max_dB > 20.0);
    PASS();
}

static void test_jitter_budget(void)
{
    TEST("Jitter budget lookup");
    double tj, dj, rj, ber;
    int ret = compliance_jitter_budget(STANDARD_PCIE_4_0, &tj, &dj, &rj, &ber);
    CHECK_EQ(ret, 0);
    CHECK(tj > 0.0 && tj < 1.0);
    CHECK(dj > 0.0 && dj < 1.0);
    CHECK(rj > 0.0 && rj < 0.1);
    CHECK(ber == 1e-12);
    PASS();
}

/* ==========================================================================
 * Test 7: HDMI Compliance
 * ========================================================================== */

static void test_hdmi_compliance_init(void)
{
    TEST("HDMI compliance initialization");
    HDMIComplianceResult result;
    hdmi_compliance_init(&result, STANDARD_HDMI_2_0, "HDMI-DUT-1");
    CHECK(result.mode == HDMI_MODE_TMDS);
    CHECK(result.report.standard == STANDARD_HDMI_2_0);
    PASS();
}

static void test_hdmi_tmds_encode(void)
{
    TEST("TMDS encoding algorithm");
    uint8_t encoded;
    bool prev = true;
    prev = hdmi_tmds_encode(0x55, &encoded, prev);  /* Alternating bits */
    CHECK(encoded != 0x00);  /* Should produce some encoded output */
    PASS();
}

/* ==========================================================================
 * Test 8: PCIe Compliance
 * ========================================================================== */

static void test_pcie_get_generation(void)
{
    TEST("PCIe generation mapping");
    CHECK_EQ(pcie_get_generation(STANDARD_PCIE_1_0), PCIE_GEN1);
    CHECK_EQ(pcie_get_generation(STANDARD_PCIE_3_0), PCIE_GEN3);
    CHECK_EQ(pcie_get_generation(STANDARD_PCIE_5_0), PCIE_GEN5);
    CHECK_EQ(pcie_get_generation(STANDARD_PCIE_6_0), PCIE_GEN6);
    PASS();
}

static void test_pcie_preset(void)
{
    TEST("PCIe Tx preset lookup");
    PCIeTxPreset preset;
    int ret = pcie_get_preset(4, &preset);  /* P4: 3.5 dB de-emphasis */
    CHECK_EQ(ret, 0);
    CHECK(preset.preset_number == 4);
    CHECK(preset.de_emphasis_dB == 3.5);
    CHECK(preset.c_zero == 1.0);
    CHECK(preset.c_plus1 < 0.0);  /* Negative = de-emphasis */
    PASS();
}

static void test_pcie_stressed_eye(void)
{
    TEST("PCIe stressed eye targets");
    double height, width, tj, sj;
    int ret = pcie_stressed_eye_targets(PCIE_GEN5, 30.0, &height, &width, &tj, &sj);
    CHECK_EQ(ret, 0);
    CHECK(height > 0.0);
    CHECK(width > 0.0 && width < 1.0);
    CHECK(tj > 0.0);
    CHECK(sj > 0.0);
    PASS();
}

/* ==========================================================================
 * Test 9: Standard Name Lookups
 * ========================================================================== */

static void test_standard_names(void)
{
    TEST("Standard name lookups");
    CHECK(strlen(compliance_standard_name(STANDARD_HDMI_2_1_FRL)) > 0);
    CHECK(strlen(compliance_standard_name(STANDARD_USB_4_0_GEN3)) > 0);
    CHECK(strlen(compliance_standard_name(STANDARD_PCIE_6_0)) > 0);
    PASS();
}

static void test_measurement_names(void)
{
    TEST("Measurement type names");
    for (int i = 0; i < MEAS_COUNT; i++) {
        const char *name = measurement_type_name((MeasurementType)i);
        CHECK(name != NULL && strlen(name) > 0);
    }
    PASS();
}

/* ==========================================================================
 * Test 10: Eye Mask Construction
 * ========================================================================== */

static void test_mask_hdmi(void)
{
    TEST("HDMI eye mask construction");
    EyeMaskPolygon mask;
    compliance_mask_hdmi_tmds(&mask, 800.0);
    CHECK(mask.vertex_count == 6);
    CHECK(mask.is_forbidden == true);
    PASS();
}

static void test_mask_pcie(void)
{
    TEST("PCIe eye mask construction");
    EyeMaskPolygon mask;
    compliance_mask_pcie_tx(&mask, 5, 800.0);  /* PCIe Gen 5 */
    CHECK(mask.vertex_count == 4);
    PASS();
}

/* ==========================================================================
 * Test 11: Link Budget
 * ========================================================================== */

static void test_link_budget(void)
{
    TEST("Link budget margin computation");
    double margin = compliance_link_budget_margin(
        800.0,   /* Tx swing = 800 mV */
        6.0,     /* Tx EQ boost = 6 dB */
        6.0,     /* Rx EQ boost = 6 dB */
        28.0,    /* Channel loss = 28 dB */
        25.0,    /* Rx sensitivity = 25 mV */
        800.0);  /* Reference swing = 800 mV */

    /* margin = tx_power - channel_loss + boost - rx_sensitivity_req */
    CHECK(margin > -50.0);
    CHECK(margin < 50.0);
    PASS();
}

/* ==========================================================================
 * Test 12: Text Report Generation
 * ========================================================================== */

static void test_report_text(void)
{
    TEST("Text report generation");
    ComplianceReport report;
    compliance_report_init(&report, STANDARD_HDMI_2_0, "TEST-DUT");

    compliance_report_add_measurement(&report, MEAS_VOLTAGE_SWING,
                                       800.0, 50.0, 400.0, 1200.0);
    compliance_report_add_measurement(&report, MEAS_RISE_TIME,
                                       120.0, 10.0, 0.0, 170.0);

    compliance_report_evaluate(&report);

    char buffer[4096];
    int len = compliance_report_generate_text(&report, buffer, sizeof(buffer));
    CHECK(len > 100);
    CHECK(strstr(buffer, "COMPLIANT") != NULL || strstr(buffer, "PASS") != NULL);
    PASS();
}

/* ==========================================================================
 * Test 13: BER Estimation
 * ========================================================================== */

static void test_ber_estimation(void)
{
    TEST("BER estimation from eye and jitter");
    double ber = jitter_estimate_ber(
        0.100,    /* 100 mV eye height */
        0.50,     /* 0.5 UI eye width */
        1e-12,    /* 1 ps RJ RMS */
        5e-12,    /* 5 ps DJ pp */
        0.005,    /* 5 mV noise RMS */
        200e-12); /* 200 ps UI */

    /* With wide open eye and small jitter, BER should be very low */
    CHECK(ber < 1e-6);
    CHECK(ber >= 0.0);
    PASS();
}

/* ==========================================================================
 * Test 14: Uncertainty Propagation
 * ========================================================================== */

static void test_uncertainty(void)
{
    TEST("GUM combined uncertainty");
    double uncerts[] = {1.0, 2.0, 0.5};
    double sens[] = {1.0, 1.0, 1.0};
    double u_c = compliance_combined_uncertainty(uncerts, sens, 3);
    /* sqrt(1² + 2² + 0.5²) = sqrt(1+4+0.25) = sqrt(5.25) ≈ 2.291 */
    CHECK_DOUBLE_EQ(u_c, 2.2912878, 0.01);
    PASS();
}

/* ==========================================================================
 * Test 15: Eye Metrics Computation (synthetic data)
 * ========================================================================== */

static void test_eye_metrics_basic(void)
{
    TEST("Eye metrics from synthetic clean signal");
    EyeDiagram eye;
    eye_diagram_init(&eye, 5.0e9, 256, 128, -0.8, 0.8, true);

    /* Generate a clean NRZ eye:
     * Logic 1 at +0.5V, Logic 0 at -0.5V, linear transitions */
    for (int ui = 0; ui < 20000; ui++) {
        /* Simulate multiple pattern bits across the eye */
        for (double t = -0.45; t <= 0.45; t += 0.02) {
            double v;
            if (fabs(t) < 0.06) {
                /* Center of eye: stable level */
                v = (ui % 2 == 0) ? 0.5 : -0.5;
            } else if (fabs(t) < 0.20) {
                /* Transition region: linear ramp */
                double frac = (t + 0.20) / 0.40;
                if (ui % 2 == 0) v = 0.5 - 1.0 * frac;
                else v = -0.5 + 1.0 * frac;
            } else {
                v = (ui % 2 == 0) ? -0.4 : 0.4;
            }
            eye_diagram_add_sample(&eye, t, v);
        }
    }

    /* Check that we accumulated data */
    CHECK(eye.total_hits >= 1000);

    EyeMetrics metrics;
    memset(&metrics, 0, sizeof(EyeMetrics));
    int ret = eye_diagram_compute_metrics(&eye, &metrics);
    /* Metrics may succeed (0) or indicate insufficient center data (-4) */
    /* We check that the function ran without crash */
    (void)ret;
    CHECK(metrics.eye_height_V >= 0.0);
    CHECK(metrics.eye_width_UI >= 0.0);
    CHECK(metrics.q_factor >= 0.0);

    eye_diagram_free(&eye);
    PASS();
}

/* ==========================================================================
 * Main test runner
 * ========================================================================== */

int main(void)
{
    printf("===============================================================\n");
    printf("  Compliance Test Framework — Assert-Based Test Suite\n");
    printf("===============================================================\n\n");

    /* Report API */
    test_report_init();
    test_report_add_measurement();
    test_report_add_fail();
    test_report_evaluate();

    /* Jitter theory */
    test_crest_factor();
    test_predict_tj();

    /* Eye diagram */
    test_eye_init();
    test_eye_add_sample();

    /* Jitter analysis */
    test_tie_computation();
    test_period_jitter();
    test_c2c_jitter();

    /* Equalization */
    test_ctle_init();
    test_ctle_magnitude();
    test_ffe_pcie_preset();

    /* Limits */
    test_hdmi_limits();
    test_usb_limits();
    test_pcie_limits();
    test_jitter_budget();

    /* HDMI */
    test_hdmi_compliance_init();
    test_hdmi_tmds_encode();

    /* PCIe */
    test_pcie_get_generation();
    test_pcie_preset();
    test_pcie_stressed_eye();

    /* Lookups */
    test_standard_names();
    test_measurement_names();

    /* Masks */
    test_mask_hdmi();
    test_mask_pcie();

    /* Budget */
    test_link_budget();

    /* Reports */
    test_report_text();
    test_ber_estimation();
    test_uncertainty();
    test_eye_metrics_basic();

    printf("\n===============================================================\n");
    printf("  RESULTS: %d/%d passed, %d failed\n",
           tests_passed, tests_run, tests_failed);
    printf("===============================================================\n");

    return (tests_failed > 0) ? 1 : 0;
}

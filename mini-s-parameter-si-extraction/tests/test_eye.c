#include "eye_diagram.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>

static int tr = 0, tp = 0;
#define T(n) do{tr++;printf("  TEST: %s ... ",n);}while(0)
#define P() do{tp++;printf("PASSED\n");}while(0)

static void test_eye_config_init(void) {
    T("Eye config init");
    eye_config_t cfg;
    eye_config_init(&cfg, 10e9);
    assert(cfg.bit_rate_bps == 10e9);
    assert(cfg.ui_s > 0.0);
    assert(cfg.samples_per_ui == 32);
    P();
}

static void test_ber_from_qfactor(void) {
    T("BER from Q-factor");
    double ber = eye_ber_from_qfactor(7.0);
    assert(ber < 1e-11);  /* Q=7 => BER ~ 1.3e-12 */
    P();
}

static void test_qfactor_from_histogram(void) {
    T("Q-factor from histogram");
    double high[100], low[100];
    for (int i = 0; i < 100; i++) { high[i] = 1.0; low[i] = 0.0; }
    double q = eye_qfactor_from_histogram(high, low, 100);
    assert(q > 10.0);
    P();
}

static void test_total_jitter(void) {
    T("Total jitter at BER=1e-12");
    double tj = eye_total_jitter(1e-12, 5e-12, 1e-12);
    assert(tj > 0.0);
    P();
}

static void test_mask_standard(void) {
    T("Standard eye mask retrieval");
    eye_mask_t m = eye_mask_get_standard("PCIe_Gen3");
    assert(m.x1_ui > 0.0);
    m = eye_mask_get_standard("USB3_5G");
    assert(m.x1_ui > 0.0);
    m = eye_mask_get_standard("HDMI_2_1");
    assert(m.x1_ui > 0.0);
    P();
}

static void test_jitter_decomposition(void) {
    T("Jitter decomposition");
    double tie[100];
    for (int i = 0; i < 100; i++) tie[i] = (i % 2 == 0) ? 1e-12 : -1e-12;
    double rj, dj, dcd;
    eye_jitter_decomposition(tie, 100, &rj, &dj, &dcd);
    assert(rj >= 0.0);
    assert(dj >= 0.0);
    P();
}

int main(void) {
    printf("=== Eye Diagram Tests ===\n\n");
    test_eye_config_init();
    test_ber_from_qfactor();
    test_qfactor_from_histogram();
    test_total_jitter();
    test_mask_standard();
    test_jitter_decomposition();
    printf("\n=== Results: %d/%d tests passed ===\n", tp, tr);
    return (tp == tr) ? 0 : 1;
}

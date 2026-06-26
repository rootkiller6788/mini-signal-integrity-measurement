/**
 * @file test_sparam.c
 * @brief Tests for S-parameter mixed-mode transformation and analysis
 */
#include "dp_skew_defs.h"
#include "dp_skew_sparam.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

extern void dp_sparam_se_to_mixed_mode(const double complex se_sparam[16],
                                        double complex mm_sparam[16]);
extern double dp_sparam_scd21_db(const double complex mm_sparam[16],
                                  double freq_ghz);
extern int dp_sparam_insertion_loss(const dp_sparam_matrix_t *sparam,
                                     double *il_db);
extern int dp_sparam_return_loss(const dp_sparam_matrix_t *sparam,
                                  double *rl_db);
extern int dp_sparam_deembed_fixture(dp_sparam_matrix_t *sparam,
                                      double fixture_delay_ps);
extern int dp_sparam_extract_z_diff(const dp_sparam_matrix_t *sparam,
                                     double *z_diff_out);
extern int dp_sparam_extract_skew_from_phase(const dp_sparam_matrix_t *sparam,
                                              dp_skew_result_t *result);
extern int dp_sparam_skew_from_mode_conversion(const dp_sparam_matrix_t *sparam,
                                                dp_skew_result_t *result);

/* ---- Test SE to mixed-mode transformation (identity check) ---- */
static int test_se_to_mm_identity(void)
{
    /* Perfect matched differential pair: SDD21=1, others=0 */
    /* Single-ended matrix for ideal diff pair:
     * Ports: P1 N1 P2 N2
     * All matched (Sii=0), all transmission=1 */
    double complex se[16] = {0};
    /* S21 = S12 = 1 (thru), all others 0 */
    se[0*4+2] = 1.0; /* P1->P2 */
    se[2*4+0] = 1.0; /* P2->P1 */
    se[1*4+3] = 1.0; /* N1->N2 */
    se[3*4+1] = 1.0; /* N2->N1 */

    double complex mm[16];
    dp_sparam_se_to_mixed_mode(se, mm);

    /* SDD21 (diff->diff, row1 col1) should be 1 */
    double complex sdd21 = mm[1*4+0];
    assert(fabs(cabs(sdd21) - 1.0) < 1e-10);

    /* Mode conversion should be zero */
    double complex scd21 = mm[2*4+1];
    assert(cabs(scd21) < 1e-10);

    return 0;
}

/* ---- Test SCD21 for skewed pair ---- */
static int test_scd21_skewed(void)
{
    /* Introduce a phase difference between P and N to simulate skew */
    double complex se[16] = {0};
    double phase_p = 0.0;
    double phase_n = 0.5; /* Phase difference -> mode conversion */

    se[0*4+2] = cos(phase_p) + I * sin(phase_p);
    se[2*4+0] = cos(phase_p) - I * sin(phase_p); /* S12 = conj(S21) for passive */
    se[1*4+3] = cos(phase_n) + I * sin(phase_n);
    se[3*4+1] = cos(phase_n) - I * sin(phase_n);

    double complex mm[16];
    dp_sparam_se_to_mixed_mode(se, mm);

    /* SCD21 should be non-zero due to phase skew */
    double scd21_db = dp_sparam_scd21_db(mm, 1.0);
    assert(scd21_db > -200.0); /* Should not be -? */

    return 0;
}

/* ---- Test insertion loss computation ---- */
static int test_insertion_loss(void)
{
    dp_sparam_matrix_t sparam;
    dp_sparam_4port_t points[3];
    double freqs[3] = {1.0, 2.0, 3.0};

    /* SDD21 = 0.5 ? IL = -20?log10(0.5) ? 6.02 dB */
    points[0].s_dd = 0.5;
    points[1].s_dd = 0.3;
    points[2].s_dd = 0.1;

    sparam.data = points;
    sparam.freq_ghz = freqs;
    sparam.num_freq_points = 3;

    double il[3];
    assert(dp_sparam_insertion_loss(&sparam, il) == 0);
    assert(fabs(il[0] - (-20.0 * log10(0.5))) < 0.01);
    assert(il[2] > il[0]); /* Loss increases with frequency */

    return 0;
}

/* ---- Test return loss computation ---- */
static int test_return_loss(void)
{
    dp_sparam_matrix_t sparam;
    dp_sparam_4port_t points[2];
    double freqs[2] = {1.0, 2.0};

    points[0].s_dd = 0.1; /* SDD11 = 0.1 ? RL ? 20 dB */
    points[1].s_dd = 0.05;

    sparam.data = points;
    sparam.freq_ghz = freqs;
    sparam.num_freq_points = 2;

    double rl[2];
    assert(dp_sparam_return_loss(&sparam, rl) == 0);
    assert(rl[0] > 10.0); /* Should be good return loss */
    assert(rl[1] > rl[0]); /* Better RL for smaller reflection */

    return 0;
}

/* ---- Test fixture de-embedding ---- */
static int test_deembed_fixture(void)
{
    dp_sparam_matrix_t sparam;
    dp_sparam_4port_t points[1];
    double freqs[1] = {1.0};

    double complex s21_orig = 0.7 + 0.3 * I;
    points[0].s_dd = s21_orig;
    points[0].s_cc = 0.0;
    points[0].s_cd = 0.0;
    points[0].s_dc = 0.0;

    sparam.data = points;
    sparam.freq_ghz = freqs;
    sparam.num_freq_points = 1;
    sparam.cable_delay_ps = 50.0;
    sparam.is_deembedded = false;

    assert(dp_sparam_deembed_fixture(&sparam, 50.0) == 0);
    assert(sparam.is_deembedded == true);
    /* After de-embedding, cable delay should be 0 */
    assert(sparam.cable_delay_ps == 0.0);

    return 0;
}

/* ---- Test impedance extraction ---- */
static int test_extract_z_diff(void)
{
    dp_sparam_matrix_t sparam;
    dp_sparam_4port_t points[1];
    double freqs[1] = {0.1};

    /* SDD11 = 0 gives Z_diff = Z_0 exactly */
    points[0].s_dd = 0.0;
    points[0].s_cc = 0.0;
    points[0].s_cd = 0.0;
    points[0].s_dc = 0.0;

    sparam.data = points;
    sparam.freq_ghz = freqs;
    sparam.num_freq_points = 1;
    sparam.z0_diff = 100.0;

    double z_diff;
    assert(dp_sparam_extract_z_diff(&sparam, &z_diff) == 0);
    assert(fabs(z_diff - 100.0) < 1e-6);

    /* With SDD11 = 0.1, Z_diff = 100 * 1.1/0.9 ? 122.2 */
    points[0].s_dd = 0.1;
    assert(dp_sparam_extract_z_diff(&sparam, &z_diff) == 0);
    assert(fabs(z_diff - 122.22) < 0.1);

    return 0;
}

int main(void)
{
    int failures = 0;
#define RUN_TEST(t) do { \
    printf("  %-45s", #t); \
    if (t() == 0) { printf("[PASS]\n"); } \
    else { printf("[FAIL]\n"); failures++; } \
} while(0)

    printf("=== dp_skew S-Parameter Tests ===\n");
    RUN_TEST(test_se_to_mm_identity);
    RUN_TEST(test_scd21_skewed);
    RUN_TEST(test_insertion_loss);
    RUN_TEST(test_return_loss);
    RUN_TEST(test_deembed_fixture);
    RUN_TEST(test_extract_z_diff);

    printf("\nTotal: %d failures\n", failures);
    return failures;
}

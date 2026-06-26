/**
 * @file test_tdr.c
 * @brief Tests for TDR-based skew measurement
 */
#include "dp_skew_defs.h"
#include "dp_skew_tdr.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

extern size_t dp_tdr_generate_step(dp_waveform_point_t *waveform, size_t num_pts,
                                    double t_start_ps, double t_step_ps,
                                    double amplitude, double rise_time_ps,
                                    double trigger_delay_ps);
extern size_t dp_tdr_simulate_reflection(const dp_waveform_point_t *tdr_step,
                                          size_t tdr_len, double z0, double z_load,
                                          double delay_ps, double attenuation,
                                          dp_waveform_point_t *reflected,
                                          int max_reflections);
extern int dp_tdr_measure_intra_pair_skew(const dp_waveform_point_t *waveform_p,
                                           const dp_waveform_point_t *waveform_n,
                                           size_t num_pts, double threshold_v,
                                           int edge_polarity,
                                           dp_skew_result_t *result);
extern int dp_tdr_extract_impedance_profile(const dp_waveform_point_t *incident,
                                             const dp_waveform_point_t *reflected,
                                             size_t num_pts, double z0,
                                             double *impedance, double *distance,
                                             double velocity_factor);
extern double dp_tdr_skew_to_length_mismatch(double skew_ps, double velocity_factor);
extern double dp_tdr_dielectric_skew(double length_mm, double er_nominal,
                                      double er_variation);
extern int dp_tdr_characterize_instrument(const dp_waveform_point_t *step_waveform,
                                           size_t num_pts, double *rise_time_out,
                                           double *overshoot_pct,
                                           double settling_pct,
                                           double *settling_time);
extern int dp_tdr_find_discontinuities(const double *impedance,
                                        const double *distance,
                                        size_t num_pts, double threshold_ohm,
                                        double *discontinuity_distances,
                                        int *discontinuity_types, int max_disc);

/* ---- Test TDR step generation ---- */
static int test_tdr_step_generate(void)
{
    size_t n = 1000;
    dp_waveform_point_t *step = malloc(n * sizeof(dp_waveform_point_t));
    assert(step != NULL);

    size_t gen = dp_tdr_generate_step(step, n, 0.0, 1.0, 1.0, 35.0, 100.0);
    assert(gen == n);

    /* Before trigger, voltage should be near 0 */
    assert(step[0].voltage < 0.1);

    /* After rise, voltage should be near amplitude */
    assert(step[n - 1].voltage > 0.9);

    /* Check monotonic increase */
    for (size_t i = 1; i < n; i++) {
        assert(step[i].voltage >= step[i - 1].voltage - 1e-12);
    }

    free(step);
    return 0;
}

/* ---- Test TDR reflection simulation ---- */
static int test_tdr_simulate_reflection_open(void)
{
    size_t n = 500;
    dp_waveform_point_t *incident = malloc(n * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *reflected = malloc(n * sizeof(dp_waveform_point_t));
    assert(incident && reflected);

    dp_tdr_generate_step(incident, n, 0.0, 2.0, 1.0, 30.0, 50.0);

    /* Open circuit: Z_load = 1e9, Gamma ? +1 */
    size_t ref_len = dp_tdr_simulate_reflection(incident, n,
                                                  50.0, 1e9, 200.0, 1.0,
                                                  reflected, 3);
    assert(ref_len == n);

    /* Reflected waveform should have positive voltage (open = +1 reflection) */
    int has_reflection = 0;
    for (size_t i = 0; i < n; i++) {
        if (reflected[i].voltage > 0.1) { has_reflection = 1; break; }
    }
    assert(has_reflection);

    free(incident);
    free(reflected);
    return 0;
}

/* ---- Test TDR reflection: short circuit ---- */
static int test_tdr_simulate_reflection_short(void)
{
    size_t n = 500;
    dp_waveform_point_t *incident = malloc(n * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *reflected = malloc(n * sizeof(dp_waveform_point_t));
    assert(incident && reflected);

    dp_tdr_generate_step(incident, n, 0.0, 2.0, 1.0, 30.0, 50.0);

    /* Short circuit: Z_load = 0.01, Gamma ? -1 */
    size_t ref_len = dp_tdr_simulate_reflection(incident, n,
                                                  50.0, 0.01, 200.0, 1.0,
                                                  reflected, 2);
    assert(ref_len == n);

    /* Reflected should be negative for short */
    int has_negative = 0;
    for (size_t i = 0; i < n; i++) {
        if (reflected[i].voltage < -0.1) { has_negative = 1; break; }
    }
    assert(has_negative);

    free(incident);
    free(reflected);
    return 0;
}

/* ---- Test intra-pair skew measurement ---- */
static int test_tdr_intra_pair_skew(void)
{
    size_t n = 500;
    dp_waveform_point_t *wp = malloc(n * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *wn = malloc(n * sizeof(dp_waveform_point_t));
    assert(wp && wn);

    /* Generate two steps with 5 ps skew */
    dp_tdr_generate_step(wp, n, 0.0, 2.0, 1.0, 35.0, 100.0);
    dp_tdr_generate_step(wn, n, 0.0, 2.0, 1.0, 35.0, 105.0); /* 5ps later */

    dp_skew_result_t result;
    int ret = dp_tdr_measure_intra_pair_skew(wp, wn, n, 0.5, 1, &result);
    assert(ret == 0);

    /* Skew should be approximately -5 ps (P arrives earlier than N) */
    assert(fabs(result.skew_ps + 5.0) < 10.0); /* Allow some tolerance */

    free(wp); free(wn);
    return 0;
}

/* ---- Test impedance profile extraction ---- */
static int test_tdr_impedance_profile(void)
{
    size_t n = 200;
    dp_waveform_point_t *inc = malloc(n * sizeof(dp_waveform_point_t));
    dp_waveform_point_t *ref = malloc(n * sizeof(dp_waveform_point_t));
    double *imp = malloc(n * sizeof(double));
    double *dist = malloc(n * sizeof(double));
    assert(inc && ref && imp && dist);

    /* Create incident and reflected (matched = no reflection) */
    for (size_t i = 0; i < n; i++) {
        inc[i].time_ps = i * 1.0;
        inc[i].voltage = (i > 20) ? 1.0 : 0.0;
        ref[i].time_ps = i * 1.0;
        ref[i].voltage = 0.0; /* Matched, no reflection */
    }

    int ret = dp_tdr_extract_impedance_profile(inc, ref, n, 50.0,
                                                imp, dist, DP_VEL_FR4);
    assert(ret == 0);

    /* With no reflection, impedance should be near Z0 (50?) */
    for (size_t i = 20; i < n; i++) {
        assert(fabs(imp[i] - 50.0) < 1.0);
    }

    free(inc); free(ref); free(imp); free(dist);
    return 0;
}

/* ---- Test skew to length conversion ---- */
static int test_skew_to_length(void)
{
    /* 1 ps on FR-4 ? 0.141 mm */
    double len = dp_tdr_skew_to_length_mismatch(1.0, DP_VEL_FR4);
    assert(len > 0.13 && len < 0.15);
    return 0;
}

/* ---- Test dielectric skew ---- */
static int test_dielectric_skew(void)
{
    /* 100mm trace, ?r=4.2, ??r=0.1 */
    double skew = dp_tdr_dielectric_skew(100.0, 4.2, 0.1);
    /* Should be a positive small delay */
    assert(skew > 0.0);
    assert(skew < 10.0); /* Reasonable for 100mm */
    return 0;
}

/* ---- Test instrument characterization ---- */
static int test_tdr_characterize(void)
{
    size_t n = 500;
    dp_waveform_point_t *step = malloc(n * sizeof(dp_waveform_point_t));
    assert(step);

    dp_tdr_generate_step(step, n, 0.0, 2.0, 1.0, 35.0, 100.0);

    double rise_time, overshoot, settling_time;
    int ret = dp_tdr_characterize_instrument(step, n, &rise_time, &overshoot,
                                               5.0, &settling_time);
    assert(ret == 0);
    /* Rise time should be close to 35 ps */
    assert(fabs(rise_time - 35.0) < 10.0);
    /* Overshoot should be near 0 for ideal step */
    assert(overshoot < 5.0);

    free(step);
    return 0;
}

/* ---- Test discontinuity detection ---- */
static int test_tdr_discontinuities(void)
{
    size_t n = 100;
    double *imp = malloc(n * sizeof(double));
    double *dist = malloc(n * sizeof(double));
    double *disc_d = malloc(n * sizeof(double));
    int *disc_t = malloc(n * sizeof(int));
    assert(imp && dist && disc_d && disc_t);

    /* Create an impedance profile with a dip (capacitive) at position 50 */
    for (size_t i = 0; i < n; i++) {
        dist[i] = i * 1.0;
        imp[i] = 50.0;
    }
    /* Capacitive dip */
    imp[48] = 45.0; imp[49] = 40.0; imp[50] = 35.0;
    imp[51] = 40.0; imp[52] = 45.0;

    int count = dp_tdr_find_discontinuities(imp, dist, n, 5.0,
                                              disc_d, disc_t, 10);
    assert(count > 0); /* Should find at least one */

    free(imp); free(dist); free(disc_d); free(disc_t);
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

    printf("=== dp_skew TDR Tests ===\n");
    RUN_TEST(test_tdr_step_generate);
    RUN_TEST(test_tdr_simulate_reflection_open);
    RUN_TEST(test_tdr_simulate_reflection_short);
    RUN_TEST(test_tdr_intra_pair_skew);
    RUN_TEST(test_tdr_impedance_profile);
    RUN_TEST(test_skew_to_length);
    RUN_TEST(test_dielectric_skew);
    RUN_TEST(test_tdr_characterize);
    RUN_TEST(test_tdr_discontinuities);

    printf("\nTotal: %d failures\n", failures);
    return failures;
}

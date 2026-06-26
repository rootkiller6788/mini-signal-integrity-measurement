/**
 * @file    example_jitter_ber.c
 * @brief   Example: Jitter Decomposition and Bathtub Curve Extrapolation
 *
 * Demonstrates the complete jitter measurement chain:
 *   1. Generate PRBS31 data pattern
 *   2. Simulate TIE with known RJ + DJ components
 *   3. Build jitter histogram
 *   4. Perform Dual-Dirac jitter separation
 *   5. Build and extrapolate bathtub curve to BER=1e-15
 *   6. Compute timing margin
 *
 * This is an L5-L6 canonical problem: full jitter decomposition
 * and bathtub curve analysis per FC-MJSQ methodology.
 *
 * Compile: gcc -I../include -o example_jitter_ber example_jitter_ber.c
 *          ../src/*.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "jitter_analysis.h"
#include "jitter_separation.h"
#include "ber_test.h"
#include "pattern_analysis.h"

/* Simulate TIE with:
 *   RJ: σ = 1.5 ps (Gaussian)
 *   DJ: DJ_pp = 8.0 ps (combined PJ + DDJ)
 *   PJ: 2 ps RMS at 50 MHz
 */
static void generate_jittered_edges(double *edge_times, int n,
                                     double ui_ps) {
    double rj_sigma = 1.5;    /* ps */
    double pj_mag    = 2.0;    /* ps RMS */
    double pj_freq   = 50e6;   /* 50 MHz */
    double dj_offset = 4.0;    /* ps (half of DJ_pp = 8 ps) */

    double sample_period = ui_ps * 1e-12; /* seconds */
    double omega = 2.0 * M_PI * pj_freq;

    for (int i = 0; i < n; i++) {
        double ideal = (double)i * ui_ps;

        /* Random jitter (Gaussian) */
        double u1 = (double)rand() / (double)RAND_MAX;
        double u2 = (double)rand() / (double)RAND_MAX;
        double rj = sqrt(-2.0 * log(u1 + 1e-12)) * cos(2.0 * M_PI * u2) * rj_sigma;

        /* Periodic jitter */
        double t_sec = (double)i * sample_period;
        double pj = pj_mag * sin(omega * t_sec);

        /* Deterministic jitter offset (data-dependent, alternating) */
        double ddj = (i % 2 == 0) ? dj_offset : -dj_offset;

        edge_times[i] = ideal + rj + pj + ddj;
    }
}

int main(void) {
    printf("═════════════════════════════════════════════\n");
    printf("  Jitter Decomposition & BER Demo\n");
    printf("  Simulated: RJ=1.5ps σ, DJ=8ps pp, PJ=2ps\n");
    printf("═════════════════════════════════════════════\n\n");

    double ui_ps = 100.0;  /* 10 Gbps */
    int n_edges = 10000;

    /* Generate edge times with jitter */
    double *edge_times = malloc((size_t)n_edges * sizeof(double));
    jitter_tie_t *tie = malloc((size_t)n_edges * sizeof(jitter_tie_t));

    if (!edge_times || !tie) {
        printf("Memory allocation failed!\n");
        free(edge_times); free(tie);
        return 1;
    }

    generate_jittered_edges(edge_times, n_edges, ui_ps);

    /* Compute TIE */
    int n_tie = jitter_tie_compute(edge_times, (size_t)n_edges, ui_ps, tie);
    printf("TIE samples: %d\n\n", n_tie);

    /* Basic statistics */
    jitter_stats_t stats;
    jitter_stats_compute(tie, (size_t)n_tie, &stats);
    printf("── Basic Jitter Statistics ──\n");
    printf("  TIE RMS:       %8.2f ps\n", stats.rms_tie_ps);
    printf("  TIE Peak-Peak: %8.2f ps\n", stats.pp_tie_ps);
    printf("  Mean:          %8.2f ps\n", stats.mean_ps);
    printf("  Edge Count:    %8llu\n\n", (unsigned long long)stats.num_edges);

    /* Dual-Dirac separation */
    jitter_dual_dirac_t dd;
    int rc = jitter_sep_dual_dirac(tie, (size_t)n_tie, 1e-12, &dd);

    if (rc == 0 && dd.model_valid) {
        printf("── Dual-Dirac Jitter Separation ──\n");
        printf("  RJ (σ):        %8.3f ps\n", dd.sigma_rj_ps);
        printf("  DJ (δδ):       %8.3f ps\n", dd.dj_delta_delta_ps);
        printf("  TJ (BER=1e-12): %8.2f ps\n", dd.tj_at_ber_12_ps);
        printf("  TJ (BER=1e-15): %8.2f ps\n", dd.tj_at_ber_15_ps);
        printf("  RJ Fraction:   %8.1f %%\n\n", dd.rj_fraction * 100.0);
    }

    /* Tail-fit estimation */
    double sigma_tail, mean_tail;
    rc = jitter_sep_tail_fit(tie, (size_t)n_tie, 10.0, &sigma_tail, &mean_tail);
    if (rc == 0) {
        printf("── Tail-Fit RJ Estimate ──\n");
        printf("  RJ σ (tail):   %8.3f ps\n", sigma_tail);
        printf("  RJ μ (tail):   %8.3f ps\n\n", mean_tail);
    }

    /* Build bathtub curve */
    bathtub_curve_t bathtub;
    rc = ber_bathtub_curve_build(tie, (size_t)n_tie, ui_ps, 64, &bathtub);

    if (rc == 0) {
        printf("── Bathtub Curve (Eye Opening) ──\n");
        printf("  UI Width:      %8.2f ps\n", bathtub.ui_width_ps);
        printf("  BER min:       %8.2e\n", bathtub.ber_min);
        printf("  BER max:       %8.2e\n", bathtub.ber_max);

        /* Extrapolate to low BERs */
        double open_12 = ber_bathtub_extrapolate(&bathtub, 1e-12);
        double open_15 = ber_bathtub_extrapolate(&bathtub, 1e-15);
        printf("  Opening@1e-12: %8.3f UI (%6.1f ps)\n",
               open_12, open_12 * ui_ps);
        printf("  Opening@1e-15: %8.3f UI (%6.1f ps)\n",
               open_15, open_15 * ui_ps);

        /* Timing margin */
        double timing_margin = ui_ps - dd.tj_at_ber_12_ps;
        printf("\n  Timing Margin @ BER=1e-12: %6.1f ps (%.1f%% of UI)\n",
               timing_margin, timing_margin / ui_ps * 100.0);

        ber_bathtub_curve_free(&bathtub);
    }

    /* BER extrapolation demo */
    printf("\n── BER vs Q-Factor Reference ──\n");
    printf("  Q=4  → BER ≈ %.2e\n", ber_q_to_ber(4.0));
    printf("  Q=6  → BER ≈ %.2e\n", ber_q_to_ber(6.0));
    printf("  Q=7  → BER ≈ %.2e\n", ber_q_to_ber(7.0));
    printf("  Q=8  → BER ≈ %.2e\n", ber_q_to_ber(8.0));
    printf("  Q=10 → BER ≈ %.2e\n", ber_q_to_ber(10.0));

    free(edge_times);
    free(tie);
    return 0;
}

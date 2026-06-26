/**
 * example_jitter_decomposition.c — Jitter Decomposition Demo
 *
 * Demonstrates RJ/DJ separation via tail-fit method on simulated jitter
 * with known RJ (sigma=2ps) and DJ (periodic, 5ps pk-pk at 1 MHz).
 */
#include "clock_jitter_types.h"
#include "jitter_measurement.h"
#include "jitter_decomposition.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Jitter Decomposition Demo ===\n\n");
    int n = 100000;
    double *jitter = malloc(n * sizeof(double));
    if (!jitter) return 1;

    double rj_sigma = 2e-12, dj_pp = 5e-12, pj_freq = 1e6;
    srand(12345);
    for (int i = 0; i < n; i++) {
        double rj = rj_sigma * ((double)rand()/RAND_MAX - 0.5) * 12.0;
        double pj = dj_pp * 0.5 * sin(2.0 * JITTER_PI * pj_freq * i * 1e-11);
        jitter[i] = rj + pj;
    }

    jitter_histogram_t hist;
    jitter_histogram_build(jitter, n, &hist);

    jitter_decomposition_t decomp;
    jitter_tail_decompose(&hist, BER_1E12, &decomp);

    printf("True parameters:   RJ=%.1f ps, DJ=%.1f ps\n", rj_sigma*1e12, dj_pp);
    printf("Estimated:         RJ=%.1f ps, DJ=%.1f ps\n", decomp.rj_rms_s*1e12, decomp.dj_pp_s*1e12);
    printf("TJ at BER=1e-12:   %.1f ps\n", jitter_tj_at_ber(decomp.rj_rms_s, decomp.dj_pp_s, BER_1E12)*1e12);
    printf("Confidence:        %.0f%%\n", decomp.conversion_confidence * 100);

    free(jitter);
    printf("\n=== Demo Complete ===\n");
    return 0;
}

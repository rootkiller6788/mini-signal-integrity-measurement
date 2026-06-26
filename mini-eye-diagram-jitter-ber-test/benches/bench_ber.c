/**
 * @file    bench_ber.c
 * @brief   Performance benchmark: BER computation and bathtub curve
 *
 * Measures throughput of key BER and jitter operations:
 *   - erfc/erfcinv evaluation rate
 *   - BER test comparison throughput
 *   - Bathtub curve construction speed
 *   - PRBS generation rate
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include "ber_test.h"
#include "jitter_analysis.h"
#include "pattern_analysis.h"

static double get_time_sec(void) {
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

int main(void) {
    printf("═══ BER & Jitter Performance Benchmarks ═══\n\n");

    double t0, t1;
    int N = 1000000;

    /* ── erfc benchmark ── */
    t0 = get_time_sec();
    volatile double sum = 0.0;
    for (int i = 0; i < N; i++) {
        sum += ber_erfc((double)i * 10.0 / (double)N);
    }
    t1 = get_time_sec();
    printf("  erfc:       %8.1f Meval/s  (%d evals in %.3f s)\n",
           (double)N / (t1 - t0) / 1e6, N, t1 - t0);

    /* ── BER test comparison ── */
    uint8_t tx[1024], rx[1024];
    prbs_generator_t gen;
    prbs_generator_init(&gen, PRBS31, 0x12345678);
    prbs_generate_bits(&gen, tx, 1024 * 8);
    for (int i = 0; i < 1024; i++) rx[i] = tx[i];
    /* Flip a few bits */
    rx[100] ^= 0x01;
    rx[500] ^= 0x80;

    t0 = get_time_sec();
    ber_result_t result;
    for (int i = 0; i < 10000; i++) {
        ber_test_compare(tx, rx, 1024 * 8, &result);
    }
    t1 = get_time_sec();
    double gbps = (double)(1024 * 8 * 10000) / (t1 - t0) / 1e9;
    printf("  BER compare: %8.1f Gbps  (10000 x 8Kb in %.3f s)\n",
           gbps, t1 - t0);

    /* ── PRBS generation ── */
    t0 = get_time_sec();
    prbs_generator_t gen2;
    prbs_generator_init(&gen2, PRBS31, 0xDEADBEEF);
    uint8_t buf[8192];
    size_t total_bits = 0;
    for (int i = 0; i < 10000; i++) {
        total_bits += prbs_generate_bits(&gen2, buf, 8192 * 8) * 8;
    }
    t1 = get_time_sec();
    printf("  PRBS31 gen:  %8.1f Gbps  (%zu bits in %.3f s)\n",
           (double)total_bits / (t1 - t0) / 1e9, total_bits, t1 - t0);

    /* ── Bathtub curve ── */
    double edge_times[5000];
    double ui_ps = 100.0;
    for (int i = 0; i < 5000; i++) {
        double r1 = (double)rand() / RAND_MAX;
        double r2 = (double)rand() / RAND_MAX;
        double rj = sqrt(-2.0 * log(r1 + 1e-12)) * cos(2.0 * M_PI * r2) * 2.0;
        edge_times[i] = (double)i * ui_ps + rj;
    }
    jitter_tie_t tie[5000];
    jitter_tie_compute(edge_times, 5000, ui_ps, tie);

    t0 = get_time_sec();
    bathtub_curve_t curve;
    for (int i = 0; i < 1000; i++) {
        ber_bathtub_curve_build(tie, 5000, ui_ps, 32, &curve);
        ber_bathtub_curve_free(&curve);
    }
    t1 = get_time_sec();
    printf("  Bathtub:     %8.1f curves/s  (1000 curves in %.3f s)\n",
           1000.0 / (t1 - t0), t1 - t0);

    printf("\n═══ Done ═══\n");
    (void)sum; /* suppress unused warning */
    return 0;
}

/**
 * @file    eye_diagram_demo.c
 * @brief   Interactive eye diagram visualization demo (text-based)
 *
 * Generates a simple ASCII-art eye diagram from a simulated NRZ waveform.
 * Demonstrates the eye diagram histogram and basic metrics.
 */
#include <stdio.h>
#include <math.h>
#include "eye_diagram.h"
#include "ber_test.h"

int main(void) {
    printf("╔══════════════════════════════════╗\n");
    printf("║   Eye Diagram Demo (ASCII Art)  ║\n");
    printf("║   Simulated 10 Gbps NRZ Signal  ║\n");
    printf("╚══════════════════════════════════╝\n\n");

    eye_diagram_config_t cfg;
    eye_diagram_config_init(&cfg);
    eye_diagram_histogram_t hist;
    eye_diagram_histogram_init(&hist, &cfg);

    /* Simulate NRZ waveform */
    double bit_period = cfg.bit_period_ps;
    double spui = cfg.samples_per_ui;
    int num_ui = 200;
    int total_samples = (int)((double)num_ui * spui);

    for (int i = 0; i < total_samples; i++) {
        double t_ps = (double)i * bit_period / spui;
        int bit = (int)(t_ps / bit_period) % 2;
        double t_in_ui = fmod(t_ps, bit_period) / bit_period;
        if (t_in_ui < 0.0) t_in_ui += 1.0;

        double v = bit ? 400.0 : -400.0;
        /* Simple transition model */
        if (t_in_ui < 0.15) v = (v > 0 ? -400.0 : 400.0)
                                + (v - (v > 0 ? -400.0 : 400.0))
                                * t_in_ui / 0.15;
        eye_diagram_histogram_add_sample(&hist, t_in_ui, v);
    }

    /* Generate ASCII art (simple) */
    printf("  Eye Diagram (Voltage vs Time):\n");
    printf("  +500mV |");
    for (int xi = 0; xi < 60; xi++) printf("─");
    printf("|\n");

    for (int yi = cfg.histogram_bins_y - 1; yi >= 0; yi -= 8) {
        double v = cfg.histogram_v_min_mv
                 + (cfg.histogram_v_max_mv - cfg.histogram_v_min_mv)
                 * (double)yi / (double)cfg.histogram_bins_y;
        printf("  %+6.0f |", v);
        for (int xi = 0; xi < 60; xi++) {
            int ix = xi * cfg.histogram_bins_x / 60;
            uint64_t count = hist.bins[ix][yi];
            char c = (count > hist.total_samples / 200) ? '█'
                   : (count > hist.total_samples / 1000) ? '▓'
                   : (count > hist.total_samples / 5000) ? '▒'
                   : (count > 0) ? '░' : ' ';
            printf("%c", c);
        }
        printf("|\n");
    }

    printf("  -500mV |");
    for (int xi = 0; xi < 60; xi++) printf("─");
    printf("|\n");
    printf("         0%%                  50%%                 100%% UI\n");

    /* Compute metrics */
    eye_diagram_result_t result;
    eye_diagram_compute_from_histogram(&hist, &cfg, &result);

    printf("\n  ── Eye Metrics ──\n");
    printf("  Amplitude:    %.1f mV\n", result.eye_amplitude_mv);
    printf("  Eye Height:   %.1f mV\n", result.eye_height_mv);
    printf("  Eye Width:    %.3f UI\n", result.eye_width_ui);
    printf("  Q-Factor:     %.2f\n", result.q_factor);
    printf("  SNR:          %.1f dB\n", result.snr_db);
    printf("  BER(est):     %.1e\n\n", ber_q_to_ber(result.q_factor));

    return 0;
}

/**
 * @file ex_eye_diagram.c
 * @brief Example: Eye diagram generation with and without skew
 *
 * Demonstrates construction of eye diagrams for differential signaling
 * and quantifies eye degradation from intra-pair skew.
 */

#include "dp_skew_defs.h"
#include "dp_skew_eye.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

int main(void)
{
    printf("=============================================================\n");
    printf("  Eye Diagram Analysis under Differential Skew\n");
    printf("=============================================================\n\n");

    /* Link parameters */
    double bit_rate = 10.0;        /* 10 Gbps (USB 3.2 Gen2, 10GbE) */
    double amplitude = 1.0;        /* 1 Vpp differential */
    double rise_time = 25.0;       /* 25 ps rise time (~14 GHz bandwidth) */
    int prbs_order = 7;            /* PRBS-7 pattern */
    int samples_per_ui = 32;

    double ui_ps = dp_eye_unit_interval_ps(bit_rate, DP_ENC_NRZ);

    printf("Link Configuration:\n");
    printf("  Data rate:     %.1f Gbps\n", bit_rate);
    printf("  Unit interval: %.2f ps\n", ui_ps);
    printf("  Amplitude:     %.1f Vpp\n", amplitude);
    printf("  Rise time:     %.1f ps (%.1f%% of UI)\n",
           rise_time, rise_time / ui_ps * 100.0);
    printf("  Pattern:       PRBS-%d\n\n", prbs_order);

    /* Generate PRBS pattern */
    int pattern_len = (1 << prbs_order) - 1;
    int *pattern = malloc(pattern_len * sizeof(int));
    assert(pattern);
    dp_eye_generate_prbs(pattern, pattern_len, prbs_order);

    printf("Eye Analysis at Different Skew Values:\n");
    printf("  %-10s %-12s %-12s %-12s %-12s\n",
           "Skew(ps)", "Eye Ht(V)", "Eye Wd(ps)", "Degradation%", "Jitter(ps)");

    /* Analyze eye at various skew levels */
    double skews[] = {0.0, 1.0, 2.0, 5.0, 10.0, 15.0, 20.0};
    int n_skews = sizeof(skews) / sizeof(skews[0]);

    for (int s = 0; s < n_skews; s++) {
        dp_differential_waveform_t waveform = {0};

        int ret = dp_eye_generate_skewed_waveform(
            &waveform, pattern, pattern_len, bit_rate, amplitude,
            rise_time, skews[s], samples_per_ui);

        if (ret == 0) {
            dp_eye_diagram_t eye = {0};
            if (dp_eye_construct(&waveform, &eye) == 0) {
                double degradation = 0.0;
                if (s == 0) {
                    /* Record zero-skew reference */
                    degradation = 0.0;
                } else if (s > 0) {
                    /* Current height relative to zero-skew */
                    /* For simplicity, use the reported height */
                    degradation = (1.0 - eye.eye_height_v / amplitude) * 100.0;
                }

                printf("  %-10.1f %-12.4f %-12.2f %-12.1f %-12.2f\n",
                       skews[s], eye.eye_height_v, eye.eye_width_ps,
                       degradation, eye.rms_jitter_ps);
            } else {
                printf("  %-10.1f [Eye construction failed]\n", skews[s]);
            }

            free(waveform.signal_p);
            free(waveform.signal_n);
        }
    }

    /* Skew sensitivity sweep */
    printf("\nSkew Sensitivity Analysis (10 Gbps, 25 ps rise):\n");
    double skew_start = 0.0, skew_stop = 30.0, skew_step = 1.0;
    int n_steps = (int)((skew_stop - skew_start) / skew_step) + 1;
    double *heights = malloc(n_steps * sizeof(double));
    assert(heights);

    int sweeps = dp_eye_skew_sensitivity(bit_rate, amplitude, rise_time,
                                          skew_start, skew_stop, skew_step,
                                          prbs_order, heights);

    if (sweeps > 0) {
        printf("  %-10s %-12s\n", "Skew(ps)", "Eye Ht(V)");
        for (int i = 0; i < sweeps && i <= 30; i++) {
            double sk = skew_start + i * skew_step;
            if (heights[i] >= 0) {
                printf("  %-10.1f %-12.4f\n", sk, heights[i]);
            }
        }

        /* Find max tolerable skew for 50% eye height */
        double max_skew;
        if (dp_eye_max_tolerable_skew(bit_rate, amplitude, rise_time,
                                        amplitude * 0.5, &max_skew) == 0) {
            printf("\n  Max tolerable skew (50%% eye height): %.2f ps (%.1f%% of UI)\n",
                   max_skew, max_skew / ui_ps * 100.0);
        }
    }

    /* Max tolerable skew for various standards */
    printf("\nMaximum Tolerable Skew for Common Standards:\n");
    printf("  %-20s %-15s %-15s\n", "Standard", "Bit Rate", "Max Skew (ps)");
    double rates[] = {2.5, 5.0, 8.0, 10.0, 16.0, 25.0, 32.0};
    const char *rate_names[] = {
        "PCIe Gen1", "USB 3.2 Gen1", "PCIe Gen3",
        "USB 3.2 Gen2", "PCIe Gen4", "25GbE", "PCIe Gen5"
    };
    for (int i = 0; i < 7; i++) {
        double max_sk;
        if (dp_eye_max_tolerable_skew(rates[i], amplitude, rise_time,
                                        amplitude * 0.6, &max_sk) == 0) {
            printf("  %-20s %-6.1f Gbps     %-15.2f\n",
                   rate_names[i], rates[i], max_sk);
        }
    }

    free(pattern);
    free(heights);

    printf("\n=============================================================\n");
    printf("  Example complete.\n");
    printf("=============================================================\n");
    return 0;
}

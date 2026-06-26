/*
 * ex3_tdr_crosstalk.c - TDR-based Crosstalk Measurement
 *
 * L6 canonical example: Simulates TDR measurement of coupled lines
 * and extracts NEXT/FEXT waveforms in time domain.
 *
 * Build: gcc -I../include ex3_tdr_crosstalk.c ../src/tdr_analysis.c
 *            ../src/coupled_tline.c -lm -o ex3_tdr_crosstalk
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#include "crosstalk_defs.h"
#include "tdr_analysis.h"
#include "coupled_tline.h"

int main(void)
{
    tdr_config_t config;
    pul_parameters_t pul;
    crosstalk_sweep_t sweep;
    s4p_matrix_t n_s4p[128];
    tdr_crosstalk_t tdr_result;
    uint32_t i;

    printf("=== Example 3: TDR-based Crosstalk Measurement ===\n\n");

    /* TDR configuration */
    config.tdr_rise_time_s  = 35e-12;   /* 35 ps rise time */
    config.tdr_amplitude_v  = 0.5;      /* 500 mV step */
    config.time_window_s    = 5e-9;     /* 5 ns window */
    config.num_samples      = 256;
    config.z0_ohm           = 50.0;
    config.differential_mode = 0;

    printf("TDR Configuration:\n");
    printf("  Rise time: %.0f ps\n", config.tdr_rise_time_s * 1e12);
    printf("  Amplitude: %.0f mV\n", config.tdr_amplitude_v * 1e3);
    printf("  Time window: %.1f ns\n", config.time_window_s * 1e9);

    /* Set up coupled-line model */
    pul.L.l_self  = 300e-9;
    pul.L.l_mutual = 60e-9;
    pul.C.c_self  = 100e-12;
    pul.C.c_mutual = 20e-12;
    pul.length = 0.1;
    pul.Rdc = 0.0;
    pul.Gdc = 0.0;

    /* Generate frequency-domain S-parameters */
    {
        double f_start = 100e6;
        double f_stop  = 10e9;
        double log_f_start = log10(f_start);
        double log_f_stop  = log10(f_stop);
        double dlogf = (log_f_stop - log_f_start) / 127.0;

        for (i = 0; i < 128; i++) {
            double f = pow(10.0, log_f_start + dlogf * (double)i);
            simulate_coupled_line_s4p(&pul, f, 50.0, &n_s4p[i]);
        }
    }

    /* Convert to time domain */
    if (s4p_to_time_domain(n_s4p, 128, &config, &tdr_result) == 0) {
        printf("\nTime-Domain Crosstalk Results:\n");
        printf("  NEXT peak: %.3f mV\n", tdr_result.next_peak_v * 1e3);
        printf("  FEXT peak: %.3f mV\n", tdr_result.fext_peak_v * 1e3);
        printf("  NEXT FWHM: %.1f ps\n", tdr_result.next_fwhm_s * 1e12);
        printf("  FEXT FWHM: %.1f ps\n", tdr_result.fext_fwhm_s * 1e12);

        /* Compute odd/even delay difference */
        {
            double delta_t;
            pul.length = 0.1;
            delta_t = compute_odd_even_delay_difference(&tdr_result);
            printf("  Odd/Even delay diff: %.1f ps/m\n",
                   delta_t * 1e12);
        }

        /* Print first 20 time samples of NEXT waveform */
        printf("\n  NEXT waveform (first 20 samples):\n");
        printf("  ");
        for (i = 0; i < 20 && i < tdr_result.num_samples; i++) {
            printf("%.4f ", tdr_result.next_waveform[i]);
        }
        printf("\n");

        /* Cleanup */
        free(tdr_result.next_waveform);
        free(tdr_result.fext_waveform);
        free(tdr_result.aggressor_wave);
    } else {
        printf("ERROR: IFFT conversion failed\n");
    }

    printf("\n=== End of Example 3 ===\n");
    return 0;
}

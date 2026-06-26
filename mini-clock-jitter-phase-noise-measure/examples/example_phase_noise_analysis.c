/**
 * example_phase_noise_analysis.c — Phase Noise Measurement & Analysis Demo
 *
 * Demonstrates Leeson's model, SSB/DSB conversion, phase-noise-to-jitter,
 * and oscillator parameter initialization for common oscillator types.
 */
#include "clock_jitter_types.h"
#include "phase_noise_core.h"
#include <stdio.h>

int main(void) {
    printf("=== Phase Noise Analysis Demo ===\n\n");

    /* Oscillator parameter initialization */
    oscillator_params_t osc_xo, osc_ocxo, osc_lc;
    oscillator_params_init(&osc_xo, OSC_TYPE_XO, 100e6);
    oscillator_params_init(&osc_ocxo, OSC_TYPE_OCXO, 100e6);
    oscillator_params_init(&osc_lc, OSC_TYPE_LC_VCO, 5e9);

    printf("Oscillator Q-factors:\n");
    printf("  XO:    Q = %.0f\n", osc_xo.loaded_q);
    printf("  OCXO:  Q = %.0f\n", osc_ocxo.loaded_q);
    printf("  LC VCO: Q = %.0f\n", osc_lc.loaded_q);

    /* Leeson model prediction */
    leeson_model_t model;
    model.f0_hz = 100e6; model.ql = 100000;
    model.ps_w = 1e-3; model.f_noise = 2.0; model.fc_hz = 1000;
    model.osc = osc_xo;

    printf("\nLeeson Model Predictions (100 MHz XO):\n");
    double offsets[] = {100, 1000, 10000, 100000, 1000000};
    for (int i = 0; i < 5; i++) {
        double L;
        leeson_model_compute(&model, offsets[i], &L);
        printf("  L(%.0f Hz) = %.1f dBc/Hz\n", offsets[i], L);
    }

    /* Phase noise to jitter */
    printf("\nThermal Noise Floor:\n");
    for (int p_dbm = -10; p_dbm <= 10; p_dbm += 5) {
        double floor = pn_thermal_floor(3.0, p_dbm);
        printf("  P_s=%+d dBm => Floor = %.1f dBc/Hz\n", p_dbm, floor);
    }

    /* FOM calculation */
    double fom = pn_figure_of_merit(-160, 100e6, 10000, 10e-3);
    printf("\nOscillator FOM (L=-160@10kHz, f0=100MHz, Pdc=10mW): %.1f dBc/Hz\n", fom);

    printf("\n=== Demo Complete ===\n");
    return 0;
}

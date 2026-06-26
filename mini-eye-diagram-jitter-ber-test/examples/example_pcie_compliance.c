/**
 * @file    example_pcie_compliance.c
 * @brief   Example: PCI Express 3.0 Compliance Test Simulation
 *
 * Simulates a complete PCIe 3.0 (8 GT/s) transmitter compliance test:
 *   1. Generate PRBS15 test pattern
 *   2. Apply channel loss (simple low-pass filter model)
 *   3. Add crosstalk and power supply noise
 *   4. Perform eye diagram measurement with PCIe 3.0 mask
 *   5. Decompose jitter: RJ + DJ
 *   6. Verify against PCIe 3.0 Base Spec limits:
 *      - Eye height ≥ 25 mV (differential)
 *      - Eye width ≥ 0.30 UI at BER=1e-12
 *      - TJ at BER=1e-12 ≤ 0.70 UI
 *      - RJ σ ≤ 1.5 ps
 *
 * This is an L7 application: real-world serial link compliance testing.
 *
 * Compile: gcc -I../include -o example_pcie_compliance example_pcie_compliance.c
 *          ../src/*.c -lm
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "si_measurement.h"
#include "pattern_analysis.h"
#include "jitter_separation.h"

/* ─── PCIe 3.0 compliance limits ───────────────────────────────────────── */

#define PCIE3_UI_PS              125.0   /* 8 GT/s → UI = 125 ps */
#define PCIE3_MIN_EYE_HEIGHT_MV   25.0   /* Minimum eye height */
#define PCIE3_MIN_EYE_WIDTH_UI     0.30  /* Minimum eye width at BER=1e-12 */
#define PCIE3_MAX_TJ_UI            0.70  /* Maximum TJ at BER=1e-12 */
#define PCIE3_MAX_RJ_SIGMA_PS      1.5   /* Maximum RJ sigma */

/* ─── Channel models ───────────────────────────────────────────────────── */

/* Simple first-order low-pass filter (channel loss model) */
typedef struct {
    double bandwidth_ghz;
    double prev_output;
    double alpha;
} channel_model_t;

static void channel_init(channel_model_t *ch, double bw_ghz, double fs_gsps) {
    /* Simple RC low-pass: alpha = exp(-2π · f_c · Ts) */
    ch->bandwidth_ghz = bw_ghz;
    double ts = 1.0 / fs_gsps; /* sampling period in ns */
    ch->alpha = exp(-2.0 * M_PI * bw_ghz * ts);
    ch->prev_output = 0.0;
}

static double channel_apply(channel_model_t *ch, double vin) {
    ch->prev_output = ch->alpha * ch->prev_output + (1.0 - ch->alpha) * vin;
    return ch->prev_output;
}

/* ─── Simulated PCIe 3.0 Transmitter Waveform ──────────────────────────── */

static prbs_generator_t prbs_gen;
static channel_model_t channel;
static int waveform_initialized = 0;

static void pcie3_waveform_reset(void) {
    prbs_generator_init(&prbs_gen, PRBS15, 0x5A5A);
    channel_init(&channel, 6.0, 80.0);
    waveform_initialized = 0;
}

static double pcie3_waveform(double t_ps) {
    double ui_ps = PCIE3_UI_PS;

    if (!waveform_initialized) {
        prbs_generator_init(&prbs_gen, PRBS15, 0x5A5A);
        channel_init(&channel, 6.0, 80.0); /* 6 GHz channel BW */
        waveform_initialized = 1;
    }

    int bit_idx = (int)(t_ps / ui_ps);

    /* Get current bit from PRBS15 (advance if needed) */
    static int last_bit_idx = -1;
    static int current_bit = 0;
    if (bit_idx != last_bit_idx) {
        current_bit = prbs_next_bit(&prbs_gen);
        last_bit_idx = bit_idx;
    }

    double t_in_ui = fmod(t_ps, ui_ps);
    if (t_in_ui < 0.0) t_in_ui += ui_ps;

    /* Ideal transmitter with 25 ps rise/fall time */
    double v_high = 400.0;
    double v_low  = -400.0;
    double tr     = 25.0;
    double tau    = tr / 2.2;

    double v_target = current_bit ? v_high : v_low;
    double v_prev   = current_bit ? v_low : v_high;

    double v;
    if (t_in_ui < 2.0 * tau) {
        v = v_prev + (v_target - v_prev) * (1.0 - exp(-t_in_ui / tau));
    } else {
        v = v_target;
    }

    /* Apply channel loss */
    v = channel_apply(&channel, v);

    /* Add random noise + crosstalk */
    double r1 = (double)rand() / (double)RAND_MAX;
    double r2 = (double)rand() / (double)RAND_MAX;
    double noise = sqrt(-2.0 * log(r1 + 1e-12))
                   * cos(2.0 * M_PI * r2) * 3.0; /* 3 mV RMS noise */

    /* Simple crosstalk aggressor (sinusoidal) */
    double xtalk = 1.5 * sin(2.0 * M_PI * 0.007 * (double)bit_idx);

    /* Power supply ripple (100 kHz) */
    double ripple = 2.0 * sin(2.0 * M_PI * 0.0001 * t_ps / 1000.0);

    v += noise + xtalk + ripple;

    return v;
}

/* ─── Main Compliance Test ──────────────────────────────────────────────── */

int main(void) {
    printf("═══════════════════════════════════════════════\n");
    printf("  PCI Express 3.0 Compliance Test Simulation\n");
    printf("  Data Rate: 8 GT/s (UI = %.1f ps)\n", PCIE3_UI_PS);
    printf("  Pattern: PRBS15\n");
    printf("  Channel: 6 GHz BW, 3 mV RMS noise\n");
    printf("═══════════════════════════════════════════════\n\n");

    /* Configure measurement */
    si_meas_config_t config;
    si_meas_config_init(&config);
    config.data_rate_gbps = 8.0;
    config.sample_rate_gsps = 80.0;
    config.samples_per_acq = 4096;
    config.num_acquisitions = 64;
    config.bandwidth_ghz = 25.0;
    config.eye_config.histogram_v_min_mv = -500.0;
    config.eye_config.histogram_v_max_mv =  500.0;

    /* Run complete eye measurement with PCIe 3.0 mask */
    si_meas_result_t result;
    printf("Running eye diagram measurement...\n");
    int rc = si_meas_complete_eye(pcie3_waveform, &config, &result, "PCIe3");

    if (rc != 0) {
        printf("Eye measurement failed!\n");
        return 1;
    }

    /* Run jitter measurement */
    printf("Running jitter measurement...\n");
    rc = si_meas_complete_jitter(pcie3_waveform, &config, &result);

    /* ── Results and Compliance Check ── */

    printf("\n── PCIe 3.0 Compliance Results ──\n\n");

    /* Eye Height Check */
    int eye_height_pass = (result.eye.eye_height_mv >= PCIE3_MIN_EYE_HEIGHT_MV);
    printf("  Eye Height:     %8.2f mV  (limit: ≥ %.1f mV)  [%s]\n",
           result.eye.eye_height_mv, PCIE3_MIN_EYE_HEIGHT_MV,
           eye_height_pass ? "PASS✅" : "FAIL❌");

    /* Eye Width Check */
    int eye_width_pass = (result.eye.eye_width_ui >= PCIE3_MIN_EYE_WIDTH_UI);
    printf("  Eye Width:      %8.3f UI  (limit: ≥ %.2f UI)   [%s]\n",
           result.eye.eye_width_ui, PCIE3_MIN_EYE_WIDTH_UI,
           eye_width_pass ? "PASS✅" : "FAIL❌");

    /* TJ Check */
    double tj_ui = result.dual_dirac.tj_at_ber_12_ps / PCIE3_UI_PS;
    int tj_pass = (tj_ui <= PCIE3_MAX_TJ_UI);
    printf("  TJ@BER=1e-12:   %8.2f ps = %.3f UI (limit: ≤ %.2f UI) [%s]\n",
           result.dual_dirac.tj_at_ber_12_ps, tj_ui, PCIE3_MAX_TJ_UI,
           tj_pass ? "PASS✅" : "FAIL❌");

    /* RJ Check */
    int rj_pass = (result.dual_dirac.sigma_rj_ps <= PCIE3_MAX_RJ_SIGMA_PS);
    printf("  RJ (σ):         %8.2f ps  (limit: ≤ %.1f ps)   [%s]\n",
           result.dual_dirac.sigma_rj_ps, PCIE3_MAX_RJ_SIGMA_PS,
           rj_pass ? "PASS✅" : "FAIL❌");

    /* Mask Check */
    printf("  Eye Mask:       %s\n",
           result.eye_mask_pass ? "PASS✅" : "FAIL❌");

    /* Additional metrics */
    printf("\n── Additional Metrics ──\n");
    printf("  Eye Amplitude:  %8.2f mV\n", result.eye.eye_amplitude_mv);
    printf("  Q-Factor:       %8.2f\n", result.eye.q_factor);
    printf("  SNR:            %8.2f dB\n", result.eye.snr_db);
    printf("  Extinction:     %8.2f dB\n", result.eye.extinction_ratio_db);
    printf("  DJ (δδ):        %8.2f ps\n",
           result.dual_dirac.dj_delta_delta_ps);

    /* SI Score */
    double score = si_meas_compute_score(&result, 1e-12);
    printf("\n  SI Score:       %8.1f / 100\n", score);

    /* Overall compliance */
    int overall = eye_height_pass && eye_width_pass && tj_pass
                  && rj_pass && result.eye_mask_pass;
    printf("\n  ═══ OVERALL: %s ═══\n\n",
           overall ? "COMPLIANT ✅" : "NON-COMPLIANT ❌");

    si_meas_result_free(&result);
    return overall ? 0 : 1;
}

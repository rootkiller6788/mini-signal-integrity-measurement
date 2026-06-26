/**
 * @file dp_skew_compliance.c
 * @brief Compliance Testing Against Industry Standards Implementation
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L6 Canonical Problems, L7 Applications
 *
 * Implements compliance checking procedures for differential pair skew
 * and related signal integrity parameters against major industry standards:
 * PCIe Gen3/4/5, USB 3.2, HDMI 2.0/2.1, 10GbE/25GbE/100GbE, DDR5/LPDDR5.
 *
 * Each standard has specific limits for:
 * - Intra-pair skew (maximum allowed timing mismatch)
 * - Differential impedance (Z_min to Z_max range)
 * - Insertion loss (maximum loss at Nyquist frequency)
 * - Return loss (minimum return loss)
 * - Mode conversion (maximum SCD21)
 */

#include "dp_skew_defs.h"
#include "dp_skew_compliance.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* External functions */
extern double dp_skew_to_length(double skew_ps, double velocity_factor);

/* =========================================================================
 * L6 ? Standard-Specific Limit Lookup Tables
 * ========================================================================= */

typedef struct {
    dp_compliance_std_t standard;
    const char *name;
    double skew_max_ps;
    double z_diff_min;
    double z_diff_max;
    double max_il_db;
    double nyquist_freq_ghz;
    double min_rl_db;
    double max_scd_db;
} dp_standard_limits_t;

static const dp_standard_limits_t standard_limits[] = {
    { DP_COMPL_PCIE_GEN3,  "PCIe Gen3 (8 GT/s)",
      5.0,   68.0, 105.0,  22.0, 4.0,  -10.0, -20.0 },
    { DP_COMPL_PCIE_GEN4,  "PCIe Gen4 (16 GT/s)",
      3.5,   72.0, 105.0,  28.0, 8.0,  -10.0, -22.0 },
    { DP_COMPL_PCIE_GEN5,  "PCIe Gen5 (32 GT/s)",
      2.5,   75.0, 105.0,  36.0, 16.0, -8.0,  -25.0 },
    { DP_COMPL_USB32_GEN1, "USB 3.2 Gen1 (5 Gbps)",
      7.0,   72.0, 120.0,  12.0, 2.5,  -10.0, -18.0 },
    { DP_COMPL_USB32_GEN2, "USB 3.2 Gen2 (10 Gbps)",
      5.0,   72.0, 120.0,  23.0, 5.0,  -10.0, -20.0 },
    { DP_COMPL_HDMI_20,    "HDMI 2.0 (6 Gbps/lane)",
      15.0,  85.0, 115.0,  20.0, 3.0,  -15.0, -25.0 },
    { DP_COMPL_HDMI_21,    "HDMI 2.1 (12 Gbps/lane FRL)",
      10.0,  85.0, 115.0,  30.0, 6.0,  -12.0, -28.0 },
    { DP_COMPL_10GBE_KR,   "10GBASE-KR (10.3125 Gbps)",
      5.0,   80.0, 120.0,  15.0, 5.156, -10.0, -20.0 },
    { DP_COMPL_25GBE_KR,   "25GBASE-KR (25.78125 Gbps)",
      3.0,   80.0, 120.0,  30.0, 12.89, -8.0,  -25.0 },
    { DP_COMPL_100GBE_CR4, "100GBASE-CR4 (4x25.78125 Gbps)",
      2.0,   80.0, 120.0,  30.0, 12.89, -8.0,  -28.0 },
    { DP_COMPL_DDR5,       "DDR5 Differential Clock",
      2.0,   85.0, 115.0,  5.0,  2.1,  -12.0, -30.0 },
    { DP_COMPL_LPDDR5,     "LPDDR5 Differential Clock",
      1.5,   85.0, 115.0,  4.0,  1.6,  -12.0, -30.0 },
    { DP_COMPL_SATA_GEN3,  "SATA Gen3 (6 Gbps)",
      10.0,  85.0, 115.0,  10.0, 3.0,  -10.0, -18.0 },
    { DP_COMPL_CUSTOM,     "Custom (User-Defined)",
      1e6,   0.0,  1e6,    1e6,  100.0, 0.0,   0.0 },
    { 0, NULL, 0, 0, 0, 0, 0, 0, 0 }
};

static const dp_standard_limits_t *find_limits(dp_compliance_std_t std)
{
    for (int i = 0; standard_limits[i].name != NULL; i++) {
        if (standard_limits[i].standard == std)
            return &standard_limits[i];
    }
    return NULL;
}

/* =========================================================================
 * L7 ? Get Skew Limit for Standard
 * ========================================================================= */
int dp_compliance_get_skew_limit(dp_compliance_std_t standard,
                                  double *skew_max_ps_out)
{
    const dp_standard_limits_t *lim = find_limits(standard);
    if (!lim || !skew_max_ps_out) return -1;
    *skew_max_ps_out = lim->skew_max_ps;
    return 0;
}

/* =========================================================================
 * L7 ? Get Impedance Limits
 * ========================================================================= */
int dp_compliance_get_impedance_limits(dp_compliance_std_t standard,
                                        double *z_min_out, double *z_max_out)
{
    const dp_standard_limits_t *lim = find_limits(standard);
    if (!lim || !z_min_out || !z_max_out) return -1;
    *z_min_out = lim->z_diff_min;
    *z_max_out = lim->z_diff_max;
    return 0;
}

/* =========================================================================
 * L7 ? Get Insertion Loss Limit
 * ========================================================================= */
int dp_compliance_get_loss_limit(dp_compliance_std_t standard,
                                  double *max_loss_db_out,
                                  double *nyquist_freq_out)
{
    const dp_standard_limits_t *lim = find_limits(standard);
    if (!lim || !max_loss_db_out || !nyquist_freq_out) return -1;
    *max_loss_db_out = lim->max_il_db;
    *nyquist_freq_out = lim->nyquist_freq_ghz;
    return 0;
}

/* =========================================================================
 * L7 ? Get Return Loss Limit
 * ========================================================================= */
int dp_compliance_get_return_loss_limit(dp_compliance_std_t standard,
                                         double *rl_min_db_out,
                                         int *freq_range_out)
{
    const dp_standard_limits_t *lim = find_limits(standard);
    if (!lim || !rl_min_db_out || !freq_range_out) return -1;
    *rl_min_db_out = lim->min_rl_db;
    *freq_range_out = 0; /* 0 = DC to Nyquist */
    return 0;
}

/* =========================================================================
 * L7 ? Get Mode Conversion Limit
 * ========================================================================= */
int dp_compliance_get_mode_conversion_limit(dp_compliance_std_t standard,
                                             double *max_scd_db_out)
{
    const dp_standard_limits_t *lim = find_limits(standard);
    if (!lim || !max_scd_db_out) return -1;
    *max_scd_db_out = lim->max_scd_db;
    return 0;
}

/* =========================================================================
 * L6 ? Run Full Compliance Test Suite
 * =========================================================================
 *
 * Tests a differential pair against a specific standard by checking
 * all relevant parameters and providing a pass/fail verdict for each.
 *
 * Parameters checked:
 * 1. Intra-pair skew (from TDR or VNA measurement)
 * 2. Differential impedance (from TDR or VNA S-parameters)
 * 3. Insertion loss at Nyquist frequency
 * 4. Return loss
 * 5. Mode conversion (SCD21)
 * 6. Eye mask compliance (if eye data provided)
 */
int dp_compliance_run(dp_compliance_std_t standard,
                       const dp_skew_result_t *skew_result,
                       const dp_sparam_matrix_t *sparam,
                       const dp_eye_diagram_t *eye,
                       dp_compliance_report_t *report)
{
    if (!report) return -1;

    memset(report, 0, sizeof(dp_compliance_report_t));
    report->standard = standard;
    report->overall_pass = true;
    report->failed_items = 0;

    const dp_standard_limits_t *lim = find_limits(standard);
    if (!lim) return -1;

    /* 1. Intra-pair skew check */
    if (skew_result) {
        report->measured_intra_skew_ps = skew_result->skew_ps;
        report->max_allowed_skew_ps = lim->skew_max_ps;
        report->skew_pass = (fabs(skew_result->skew_ps) <= lim->skew_max_ps);
        if (!report->skew_pass) {
            report->failed_descriptions[report->failed_items] =
                "Intra-pair skew exceeds limit";
            report->failed_items++;
            report->overall_pass = false;
        }
    }

    /* 2. Differential impedance check */
    if (sparam && sparam->num_freq_points > 0) {
        /* Extract Z_diff from low-frequency SDD11 */
        double complex sdd11_dc = sparam->data[0].s_dd;
        double re = creal(sdd11_dc);
        /* Using real-part approximation for impedance */
        double z_diff = sparam->z0_diff * (1.0 + re) / (1.0 - re);
        if (fabs(1.0 - re) < 1e-15) z_diff = 1000.0;

        report->measured_diff_impedance = z_diff;
        report->diff_impedance_min = lim->z_diff_min;
        report->diff_impedance_max = lim->z_diff_max;
        report->impedance_pass = (z_diff >= lim->z_diff_min
                                   && z_diff <= lim->z_diff_max);
        if (!report->impedance_pass) {
            report->failed_descriptions[report->failed_items] =
                "Differential impedance out of range";
            report->failed_items++;
            report->overall_pass = false;
        }
    } else {
        report->impedance_pass = true; /* Not measured, assume pass */
    }

    /* 3. Insertion loss at Nyquist */
    if (sparam && sparam->num_freq_points > 0) {
        double nyquist = lim->nyquist_freq_ghz;
        double best_df = 1e100;
        double il_nyq = 0.0;
        for (size_t i = 0; i < sparam->num_freq_points; i++) {
            double df = fabs(sparam->freq_ghz[i] - nyquist);
            if (df < best_df) {
                best_df = df;
                double mag = cabs(sparam->data[i].s_dd);
                il_nyq = (mag > 1e-15) ? -20.0 * log10(mag) : 200.0;
            }
        }
        report->insertion_loss_db = il_nyq;
        report->max_insertion_loss_db = lim->max_il_db;
        report->loss_pass = (il_nyq <= lim->max_il_db);
        if (!report->loss_pass) {
            report->failed_descriptions[report->failed_items] =
                "Insertion loss exceeds limit";
            report->failed_items++;
            report->overall_pass = false;
        }
    } else {
        report->loss_pass = true;
    }

    /* 4. Return loss check */
    if (sparam && sparam->num_freq_points > 0) {
        double rl_worst = 200.0;
        for (size_t i = 0; i < sparam->num_freq_points; i++) {
            double mag = cabs(sparam->data[i].s_dd);
            double rl = (mag > 1e-15) ? -20.0 * log10(mag) : 200.0;
            if (rl < rl_worst) rl_worst = rl;
        }
        report->return_loss_db = rl_worst;
        report->min_return_loss_db = lim->min_rl_db;
        /* Return loss spec is typically "? X dB" meaning |RL| ? X */
        report->return_loss_pass = (fabs(rl_worst) >= fabs(lim->min_rl_db));
        if (!report->return_loss_pass) {
            report->failed_descriptions[report->failed_items] =
                "Return loss below minimum";
            report->failed_items++;
            report->overall_pass = false;
        }
    } else {
        report->return_loss_pass = true;
    }

    /* 5. Mode conversion check */
    if (sparam && sparam->num_freq_points > 0 && lim->max_scd_db < 0.0) {
        double scd_worst = -200.0;
        for (size_t i = 0; i < sparam->num_freq_points; i++) {
            double mag = cabs(sparam->data[i].s_cd);
            double scd = (mag > 1e-15) ? 20.0 * log10(mag) : -200.0;
            if (scd > scd_worst) scd_worst = scd;
        }
        report->mode_conversion_db = scd_worst;
        report->max_mode_conversion_db = lim->max_scd_db;
        report->mode_conv_pass = (scd_worst <= lim->max_scd_db);
        if (!report->mode_conv_pass) {
            report->failed_descriptions[report->failed_items] =
                "Mode conversion exceeds limit";
            report->failed_items++;
            report->overall_pass = false;
        }
    } else {
        report->mode_conv_pass = true;
    }

    /* 6. Eye mask check */
    if (eye) {
        if (eye->mask_hit_count > 0) {
            report->failed_descriptions[report->failed_items] =
                "Eye mask violations detected";
            report->failed_items++;
            report->overall_pass = false;
        }
    }

    return 0;
}

/* =========================================================================
 * L7 ? PCIe Jitter Budget Computation
 * =========================================================================
 *
 * PCIe Gen5 at 32 GT/s has stringent jitter requirements.
 * The reference clock intra-pair skew contributes to total jitter.
 *
 * Typical budget (PCIe Base Spec 5.0):
 *   TX total jitter:  0.15 UI pk-pk at BER 1e-12
 *   TX deterministic jitter: 0.10 UI pk-pk
 *   TX random jitter: 0.15 UI RMS
 *   Ref clock jitter: 0.5 ps RMS for 100 MHz HCSL clock
 *   Ref clock skew: 2.5 ps max intra-pair
 *   Channel: insertion loss + return loss + crosstalk
 *   RX: CTLE + DFE equalization capability
 */
int dp_compliance_pcie_jitter_budget(double skew_ps, char *budget_report)
{
    if (!budget_report) return -1;

    double ui_ps = 1000.0 / 32.0; /* PCIe Gen5: 32 GT/s = 31.25 ps UI */

    /* Budget items */
    double dj_budget_ui = 0.10;     /* TX DJ budget */
    double rj_budget_ui = 0.15;     /* TX RJ budget (RMS) */
    double rj_pk_pk_ui = rj_budget_ui * 14.069; /* At BER 1e-12 */
    double skew_ui = fabs(skew_ps) / ui_ps;
    double channel_budget_ui = 0.05; /* Channel ISI budget */

    double tj_budget_ui = dj_budget_ui + rj_pk_pk_ui;
    double total_used_ui = skew_ui + channel_budget_ui;
    double remaining_ui = tj_budget_ui - total_used_ui;

    snprintf(budget_report, 512,
        "=== PCIe Gen5 (32 GT/s) Jitter Budget ===\n"
        "UI interval:              %.2f ps\n"
        "Intra-pair skew:          %.2f ps (%.3f UI)\n"
        "TX DJ budget:             %.3f UI\n"
        "TX RJ budget (pk-pk):     %.3f UI (at BER 1e-12)\n"
        "Total TJ budget:          %.3f UI\n"
        "Channel + skew used:      %.3f UI\n"
        "Remaining margin:         %.3f UI\n"
        "Verdict:                  %s\n"
        "========================================\n",
        ui_ps, fabs(skew_ps), skew_ui,
        dj_budget_ui, rj_pk_pk_ui, tj_budget_ui,
        total_used_ui, remaining_ui,
        (remaining_ui > 0.02) ? "PASS (sufficient margin)"
                              : "MARGINAL / FAIL (insufficient margin)");

    return 0;
}

/* =========================================================================
 * L7 ? USB 3.2 Gen2 Link Margin
 * =========================================================================
 *
 * USB 3.2 Gen2 uses 128b/132b encoding at 10 Gbps.
 * Link margin considers the cumulative degradation:
 * Margin = Available_Budget - IL - RL_penalty - Crosstalk - Skew_penalty
 */
int dp_compliance_usb32_link_margin(double insertion_loss_db,
                                     double return_loss_db,
                                     double skew_ps, double *margin_db_out)
{
    if (!margin_db_out) return -1;

    /* USB 3.2 Gen2 link budget (typical) */
    double budget_db = 23.0; /* Total available SNR budget */

    /* Return loss penalty: ~0.2 dB per 1 dB below -10 dB */
    double rl_penalty = 0.0;
    if (return_loss_db > -10.0) {
        rl_penalty = (-10.0 - return_loss_db) * 0.2;
        if (rl_penalty < 0.0) rl_penalty = 0.0;
    }

    /* Skew penalty: ~0.5 dB per ps of skew beyond 2 ps */
    double skew_penalty = 0.0;
    if (fabs(skew_ps) > 2.0) {
        skew_penalty = (fabs(skew_ps) - 2.0) * 0.5;
    }

    double total_degradation = insertion_loss_db + rl_penalty + skew_penalty;
    *margin_db_out = budget_db - total_degradation;

    return 0;
}

/* =========================================================================
 * L7 ? HDMI 2.1 FRL Skew Compliance
 * =========================================================================
 *
 * HDMI 2.1 FRL (Fixed Rate Link) operates at 3, 6, 8, 10, or 12 Gbps
 * per lane across 3 or 4 lanes. The receiver performs deskew across
 * lanes, but intra-pair skew on each lane must still be within limits.
 */
int dp_compliance_hdmi_frl_skew(const double *lane_skews_ps,
                                 const double *inter_pair_skew,
                                 int num_lanes,
                                 dp_compliance_report_t *report)
{
    if (!lane_skews_ps || !report) return -1;
    if (num_lanes < 3 || num_lanes > 4) return -1;

    memset(report, 0, sizeof(dp_compliance_report_t));
    report->standard = DP_COMPL_HDMI_21;
    report->overall_pass = true;

    const double max_intra_skew = 10.0;  /* ps per HDMI 2.1 */
    const double max_inter_skew = 1200.0; /* ps inter-pair, compensated by deskew */

    /* Check intra-pair skew for each lane */
    double worst_intra = 0.0;
    for (int i = 0; i < num_lanes; i++) {
        if (fabs(lane_skews_ps[i]) > worst_intra)
            worst_intra = fabs(lane_skews_ps[i]);
    }

    report->measured_intra_skew_ps = worst_intra;
    report->max_allowed_skew_ps = max_intra_skew;
    report->skew_pass = (worst_intra <= max_intra_skew);

    if (!report->skew_pass) {
        report->failed_descriptions[report->failed_items] =
            "HDMI FRL intra-pair skew exceeds limit";
        report->failed_items++;
        report->overall_pass = false;
    }

    /* Check inter-pair skew */
    if (inter_pair_skew) {
        double worst_inter = 0.0;
        for (int i = 0; i < num_lanes * (num_lanes - 1) / 2; i++) {
            if (fabs(inter_pair_skew[i]) > worst_inter)
                worst_inter = fabs(inter_pair_skew[i]);
        }
        if (worst_inter > max_inter_skew) {
            report->failed_descriptions[report->failed_items] =
                "HDMI FRL inter-pair skew exceeds deskew capability";
            report->failed_items++;
            report->overall_pass = false;
        }
    }

    return 0;
}

/* =========================================================================
 * L7 ? DDR5 Differential Clock Timing Margin
 * =========================================================================
 *
 * DDR5 uses differential clock (CK_t/CK_c) for all timing references.
 * Intra-pair skew on the clock reduces the effective timing window
 * for data capture (tDQS2DQ, tCK).
 *
 * For DDR5-8400 (4200 MHz clock):
 *   tCK = 1 / (4200e6) ? 238 ps
 *   Setup+Hold window ? tCK/4 ? 60 ps
 *   Clock skew directly consumes this margin
 */
int dp_compliance_ddr5_timing_margin(double clock_freq_mhz, double skew_ps,
                                      double dq_skew_ps,
                                      double *timing_margin_ps_out)
{
    if (!timing_margin_ps_out || clock_freq_mhz <= 0.0) return -1;

    double tCK_ps = 1.0e6 / clock_freq_mhz; /* Clock period in ps */
    double ui_ps = tCK_ps / 2.0; /* DDR: 2 data transfers per clock */

    /* DDR5 timing parameters (typical) */
    double tDQS2DQ_max = 60.0; /* DQS to DQ skew maximum (ps) */
    double jitter_budget_ps = 0.02 * tCK_ps; /* 2% of tCK for jitter */
    double drift_margin_ps = 0.015 * tCK_ps; /* 1.5% for drift */

    double total_skew_penalty = fabs(skew_ps) + fabs(dq_skew_ps);
    double total_margin = ui_ps - jitter_budget_ps - drift_margin_ps;
    *timing_margin_ps_out = total_margin - total_skew_penalty;

    return 0;
}

/* =========================================================================
 * L6 ? Design Serpentine for Skew Compensation
 * =========================================================================
 *
 * Given a measured skew, computes the serpentine (meander) structure
 * needed to add precise delay to the shorter leg.
 *
 * Serpentine design parameters:
 * - Number of segments (folds)
 * - Segment length (straight portion between folds)
 * - Segment spacing (gap between parallel segments)
 * - Total added length = N_segments ? (segment_length + ??R_corner)
 *
 * Added delay = total_added_length / (c ? vf)
 */
int dp_compliance_design_serpentine(double skew_to_compensate_ps,
                                     double velocity_factor,
                                     dp_serpentine_t *serpentine)
{
    if (!serpentine) return -1;
    if (velocity_factor <= 0.0 || skew_to_compensate_ps <= 0.0) return -1;

    memset(serpentine, 0, sizeof(dp_serpentine_t));

    serpentine->target_delay_ps = skew_to_compensate_ps;
    serpentine->velocity_factor = velocity_factor;

    /* Convert delay to length: L = t_delay ? c ? vf */
    double total_length_mm = skew_to_compensate_ps * DP_C_LIGHT
                            * velocity_factor * 1e-12 * 1e3;

    /* Design serpentine with practical constraints */
    serpentine->segment_spacing_mm = 1.0; /* 1mm spacing (typical design rule) */
    serpentine->segment_length_mm = 5.0;  /* 5mm straight segment */
    serpentine->corner_radius_mm = 0.5;   /* 0.5mm corner radius */

    /* Each fold adds: 2 ? segment_length + ? ? corner_radius */
    double length_per_fold = 2.0 * serpentine->segment_length_mm
                           + M_PI * serpentine->corner_radius_mm;

    /* Number of whole folds needed */
    int num_folds = (int)ceil(total_length_mm / length_per_fold);
    if (num_folds < 1) num_folds = 1;

    serpentine->num_segments = num_folds;
    serpentine->total_length_mm = num_folds * length_per_fold;
    /* total_length_mm [mm] * (1e-3 m/mm) / (c * vf) [m/s] * 1e12 [ps/s] = ps
     * Net factor = 1e9 */
    serpentine->added_delay_ps = serpentine->total_length_mm * 1e-3
                               / (DP_C_LIGHT * velocity_factor) * 1e12;

    /* Estimate insertion loss from serpentine:
     * Roughly 0.1 dB per cm of additional trace at 10 GHz on FR-4 */
    double extra_cm = (serpentine->total_length_mm - 0.0) / 10.0;
    serpentine->insertion_loss_db = extra_cm * 0.1;

    /* Impedance perturbation from coupling between serpentine segments */
    double spacing_ratio = serpentine->segment_spacing_mm / 1.0;
    serpentine->impedance_perturbation_pct = 2.0 / (spacing_ratio * spacing_ratio);

    return 0;
}

/* =========================================================================
 * L7 ? Format Compliance Report
 * =========================================================================
 *
 * Generates a human-readable text report from the compliance data
 * structure, suitable for display, logging, or test reports.
 */
int dp_compliance_format_report(const dp_compliance_report_t *report,
                                 char *buffer, size_t buf_size)
{
    if (!report || !buffer || buf_size < 256) return -1;

    const dp_standard_limits_t *lim = find_limits(report->standard);
    const char *std_name = lim ? lim->name : "Unknown Standard";

    int written = snprintf(buffer, buf_size,
        "==========================================================\n"
        " DIFFERENTIAL PAIR COMPLIANCE REPORT\n"
        " Standard: %s\n"
        "==========================================================\n"
        " Intra-Pair Skew:    %8.2f ps  (limit: %6.2f ps)  [%s]\n"
        " Diff Impedance:     %8.2f ?   (range: %.0f-%.0f ?) [%s]\n"
        " Insertion Loss:     %8.2f dB  (limit: %6.2f dB)  [%s]\n"
        " Return Loss:        %8.2f dB  (limit: %6.2f dB)  [%s]\n"
        " Mode Conversion:    %8.2f dB  (limit: %6.2f dB)  [%s]\n"
        "==========================================================\n"
        " Overall Verdict:    %s\n"
        " Failed Items:       %d\n"
        "==========================================================\n",
        std_name,
        report->measured_intra_skew_ps, report->max_allowed_skew_ps,
        report->skew_pass ? "PASS" : "FAIL",
        report->measured_diff_impedance,
        report->diff_impedance_min, report->diff_impedance_max,
        report->impedance_pass ? "PASS" : "FAIL",
        report->insertion_loss_db, report->max_insertion_loss_db,
        report->loss_pass ? "PASS" : "FAIL",
        report->return_loss_db, report->min_return_loss_db,
        report->return_loss_pass ? "PASS" : "FAIL",
        report->mode_conversion_db, report->max_mode_conversion_db,
        report->mode_conv_pass ? "PASS" : "FAIL",
        report->overall_pass ? "PASS ?" : "FAIL ?",
        report->failed_items
    );

    if (report->failed_items > 0) {
        written += snprintf(buffer + written, buf_size - written,
            "\nFailed Items Detail:\n");
        for (int i = 0; i < report->failed_items && i < 16; i++) {
            if (report->failed_descriptions[i]) {
                written += snprintf(buffer + written, buf_size - written,
                    "  [%d] %s\n", i + 1, report->failed_descriptions[i]);
            }
        }
    }

    return written;
}

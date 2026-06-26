/**
 * @file compliance_limits.c
 * @brief Specification limits and eye mask definitions
 *
 * Implements the quantitative compliance limits and eye mask
 * geometries for HDMI, USB, and PCIe standards. These values
 * come from the official compliance test specifications.
 *
 * Knowledge Coverage:
 *   L1 Definitions: HDMITMDSLimits, USBLimits, PCIeLimits
 *   L2 Core Concepts: Compliance testing methodology
 *   L6 Canonical Problems: Standard-specific mask generation
 *   L7 Applications: Real-world spec limits for certification
 *
 * Reference:
 *   - HDMI CTS 2.1, USB 3.2 CTS, PCIe Base Spec Rev 5.0
 */

#include "compliance_limits.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L1: Definitions — Standard eye mask construction
 * ========================================================================== */

void compliance_mask_hdmi_tmds(
    EyeMaskPolygon *mask,
    double voltage_swing_mV)
{
    if (mask == NULL) return;

    memset(mask, 0, sizeof(EyeMaskPolygon));
    mask->is_forbidden = true;
    snprintf(mask->name, sizeof(mask->name), "HDMI TMDS Eye Mask");

    /* HDMI TMDS eye mask is a diamond/hexagon centered in the eye.
     * Reference: HDMI CTS 2.1 Figure 6-1.
     *
     * In unit-interval (UI) coordinates, the forbidden region is
     * defined as a polygon with vertices at:
     *
     * The mask is typically specified as a fraction of the nominal
     * eye: 75% of bit period wide, 30% of amplitude tall.
     */

    double amp = voltage_swing_mV / 1000.0;  /* Convert mV to V */
    double mask_width_UI  = 0.25;   /* 25% of UI */
    double mask_height_V  = 0.30 * amp;  /* 30% of amplitude */
    double mask_center_Y = 0.0;

    /* Hexagonal mask: 6 vertices */
    mask->vertices[0].time_ui = -mask_width_UI * 0.5;
    mask->vertices[0].voltage = mask_center_Y + mask_height_V * 0.5;

    mask->vertices[1].time_ui = 0.0;
    mask->vertices[1].voltage = mask_center_Y + mask_height_V;

    mask->vertices[2].time_ui = mask_width_UI * 0.5;
    mask->vertices[2].voltage = mask_center_Y + mask_height_V * 0.5;

    mask->vertices[3].time_ui = mask_width_UI * 0.5;
    mask->vertices[3].voltage = mask_center_Y - mask_height_V * 0.5;

    mask->vertices[4].time_ui = 0.0;
    mask->vertices[4].voltage = mask_center_Y - mask_height_V;

    mask->vertices[5].time_ui = -mask_width_UI * 0.5;
    mask->vertices[5].voltage = mask_center_Y - mask_height_V * 0.5;

    mask->vertex_count = 6;
}

void compliance_mask_usb3_tx(
    EyeMaskPolygon *mask,
    double voltage_swing_mV)
{
    if (mask == NULL) return;

    memset(mask, 0, sizeof(EyeMaskPolygon));
    mask->is_forbidden = true;
    snprintf(mask->name, sizeof(mask->name), "USB 3.2 TX Eye Mask");

    /* USB 3.2 Spec Figure 6-27: Transmitter Eye Mask
     * For SuperSpeed (5 Gbps):
     * - Absolute amplitude limits define the mask boundaries
     * - Mask width is typically 0.3 UI
     * - Mask height is 150 mV differential (for 800-1200 mV swing)
     */

    (void)(voltage_swing_mV / 1000.0);
    double mask_width_UI = 0.30;
    double mask_height_V = 0.175;  /* USB spec: ~175 mV */

    /* Rectangular mask with chamfered corners */
    mask->vertices[0].time_ui = -mask_width_UI * 0.5 + 0.05;
    mask->vertices[0].voltage = -mask_height_V * 0.5 + 0.02;

    mask->vertices[1].time_ui = -mask_width_UI * 0.5;
    mask->vertices[1].voltage = -mask_height_V * 0.5;

    mask->vertices[2].time_ui = -mask_width_UI * 0.5;
    mask->vertices[2].voltage =  mask_height_V * 0.5;

    mask->vertices[3].time_ui = -mask_width_UI * 0.5 + 0.05;
    mask->vertices[3].voltage =  mask_height_V * 0.5 - 0.02;

    mask->vertices[4].time_ui =  mask_width_UI * 0.5 - 0.05;
    mask->vertices[4].voltage =  mask_height_V * 0.5 - 0.02;

    mask->vertices[5].time_ui =  mask_width_UI * 0.5;
    mask->vertices[5].voltage =  mask_height_V * 0.5;

    mask->vertices[6].time_ui =  mask_width_UI * 0.5;
    mask->vertices[6].voltage = -mask_height_V * 0.5;

    mask->vertices[7].time_ui =  mask_width_UI * 0.5 - 0.05;
    mask->vertices[7].voltage = -mask_height_V * 0.5 + 0.02;

    mask->vertex_count = 8;
}

void compliance_mask_pcie_tx(
    EyeMaskPolygon *mask,
    int gen,
    double voltage_swing_mV)
{
    if (mask == NULL) return;

    memset(mask, 0, sizeof(EyeMaskPolygon));
    mask->is_forbidden = true;

    /* PCIe Base Spec Rev 5.0 Figure 8-10 */
    double amp = voltage_swing_mV / 1000.0;

    /* Mask dimensions scale with generation */
    double mask_width_UI, mask_height_V;

    switch (gen) {
        case 1:
            snprintf(mask->name, sizeof(mask->name), "PCIe 1.0 TX Eye Mask");
            mask_width_UI = 0.30;
            mask_height_V = 0.25 * amp;
            break;
        case 2:
            snprintf(mask->name, sizeof(mask->name), "PCIe 2.0 TX Eye Mask");
            mask_width_UI = 0.32;
            mask_height_V = 0.25 * amp;
            break;
        case 3:
            snprintf(mask->name, sizeof(mask->name), "PCIe 3.0 TX Eye Mask");
            mask_width_UI = 0.30;
            mask_height_V = 0.15 * amp;
            break;
        case 4:
            snprintf(mask->name, sizeof(mask->name), "PCIe 4.0 TX Eye Mask");
            mask_width_UI = 0.28;
            mask_height_V = 0.12 * amp;
            break;
        case 5:
            snprintf(mask->name, sizeof(mask->name), "PCIe 5.0 TX Eye Mask");
            mask_width_UI = 0.25;
            mask_height_V = 0.10 * amp;
            break;
        case 6:
            snprintf(mask->name, sizeof(mask->name), "PCIe 6.0 PAM4 TX Eye Mask");
            /* PAM4 has three eyes — mask applies to each */
            mask_width_UI = 0.20;
            mask_height_V = 0.05 * amp;
            break;
        default:
            mask_width_UI = 0.30;
            mask_height_V = 0.20 * amp;
            break;
    }

    /* Hexagonal/diamond mask shape (PCIe standard shape) */
    mask->vertices[0].time_ui = -mask_width_UI * 0.5;
    mask->vertices[0].voltage = 0.0;

    mask->vertices[1].time_ui = 0.0;
    mask->vertices[1].voltage = mask_height_V;

    mask->vertices[2].time_ui = mask_width_UI * 0.5;
    mask->vertices[2].voltage = 0.0;

    mask->vertices[3].time_ui = 0.0;
    mask->vertices[3].voltage = -mask_height_V;

    mask->vertex_count = 4;
}

/* ==========================================================================
 * L4: Fundamental Laws — Jitter budget lookup
 * ========================================================================== */

int compliance_jitter_budget(
    ComplianceStandard standard,
    double *tj_max_UI,
    double *dj_max_UI,
    double *rj_rms_max_UI,
    double *target_ber)
{
    if (tj_max_UI == NULL || dj_max_UI == NULL ||
        rj_rms_max_UI == NULL || target_ber == NULL) return -1;

    switch (standard) {
        case STANDARD_HDMI_1_4:
            *tj_max_UI = 0.30;    /* 0.30 UI at BER=1e-9 */
            *dj_max_UI = 0.15;
            *rj_rms_max_UI = 0.02;
            *target_ber = 1e-9;
            break;
        case STANDARD_HDMI_2_0:
            *tj_max_UI = 0.30;
            *dj_max_UI = 0.15;
            *rj_rms_max_UI = 0.02;
            *target_ber = 1e-9;
            break;
        case STANDARD_HDMI_2_1_FRL:
            *tj_max_UI = 0.25;     /* Tighter for 12 Gbps */
            *dj_max_UI = 0.12;
            *rj_rms_max_UI = 0.015;
            *target_ber = 1e-12;
            break;
        case STANDARD_USB_3_0:
            *tj_max_UI = 0.30;
            *dj_max_UI = 0.18;
            *rj_rms_max_UI = 0.025;
            *target_ber = 1e-12;
            break;
        case STANDARD_USB_3_1_GEN2:
            *tj_max_UI = 0.28;
            *dj_max_UI = 0.15;
            *rj_rms_max_UI = 0.020;
            *target_ber = 1e-12;
            break;
        case STANDARD_USB_4_0_GEN3:
            *tj_max_UI = 0.25;
            *dj_max_UI = 0.12;
            *rj_rms_max_UI = 0.015;
            *target_ber = 1e-12;
            break;
        case STANDARD_PCIE_1_0:
            *tj_max_UI = 0.30;
            *dj_max_UI = 0.15;
            *rj_rms_max_UI = 0.02;
            *target_ber = 1e-12;
            break;
        case STANDARD_PCIE_2_0:
            *tj_max_UI = 0.30;
            *dj_max_UI = 0.15;
            *rj_rms_max_UI = 0.02;
            *target_ber = 1e-12;
            break;
        case STANDARD_PCIE_3_0:
            *tj_max_UI = 0.28;
            *dj_max_UI = 0.14;
            *rj_rms_max_UI = 0.018;
            *target_ber = 1e-12;
            break;
        case STANDARD_PCIE_4_0:
            *tj_max_UI = 0.25;
            *dj_max_UI = 0.12;
            *rj_rms_max_UI = 0.015;
            *target_ber = 1e-12;
            break;
        case STANDARD_PCIE_5_0:
            *tj_max_UI = 0.22;
            *dj_max_UI = 0.10;
            *rj_rms_max_UI = 0.012;
            *target_ber = 1e-12;
            break;
        case STANDARD_PCIE_6_0:
            *tj_max_UI = 0.18;     /* PAM4 tighter budget */
            *dj_max_UI = 0.08;
            *rj_rms_max_UI = 0.010;
            *target_ber = 1e-12;
            break;
        case STANDARD_USB_2_0_HS:
            *tj_max_UI = 0.35;
            *dj_max_UI = 0.20;
            *rj_rms_max_UI = 0.03;
            *target_ber = 1e-9;
            break;
        default:
            return -1;
    }

    return 0;
}

/* ==========================================================================
 * L1: Definitions — Standard limit lookups
 * ========================================================================== */

int compliance_get_hdmi_tmds_limits(
    ComplianceStandard standard,
    HDMITMDSLimits *limits)
{
    if (limits == NULL) return -1;

    memset(limits, 0, sizeof(HDMITMDSLimits));

    switch (standard) {
        case STANDARD_HDMI_1_4:
            limits->standard = STANDARD_HDMI_1_4;
            limits->data_rate_Gbps = 3.4;
            limits->vswing_min_mV = 400.0;
            limits->vswing_max_mV = 1200.0;
            limits->rise_time_max_ps = 200.0;
            limits->fall_time_max_ps = 200.0;
            limits->intra_pair_skew_max_ps = 50.0;
            limits->inter_pair_skew_max_ps = 100.0;
            limits->tj_max_UI = 0.30;
            limits->dj_max_UI = 0.15;
            limits->rj_rms_max_UI = 0.02;
            limits->eye_height_min_mV = 150.0;
            limits->eye_width_min_UI = 0.50;
            limits->clock_jitter_max_ps = 100.0;
            break;

        case STANDARD_HDMI_2_0:
            limits->standard = STANDARD_HDMI_2_0;
            limits->data_rate_Gbps = 6.0;
            limits->vswing_min_mV = 400.0;
            limits->vswing_max_mV = 1200.0;
            limits->rise_time_max_ps = 170.0;
            limits->fall_time_max_ps = 170.0;
            limits->intra_pair_skew_max_ps = 40.0;
            limits->inter_pair_skew_max_ps = 80.0;
            limits->tj_max_UI = 0.30;
            limits->dj_max_UI = 0.15;
            limits->rj_rms_max_UI = 0.02;
            limits->eye_height_min_mV = 150.0;
            limits->eye_width_min_UI = 0.55;
            limits->clock_jitter_max_ps = 80.0;
            break;

        default:
            return -1;
    }

    return 0;
}

int compliance_get_usb_limits(
    ComplianceStandard standard,
    USBLimits *limits)
{
    if (limits == NULL) return -1;

    memset(limits, 0, sizeof(USBLimits));

    switch (standard) {
        case STANDARD_USB_3_0:
            limits->standard = STANDARD_USB_3_0;
            limits->data_rate_Gbps = 5.0;
            limits->vtx_diff_pp_min_mV = 800.0;
            limits->vtx_diff_pp_max_mV = 1200.0;
            limits->trise_max_ps = 50.0;
            limits->tfall_max_ps = 50.0;
            limits->tj_before_eq_max_UI = 0.30;
            limits->tj_after_eq_max_UI = 0.15;
            limits->rj_before_eq_rms_max_UI = 0.025;
            limits->eye_height_min_mV = 100.0;
            limits->eye_width_min_UI = 0.50;
            limits->ssc_freq_dev_max_ppm = 5000.0;
            limits->ssc_rate_max_kHz = 33.0;
            limits->ssc_rate_min_kHz = 30.0;
            break;

        case STANDARD_USB_3_1_GEN2:
            limits->standard = STANDARD_USB_3_1_GEN2;
            limits->data_rate_Gbps = 10.0;
            limits->vtx_diff_pp_min_mV = 800.0;
            limits->vtx_diff_pp_max_mV = 1200.0;
            limits->trise_max_ps = 35.0;
            limits->tfall_max_ps = 35.0;
            limits->tj_before_eq_max_UI = 0.28;
            limits->tj_after_eq_max_UI = 0.12;
            limits->rj_before_eq_rms_max_UI = 0.020;
            limits->eye_height_min_mV = 80.0;
            limits->eye_width_min_UI = 0.50;
            limits->ssc_freq_dev_max_ppm = 5000.0;
            limits->ssc_rate_max_kHz = 33.0;
            limits->ssc_rate_min_kHz = 30.0;
            break;

        case STANDARD_USB_4_0_GEN3:
            limits->standard = STANDARD_USB_4_0_GEN3;
            limits->data_rate_Gbps = 20.0;  /* Per-lane Gen 3 */
            limits->vtx_diff_pp_min_mV = 750.0;
            limits->vtx_diff_pp_max_mV = 1200.0;
            limits->trise_max_ps = 25.0;
            limits->tfall_max_ps = 25.0;
            limits->tj_before_eq_max_UI = 0.25;
            limits->tj_after_eq_max_UI = 0.10;
            limits->rj_before_eq_rms_max_UI = 0.015;
            limits->eye_height_min_mV = 60.0;
            limits->eye_width_min_UI = 0.50;
            limits->ssc_freq_dev_max_ppm = 5000.0;
            limits->ssc_rate_max_kHz = 33.0;
            limits->ssc_rate_min_kHz = 30.0;
            break;

        default:
            return -1;
    }

    return 0;
}

int compliance_get_pcie_limits(
    ComplianceStandard standard,
    PCIeLimits *limits)
{
    if (limits == NULL) return -1;

    memset(limits, 0, sizeof(PCIeLimits));

    switch (standard) {
        case STANDARD_PCIE_1_0:
            limits->standard = STANDARD_PCIE_1_0;
            limits->data_rate_GTps = 2.5;
            limits->nyquist_freq_GHz = 1.25;
            limits->vtx_diff_pp_min_mV = 800.0;
            limits->vtx_diff_pp_max_mV = 1200.0;
            limits->vtx_deemphasis_min_dB = 3.0;
            limits->vtx_deemphasis_max_dB = 4.0;
            limits->vtx_preshoot_min_dB = 0.0;
            limits->vtx_preshoot_max_dB = 0.0;
            limits->tj_tx_max_UI = 0.30;
            limits->dj_tx_max_UI = 0.15;
            limits->rj_tx_rms_max_UI = 0.02;
            limits->eye_height_tx_min_mV = 175.0;
            limits->eye_width_tx_min_UI = 0.50;
            limits->eye_height_rx_min_mV = 100.0;
            limits->eye_width_rx_min_UI = 0.40;
            limits->ssc_freq_dev_ppm = 5000.0;
            limits->ssc_rate_kHz = 30.0;
            limits->channel_il_max_dB = 15.0;
            limits->eq_convergence_max_ms = 400.0;
            break;

        case STANDARD_PCIE_2_0:
            limits->standard = STANDARD_PCIE_2_0;
            limits->data_rate_GTps = 5.0;
            limits->nyquist_freq_GHz = 2.5;
            limits->vtx_diff_pp_min_mV = 800.0;
            limits->vtx_diff_pp_max_mV = 1200.0;
            limits->vtx_deemphasis_min_dB = 3.0;
            limits->vtx_deemphasis_max_dB = 4.5;
            limits->vtx_preshoot_min_dB = 0.0;
            limits->vtx_preshoot_max_dB = 0.0;
            limits->tj_tx_max_UI = 0.30;
            limits->dj_tx_max_UI = 0.15;
            limits->rj_tx_rms_max_UI = 0.02;
            limits->eye_height_tx_min_mV = 175.0;
            limits->eye_width_tx_min_UI = 0.50;
            limits->eye_height_rx_min_mV = 100.0;
            limits->eye_width_rx_min_UI = 0.40;
            limits->ssc_freq_dev_ppm = 5000.0;
            limits->ssc_rate_kHz = 30.0;
            limits->channel_il_max_dB = 20.0;
            limits->eq_convergence_max_ms = 200.0;
            break;

        case STANDARD_PCIE_3_0:
            limits->standard = STANDARD_PCIE_3_0;
            limits->data_rate_GTps = 8.0;
            limits->nyquist_freq_GHz = 4.0;
            limits->vtx_diff_pp_min_mV = 600.0;
            limits->vtx_diff_pp_max_mV = 1300.0;
            limits->vtx_deemphasis_min_dB = 2.5;
            limits->vtx_deemphasis_max_dB = 4.5;
            limits->vtx_preshoot_min_dB = 0.0;
            limits->vtx_preshoot_max_dB = 3.0;
            limits->tj_tx_max_UI = 0.28;
            limits->dj_tx_max_UI = 0.14;
            limits->rj_tx_rms_max_UI = 0.018;
            limits->eye_height_tx_min_mV = 100.0;
            limits->eye_width_tx_min_UI = 0.45;
            limits->eye_height_rx_min_mV = 65.0;
            limits->eye_width_rx_min_UI = 0.35;
            limits->ssc_freq_dev_ppm = 5000.0;
            limits->ssc_rate_kHz = 30.0;
            limits->channel_il_max_dB = 22.0;
            limits->eq_convergence_max_ms = 100.0;
            break;

        case STANDARD_PCIE_4_0:
            limits->standard = STANDARD_PCIE_4_0;
            limits->data_rate_GTps = 16.0;
            limits->nyquist_freq_GHz = 8.0;
            limits->vtx_diff_pp_min_mV = 500.0;
            limits->vtx_diff_pp_max_mV = 1300.0;
            limits->vtx_deemphasis_min_dB = 2.5;
            limits->vtx_deemphasis_max_dB = 5.0;
            limits->vtx_preshoot_min_dB = 0.0;
            limits->vtx_preshoot_max_dB = 3.5;
            limits->tj_tx_max_UI = 0.25;
            limits->dj_tx_max_UI = 0.12;
            limits->rj_tx_rms_max_UI = 0.015;
            limits->eye_height_tx_min_mV = 80.0;
            limits->eye_width_tx_min_UI = 0.40;
            limits->eye_height_rx_min_mV = 40.0;
            limits->eye_width_rx_min_UI = 0.30;
            limits->ssc_freq_dev_ppm = 5000.0;
            limits->ssc_rate_kHz = 30.0;
            limits->channel_il_max_dB = 28.0;
            limits->eq_convergence_max_ms = 50.0;
            break;

        case STANDARD_PCIE_5_0:
            limits->standard = STANDARD_PCIE_5_0;
            limits->data_rate_GTps = 32.0;
            limits->nyquist_freq_GHz = 16.0;
            limits->vtx_diff_pp_min_mV = 400.0;
            limits->vtx_diff_pp_max_mV = 1300.0;
            limits->vtx_deemphasis_min_dB = 2.5;
            limits->vtx_deemphasis_max_dB = 6.0;
            limits->vtx_preshoot_min_dB = 0.0;
            limits->vtx_preshoot_max_dB = 4.0;
            limits->tj_tx_max_UI = 0.22;
            limits->dj_tx_max_UI = 0.10;
            limits->rj_tx_rms_max_UI = 0.012;
            limits->eye_height_tx_min_mV = 60.0;
            limits->eye_width_tx_min_UI = 0.35;
            limits->eye_height_rx_min_mV = 25.0;
            limits->eye_width_rx_min_UI = 0.25;
            limits->ssc_freq_dev_ppm = 5000.0;
            limits->ssc_rate_kHz = 30.0;
            limits->channel_il_max_dB = 36.0;
            limits->eq_convergence_max_ms = 25.0;
            break;

        case STANDARD_PCIE_6_0:
            limits->standard = STANDARD_PCIE_6_0;
            limits->data_rate_GTps = 64.0;
            limits->nyquist_freq_GHz = 32.0;
            limits->vtx_diff_pp_min_mV = 350.0;
            limits->vtx_diff_pp_max_mV = 1200.0;
            limits->vtx_deemphasis_min_dB = 2.0;
            limits->vtx_deemphasis_max_dB = 6.0;
            limits->vtx_preshoot_min_dB = 0.0;
            limits->vtx_preshoot_max_dB = 4.0;
            limits->tj_tx_max_UI = 0.18;   /* PAM4 — tighter jitter budget */
            limits->dj_tx_max_UI = 0.08;
            limits->rj_tx_rms_max_UI = 0.010;
            limits->eye_height_tx_min_mV = 15.0;  /* PAM4: 1/3 of NRZ eye */
            limits->eye_width_tx_min_UI = 0.30;
            limits->eye_height_rx_min_mV = 8.0;
            limits->eye_width_rx_min_UI = 0.20;
            limits->ssc_freq_dev_ppm = 5000.0;
            limits->ssc_rate_kHz = 30.0;
            limits->channel_il_max_dB = 40.0;    /* Higher loss allowed with FEC */
            limits->eq_convergence_max_ms = 20.0;
            break;

        default:
            return -1;
    }

    return 0;
}

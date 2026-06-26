/**
 * @file compliance_limits.h
 * @brief Specification limits and eye masks for compliance standards
 *
 * Defines the quantitative test limits, eye mask definitions, and
 * compliance thresholds for HDMI, USB, and PCIe physical layer
 * compliance testing.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Specification limit tables, eye mask geometries
 *   L2 Core Concepts: Compliance certification, pass/fail criteria
 *   L4 Fundamental Laws: Link budget, jitter budget decomposition
 *   L7 Applications: Real-world certification limits from industry specs
 *
 * Reference:
 *   - HDMI Compliance Test Specification (CTS) 2.1
 *   - USB 3.2 Compliance Test Specification
 *   - PCI Express Base Specification Rev 5.0
 *   - USB4 Compliance Test Specification
 * Course Mapping: Stanford EE359, Berkeley EE105, ETH 227-0436
 */

#ifndef COMPLIANCE_LIMITS_H
#define COMPLIANCE_LIMITS_H

#include "compliance_test.h"
#include "eye_diagram.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — Per-standard compliance limits
 * ========================================================================== */

/**
 * @brief HDMI TMDS compliance limits by speed grade.
 *
 * Source: HDMI CTS 2.1 §6.2 (TMDS Electrical Tests)
 */
typedef struct {
    ComplianceStandard standard;       /* HDMI standard ID                 */
    double data_rate_Gbps;             /* Per-lane data rate               */
    double vswing_min_mV;              /* Minimum differential swing       */
    double vswing_max_mV;              /* Maximum differential swing       */
    double rise_time_max_ps;           /* Maximum 20-80% rise time         */
    double fall_time_max_ps;           /* Maximum 20-80% fall time         */
    double intra_pair_skew_max_ps;     /* Maximum intra-pair skew          */
    double inter_pair_skew_max_ps;     /* Maximum inter-pair skew          */
    double tj_max_UI;                  /* Max total jitter at BER=1e-9     */
    double dj_max_UI;                  /* Max deterministic jitter         */
    double rj_rms_max_UI;              /* Max random jitter RMS            */
    double eye_height_min_mV;          /* Minimum eye height               */
    double eye_width_min_UI;           /* Minimum eye width                */
    double clock_jitter_max_ps;        /* Clock channel jitter limit       */
} HDMITMDSLimits;

/**
 * @brief HDMI FRL (Fixed Rate Link) compliance limits.
 *
 * Source: HDMI 2.1 CTS §6.4 (FRL Electrical Tests)
 * FRL operates at 3, 6, 8, 10, or 12 Gbps per lane.
 */
typedef struct {
    ComplianceStandard standard;
    double data_rate_Gbps;
    uint32_t lane_count;               /* 3 or 4 lanes                     */
    double vswing_min_mV;
    double vswing_max_mV;
    double eye_height_min_mV;
    double eye_width_min_UI;
    double tj_max_UI;
    double rj_rms_max_UI;
    double fec_symbol_error_limit;     /* FEC-corrected symbol error limit */
} HDMIFRLLimits;

/**
 * @brief USB SuperSpeed compliance limits.
 *
 * Source: USB 3.2 Spec §6.8 (Electrical Compliance)
 */
typedef struct {
    ComplianceStandard standard;
    double data_rate_Gbps;
    double vtx_diff_pp_min_mV;         /* Min TX differential p-p voltage  */
    double vtx_diff_pp_max_mV;         /* Max TX differential p-p voltage  */
    double trise_max_ps;               /* Max rise time (20-80%)           */
    double tfall_max_ps;               /* Max fall time (20-80%)           */
    double tj_before_eq_max_UI;        /* Max TJ before equalization       */
    double tj_after_eq_max_UI;         /* Max TJ after equalization        */
    double rj_before_eq_rms_max_UI;    /* Max RJ before EQ                 */
    double eye_height_min_mV;          /* Min eye height at Rx after EQ    */
    double eye_width_min_UI;           /* Min eye width at Rx after EQ     */
    double ssc_freq_dev_max_ppm;       /* SSC frequency deviation max (ppm) */
    double ssc_rate_max_kHz;           /* SSC modulation rate max (kHz)    */
    double ssc_rate_min_kHz;           /* SSC modulation rate min (kHz)    */
} USBLimits;

/**
 * @brief PCI Express compliance limits by generation.
 *
 * Source: PCIe Base Spec Rev 5.0 §8.3 (Physical Layer Compliance)
 */
typedef struct {
    ComplianceStandard standard;
    double data_rate_GTps;             /* Transfer rate in GT/s            */
    double nyquist_freq_GHz;           /* Nyquist frequency (data_rate/2)  */
    double vtx_diff_pp_min_mV;         /* Min differential p-p voltage     */
    double vtx_diff_pp_max_mV;         /* Max differential p-p voltage     */
    double vtx_deemphasis_min_dB;      /* Min de-emphasis ratio            */
    double vtx_deemphasis_max_dB;      /* Max de-emphasis ratio            */
    double vtx_preshoot_min_dB;        /* Min pre-shoot ratio              */
    double vtx_preshoot_max_dB;        /* Max pre-shoot ratio              */
    double tj_tx_max_UI;               /* Max TX total jitter              */
    double dj_tx_max_UI;               /* Max TX deterministic jitter      */
    double rj_tx_rms_max_UI;           /* Max TX random jitter RMS         */
    double eye_height_tx_min_mV;       /* Min TX eye height                */
    double eye_width_tx_min_UI;        /* Min TX eye width                 */
    double eye_height_rx_min_mV;       /* Min RX eye height (after EQ)     */
    double eye_width_rx_min_UI;        /* Min RX eye width (after EQ)      */
    double ssc_freq_dev_ppm;           /* SSC spread (ppm)                 */
    double ssc_rate_kHz;               /* SSC modulation rate              */
    double channel_il_max_dB;          /* Max channel insertion loss       */
    double eq_convergence_max_ms;      /* Max EQ convergence time          */
} PCIeLimits;

/* ==========================================================================
 * L2: Eye mask definitions per standard
 * ========================================================================== */

/**
 * @brief Create the standard HDMI TMDS eye mask.
 *
 * The HDMI TMDS eye mask is a hexagonal forbidden region centered
 * in the eye opening. Violations indicate excessive jitter or
 * insufficient amplitude.
 *
 * @param mask            Output mask polygon
 * @param voltage_swing_mV  Nominal differential voltage swing
 *
 * Complexity: O(1)
 *
 * Reference: HDMI CTS 2.1 Figure 6-1 (TMDS Eye Diagram Mask)
 */
void compliance_mask_hdmi_tmds(
    EyeMaskPolygon *mask,
    double voltage_swing_mV);

/**
 * @brief Create the standard USB 3.2 SuperSpeed eye mask.
 *
 * @param mask            Output mask polygon
 * @param voltage_swing_mV  Nominal differential voltage swing
 *
 * Reference: USB 3.2 Spec Figure 6-27 (Transmitter Eye Mask)
 */
void compliance_mask_usb3_tx(
    EyeMaskPolygon *mask,
    double voltage_swing_mV);

/**
 * @brief Create the standard PCIe TX eye mask.
 *
 * PCIe defines separate masks for different generations due to
 * varying signal amplitude and jitter requirements.
 *
 * @param mask            Output mask polygon
 * @param gen             PCIe generation (1-6)
 * @param voltage_swing_mV  Nominal differential voltage swing
 *
 * Reference: PCIe Base Spec 5.0 Figure 8-10 (TX Eye Mask)
 */
void compliance_mask_pcie_tx(
    EyeMaskPolygon *mask,
    int gen,
    double voltage_swing_mV);

/* ==========================================================================
 * L4: Jitter budget look-up
 * ========================================================================== */

/**
 * @brief Get the jitter budget for a given standard.
 *
 * Returns the maximum allowed TJ, DJ, and RJ for the specified
 * standard. These values come from the standard's jitter budget
 * specification.
 *
 * @param standard       Target compliance standard
 * @param tj_max_UI      Output: max total jitter (UI)
 * @param dj_max_UI      Output: max deterministic jitter (UI)
 * @param rj_rms_max_UI  Output: max random jitter RMS (UI)
 * @param target_ber     Output: BER at which TJ is specified
 * @return               0 on success, -1 if standard not found
 *
 * Complexity: O(1)
 */
int compliance_jitter_budget(
    ComplianceStandard standard,
    double *tj_max_UI,
    double *dj_max_UI,
    double *rj_rms_max_UI,
    double *target_ber);

/* ==========================================================================
 * Core API — Full compliance limit lookups
 * ========================================================================== */

/**
 * @brief Get all HDMI TMDS compliance limits for a standard.
 *
 * @param standard  HDMI standard identifier
 * @param limits    Output: populated limits structure
 * @return          0 on success, non-zero if not an HDMI standard
 *
 * Complexity: O(1)
 */
int compliance_get_hdmi_tmds_limits(
    ComplianceStandard standard,
    HDMITMDSLimits *limits);

/**
 * @brief Get all USB compliance limits for a standard.
 *
 * @param standard  USB standard identifier
 * @param limits    Output: populated limits structure
 * @return          0 on success, non-zero if not a USB standard
 *
 * Complexity: O(1)
 */
int compliance_get_usb_limits(
    ComplianceStandard standard,
    USBLimits *limits);

/**
 * @brief Get all PCIe compliance limits for a generation.
 *
 * @param standard  PCIe standard identifier
 * @param limits    Output: populated limits structure
 * @return          0 on success, non-zero if not a PCIe standard
 *
 * Complexity: O(1)
 */
int compliance_get_pcie_limits(
    ComplianceStandard standard,
    PCIeLimits *limits);

/**
 * @brief Check a measured value against specification limits.
 *
 * Determines pass/fail/marginal status based on measured value,
 * uncertainty, and specification limits.
 *
 * @param value         Measured value
 * @param uncertainty   One-sigma measurement uncertainty
 * @param spec_min      Lower specification limit
 * @param spec_max      Upper specification limit
 * @param margin        Output: signed margin (positive = inside)
 * @return              Pass/Fail/Marginal status
 *
 * Complexity: O(1)
 *
 * Algorithm:
 *   margin = min(value - spec_min, spec_max - value) / uncertainty
 *   if margin > 1.645: PASS (95% confidence)
 *   if margin > 0: MARGINAL
 *   else: FAIL
 */
PassFailStatus compliance_check_limits(
    double value,
    double uncertainty,
    double spec_min,
    double spec_max,
    double *margin);

/**
 * @brief Compute the link budget margin in dB.
 *
 * Link Budget = Tx Power + Tx EQ Boost + Rx EQ Boost - Channel Loss - Rx Sensitivity
 *
 * @param tx_swing_mV       Transmitter differential swing (mV)
 * @param tx_eq_boost_dB    Transmitter equalization boost (dB)
 * @param rx_eq_boost_dB    Receiver equalization boost (dB)
 * @param channel_loss_dB   Channel insertion loss at Nyquist (dB)
 * @param rx_sensitivity_mV Receiver sensitivity (mV)
 * @param reference_swing_mV Reference swing for power calc (mV)
 * @return                  Link budget margin in dB
 *
 * Complexity: O(1)
 *
 * Reference: PCIe Base Spec Rev 5.0 §8.4 (Link Budget)
 */
double compliance_link_budget_margin(
    double tx_swing_mV,
    double tx_eq_boost_dB,
    double rx_eq_boost_dB,
    double channel_loss_dB,
    double rx_sensitivity_mV,
    double reference_swing_mV);

#ifdef __cplusplus
}
#endif

#endif /* COMPLIANCE_LIMITS_H */

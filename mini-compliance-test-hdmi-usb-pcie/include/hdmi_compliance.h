/**
 * @file hdmi_compliance.h
 * @brief HDMI-specific compliance testing procedures
 *
 * Implements HDMI physical layer compliance test procedures per the
 * HDMI Compliance Test Specification (CTS). Covers TMDS (Transition
 * Minimized Differential Signaling) and FRL (Fixed Rate Link)
 * electrical measurements.
 *
 * Knowledge Coverage:
 *   L1 Definitions: TMDS, FRL, video timing, data island
 *   L2 Core Concepts: TMDS encoding, FRL mode, scrambler
 *   L6 Canonical Problems: HDMI 2.1 FRL compliance test
 *   L7 Applications: Real-world HDMI certification testing
 *
 * Reference:
 *   - HDMI Specification 2.1b
 *   - HDMI Compliance Test Specification 2.1
 * Course Mapping: Stanford EE359, Illinois ECE 459, TU Munich HF
 */

#ifndef HDMI_COMPLIANCE_H
#define HDMI_COMPLIANCE_H

#include "compliance_test.h"
#include "compliance_limits.h"
#include "eye_diagram.h"
#include "jitter_analysis.h"
#include "equalization_test.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — HDMI-specific data types
 * ========================================================================== */

/** TMDS data channels */
#define HDMI_TMDS_CHANNELS      3    /* Data channels 0, 1, 2             */
#define HDMI_TMDS_CLOCK_CHANNEL 1    /* Clock channel                      */

/** FRL lane configuration */
#define HDMI_FRL_MAX_LANES      4    /* 3 or 4 lanes in FRL mode          */
#define HDMI_FRL_RATES_COUNT    5    /* 3, 6, 8, 10, 12 Gbps per lane     */

/**
 * @brief HDMI operating mode.
 */
typedef enum {
    HDMI_MODE_TMDS           = 0,  /* Legacy TMDS signaling                */
    HDMI_MODE_FRL            = 1,  /* Fixed Rate Link (HDMI 2.1)           */
    HDMI_MODE_DUAL_VIEW      = 2,  /* Dual-view operation                  */
} HDMIMode;

/**
 * @brief HDMI TMDS test configuration.
 *
 * TMDS uses transition-minimized differential signaling with
 * a clock forwarded on a separate differential pair.
 */
typedef struct {
    double  pixel_clock_MHz;           /* Pixel clock frequency             */
    double  tmds_clock_MHz;            /* TMDS bit clock = 10 × pixel clock */
    double  data_rate_Gbps;            /* Per-channel data rate             */
    char    video_format[32];          /* e.g., "4K60", "1080p60"           */
    uint8_t color_depth;               /* 8, 10, 12, or 16 bits per component */
    uint8_t color_space;               /* RGB=0, YCbCr422=1, YCbCr444=2    */
    bool    scrambling_enabled;        /* TMDS scrambling (HDMI 2.0)        */
} HDMITMDSConfig;

/**
 * @brief HDMI FRL test configuration.
 *
 * FRL is HDMI 2.1's new signaling scheme using 16b/18b encoding
 * and FEC (Reed-Solomon RS(528,514)) with up to 4 lanes at 12 Gbps.
 */
typedef struct {
    double  frl_rate_Gbps;             /* Per-lane data rate (3/6/8/10/12) */
    uint8_t lane_count;                /* 3 or 4 lanes                      */
    uint8_t total_bandwidth_Gbps;      /* Aggregate link bandwidth          */
    bool    dsc_enabled;               /* Display Stream Compression        */
    bool    fec_enabled;               /* Forward Error Correction          */
} HDMIFRLConfig;

/**
 * @brief HDMI compliance test result.
 */
typedef struct {
    ComplianceReport report;           /* Base compliance report             */
    HDMIMode         mode;             /* TMDS or FRL                       */
    HDMITMDSConfig   tmds_cfg;         /* TMDS test config (if TMDS mode)   */
    HDMIFRLConfig    frl_cfg;          /* FRL test config (if FRL mode)     */
    EyeMetrics       eye_tmds[HDMI_TMDS_CHANNELS];  /* TMDS channel eyes    */
    EyeMetrics       eye_clock;        /* Clock channel eye                 */
    JitterComponents jitter_data;      /* Jitter on data channels           */
    JitterComponents jitter_clock;     /* Jitter on clock channel           */
    EQTestResult     eq_result;        /* Equalizer test (FRL mode)         */
    bool             tmds_passed;      /* TMDS tests passed                 */
    bool             frl_passed;       /* FRL tests passed                  */
} HDMIComplianceResult;

/* ==========================================================================
 * Core API — HDMI compliance testing
 * ========================================================================== */

/**
 * @brief Initialize an HDMI compliance test result structure.
 *
 * @param result   Result structure to initialize
 * @param standard Target HDMI compliance standard
 * @param dut_id   Device under test identifier
 *
 * Complexity: O(1)
 */
void hdmi_compliance_init(
    HDMIComplianceResult *result,
    ComplianceStandard standard,
    const char *dut_id);

/**
 * @brief Configure TMDS test parameters.
 *
 * Sets up the TMDS clock and data rate based on the video format.
 *
 * @param result       HDMI test result
 * @param pixel_clock_MHz  Pixel clock frequency
 * @param color_depth   Color depth in bits per component
 * @param scrambling    Enable TMDS scrambling (HDMI 2.0+)
 *
 * Complexity: O(1)
 *
 * Formula:
 *   tmds_clock = pixel_clock × color_depth / 8 × 10 / 3
 *   (for RGB 4:4:4: 10× pixel clock)
 */
void hdmi_configure_tmds(
    HDMIComplianceResult *result,
    double pixel_clock_MHz,
    uint8_t color_depth,
    bool scrambling);

/**
 * @brief Configure FRL test parameters.
 *
 * @param result          HDMI test result
 * @param frl_rate_Gbps   Per-lane data rate
 * @param lane_count      Number of active lanes
 *
 * Complexity: O(1)
 */
void hdmi_configure_frl(
    HDMIComplianceResult *result,
    double frl_rate_Gbps,
    uint8_t lane_count);

/**
 * @brief Run full HDMI TMDS compliance test suite.
 *
 * Executes all required TMDS electrical measurements including:
 * - Differential voltage swing (all channels)
 * - Rise/fall time (20%-80%)
 * - Intra-pair skew
 * - Inter-pair skew
 * - Eye diagram mask test
 * - Total jitter at BER=1e-9
 * - Clock jitter
 * - Clock-data timing
 *
 * @param result       Initialized HDMI test result
 * @param waveform     Pointer to 4-channel waveform data (C0, C1, C2, CLK)
 * @param samples_per_channel  Samples per channel
 * @param sample_rate  Sample rate in samples/second
 * @return             0 on success
 *
 * Complexity: O(channels × samples × UI_count)
 */
int hdmi_run_tmds_tests(
    HDMIComplianceResult *result,
    const double *waveform[4],
    size_t samples_per_channel,
    double sample_rate);

/**
 * @brief Run full HDMI FRL compliance test suite.
 *
 * Executes FRL electrical tests including:
 * - FRL lane output voltage
 * - Lane-to-lane skew
 * - Eye diagram at FRL rates
 * - Total jitter at BER=1e-12
 * - FEC symbol error rate
 * - Link training validation
 *
 * @param result       Initialized HDMI test result
 * @param waveform     Pointer to lane waveform data
 * @param samples_per_lane  Samples per FRL lane
 * @param lane_count   Number of lanes
 * @param sample_rate  Sample rate
 * @return             0 on success
 *
 * Complexity: O(lanes × samples × UI_count)
 */
int hdmi_run_frl_tests(
    HDMIComplianceResult *result,
    const double *waveform[],
    size_t samples_per_lane,
    uint8_t lane_count,
    double sample_rate);

/**
 * @brief Evaluate overall HDMI compliance verdict.
 *
 * Checks all measurement results against HDMI limits and
 * determines the overall pass/fail status.
 *
 * @param result  Populated HDMI test result
 *
 * Complexity: O(n) where n is number of measurements
 */
void hdmi_evaluate_compliance(HDMIComplianceResult *result);

/**
 * @brief Generate a formatted HDMI compliance test report.
 *
 * @param result   The HDMI compliance result
 * @param buffer   Output buffer (caller-allocated)
 * @param bufsize  Buffer size in bytes
 * @return         Number of bytes written
 *
 * Complexity: O(measurements)
 */
int hdmi_generate_report(
    const HDMIComplianceResult *result,
    char *buffer,
    size_t bufsize);

/**
 * @brief TMDS transition minimization encode (educational reference).
 *
 * Implements the TMDS encoding algorithm that minimizes transitions
 * for reduced EMI. This is the algorithm used in HDMI/DVI transmitters.
 *
 * @param data        8-bit input data word
 * @param data_out    10-bit encoded output
 * @param prev_xor    Previous encode used XOR (set on first call to true)
 * @return            Updated prev_xor value for next call
 *
 * Complexity: O(1)
 *
 * Algorithm: HDMI Spec §5.4.1 (TMDS Encoding)
 *   1. Count transitions in data word
 *   2. Decide XOR or XNOR encoding to minimize transitions
 *   3. Optionally invert to maintain DC balance
 *   4. Append control bit indicating encoding choice
 *
 * Reference: Digital Visual Interface (DVI) 1.0, HDMI 1.0
 */
bool hdmi_tmds_encode(
    uint8_t data,
    uint8_t *data_out,
    bool prev_xor);

/**
 * @brief Calculate TMDS data rate from pixel clock.
 *
 * @param pixel_clock_MHz  Pixel clock in MHz
 * @param color_depth      Bits per color component
 * @param color_space      Color space (0=RGB, 1=422, 2=444)
 * @return                 TMDS clock rate in MHz
 *
 * Complexity: O(1)
 */
double hdmi_tmds_clock_rate(
    double pixel_clock_MHz,
    uint8_t color_depth,
    uint8_t color_space);

#ifdef __cplusplus
}
#endif

#endif /* HDMI_COMPLIANCE_H */

/**
 * @file pcie_compliance.h
 * @brief PCI Express compliance testing procedures
 *
 * Implements PCIe physical layer compliance test procedures per the
 * PCI Express Base Specification. Covers transmitter (Tx) and
 * receiver (Rx) electrical tests for all PCIe generations (1.0-6.0).
 *
 * Knowledge Coverage:
 *   L1 Definitions: LTSSM, EQ negotiation, presets, PAM4, FEC
 *   L2 Core Concepts: Link training, equalization handshake, BER target
 *   L6 Canonical Problems: PCIe 5.0/6.0 Tx/Rx compliance
 *   L7 Applications: Real-world PCI-SIG compliance certification
 *
 * Reference:
 *   - PCI Express Base Specification Rev 5.0
 *   - PCI Express Card Electromechanical (CEM) Spec 5.0
 *   - PCIe 6.0 Specification Rev 1.0 (PAM4 signaling)
 * Course Mapping: Stanford EE359, Illinois ECE 459, TU Munich HF
 */

#ifndef PCIE_COMPLIANCE_H
#define PCIE_COMPLIANCE_H

#include "compliance_test.h"
#include "compliance_limits.h"
#include "eye_diagram.h"
#include "jitter_analysis.h"
#include "equalization_test.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — PCIe-specific data types
 * ========================================================================== */

/** PCIe maximum lanes per link */
#define PCIE_MAX_LANES               16
/** PCIe maximum equalization presets */
#define PCIE_MAX_PRESETS             11
/** PCIe EQ negotiation maximum iterations */
#define PCIE_EQ_MAX_ITERATIONS       65535

/**
 * @brief PCIe link generation / speed.
 */
typedef enum {
    PCIE_GEN1 = 1,                     /* 2.5 GT/s, 8b/10b                  */
    PCIE_GEN2 = 2,                     /* 5.0 GT/s, 8b/10b                  */
    PCIE_GEN3 = 3,                     /* 8.0 GT/s, 128b/130b               */
    PCIE_GEN4 = 4,                     /* 16.0 GT/s, 128b/130b              */
    PCIE_GEN5 = 5,                     /* 32.0 GT/s, 128b/130b              */
    PCIE_GEN6 = 6                      /* 64.0 GT/s, PAM4, FEC              */
} PCIeGeneration;

/**
 * @brief PCIe link training and status state machine (LTSSM) states.
 *
 * The LTSSM manages the link initialization, training, and recovery
 * process. Compliance testing often involves exercising specific
 * LTSSM states to verify electrical behavior.
 */
typedef enum {
    LTSSM_DETECT            = 0,       /* Detect receiver termination       */
    LTSSM_POLLING           = 1,       /* Polling for link partner          */
    LTSSM_CONFIGURATION     = 2,       /* Link configuration (width, gen)   */
    LTSSM_L0                = 3,       /* Normal operation (data transfer)  */
    LTSSM_RECOVERY          = 4,       /* Link recovery / re-training       */
    LTSSM_L0S               = 5,       /* Low-power standby                 */
    LTSSM_L1                = 6,       /* Low-power sleep                   */
    LTSSM_L2                = 7,       /* Low-power deep sleep              */
    LTSSM_DISABLED          = 8,       /* Link disabled                     */
    LTSSM_LOOPBACK          = 9,       /* Loopback (compliance test mode)   */
    LTSSM_HOT_RESET         = 10,      /* In-band hot reset                 */
    LTSSM_COMPLIANCE        = 11       /* Compliance pattern transmit       */
} LTSSMState;

/**
 * @brief PCIe equalization preset configuration.
 *
 * PCIe defines 11 transmitter equalization presets (P0-P10)
 * with specific pre-shoot and de-emphasis ratios.
 *
 * Source: PCIe Base Spec Rev 5.0 Table 8-6
 */
typedef struct {
    int    preset_number;              /* 0-10                              */
    double pre_shoot_dB;               /* Pre-cursor emphasis (dB)          */
    double de_emphasis_dB;             /* Post-cursor de-emphasis (dB)      */
    double c_minus1;                   /* Pre-cursor tap coefficient        */
    double c_zero;                     /* Main cursor tap                   */
    double c_plus1;                    /* Post-cursor tap coefficient       */
} PCIeTxPreset;

/**
 * @brief PCIe transmitter compliance test result.
 */
typedef struct {
    PCIeGeneration    gen;             /* PCIe generation under test        */
    uint8_t           lane_count;      /* Number of lanes tested            */
    double            data_rate_GTps;  /* Data rate in GT/s                 */

    /* Per-lane measurements */
    struct {
        double vtx_diff_pp_mV;         /* Differential p-p voltage          */
        double vtx_deemphasis_dB;      /* De-emphasis ratio                 */
        double vtx_preshoot_dB;        /* Pre-shoot ratio                   */
        EyeMetrics eye;                /* Eye diagram metrics               */
        JitterComponents jitter;       /* Jitter decomposition              */
        bool     eq_preset_match;      /* EQ preset within spec             */
        bool     eye_pass;             /* Eye mask test passed              */
        bool     jitter_pass;          /* Jitter within budget              */
        bool     ssc_pass;             /* SSC profile within spec           */
    } lanes[PCIE_MAX_LANES];

    /* Aggregate results */
    bool     all_lanes_pass;           /* All tested lanes passed           */
    double   worst_case_eye_height_mV; /* Minimum eye height across lanes   */
    double   worst_case_eye_width_UI;  /* Minimum eye width across lanes    */
    double   worst_case_tj_UI;         /* Maximum TJ across lanes           */
} PCIeTxTestResult;

/**
 * @brief PCIe receiver compliance test result.
 *
 * Rx compliance testing verifies the receiver's ability to recover
 * data under worst-case conditions: maximum channel loss, maximum
 * jitter, minimum eye opening, and with added sinusoidal jitter.
 */
typedef struct {
    PCIeGeneration    gen;
    uint8_t           lane_count;
    double            data_rate_GTps;
    double            channel_loss_dB; /* Stressed channel loss at Nyquist  */
    double            stressed_eye_height_mV; /* Eye height at Rx input     */
    double            stressed_eye_width_UI;  /* Eye width at Rx input      */
    double            stressed_tj_UI;  /* TJ of stressed signal             */
    double            stressed_sj_amplitude_UI; /* Sinusoidal jitter amplitude */
    double            stressed_sj_freq_MHz;     /* SJ frequency             */

    /* Results */
    double            ber_measured;    /* Measured BER under stress         */
    bool              ber_pass;        /* BER ≤ 10⁻¹²                       */
    bool              eq_converged;    /* Equalization converged            */
    uint32_t          eq_iterations;   /* EQ negotiation iterations          */
    int               final_preset;    /* Final negotiated preset            */
} PCIeRxTestResult;

/**
 * @brief Complete PCIe compliance test report.
 */
typedef struct {
    ComplianceReport   base;           /* Base compliance report            */
    PCIeGeneration     gen;
    PCIeTxTestResult   tx;             /* Transmitter test results          */
    PCIeRxTestResult   rx;             /* Receiver test results             */
    bool               tx_passed;
    bool               rx_passed;
} PCIeComplianceResult;

/* ==========================================================================
 * Core API — PCIe compliance testing
 * ========================================================================== */

/**
 * @brief Initialize a PCIe compliance test result.
 *
 * @param result    PCIe result structure
 * @param standard  Target PCIe standard
 * @param dut_id    Device under test identifier
 *
 * Complexity: O(1)
 */
void pcie_compliance_init(
    PCIeComplianceResult *result,
    ComplianceStandard standard,
    const char *dut_id);

/**
 * @brief Get the PCIe generation from a standard identifier.
 *
 * @param standard  PCIe standard enum
 * @return          PCIeGeneration (1-6)
 *
 * Complexity: O(1)
 */
PCIeGeneration pcie_get_generation(ComplianceStandard standard);

/**
 * @brief Get the PCIe preset configuration by number.
 *
 * @param preset_number  0-10 per PCIe spec
 * @param preset         Output: populated preset configuration
 * @return               0 on success, non-zero if invalid preset number
 *
 * Complexity: O(1)
 *
 * Reference: PCIe Base Spec Rev 5.0 Table 8-6
 */
int pcie_get_preset(int preset_number, PCIeTxPreset *preset);

/**
 * @brief Run PCIe transmitter compliance test.
 *
 * Executes all required Tx electrical measurements:
 * - Differential voltage swing
 * - De-emphasis and pre-shoot ratios
 * - Eye diagram with compliance mask
 * - Total jitter at BER=10⁻¹²
 * - RJ/DJ decomposition
 * - Spread-spectrum clocking profile verification
 * - Transition time measurement
 *
 * @param result          Initialized PCIe result
 * @param waveform        Per-lane waveform data
 * @param samples_per_lane  Samples per lane
 * @param sample_rate_Hz  Sample rate
 * @return                0 on success
 *
 * Complexity: O(lanes × samples × UI_count)
 */
int pcie_run_tx_tests(
    PCIeComplianceResult *result,
    const double *waveform[],
    size_t samples_per_lane,
    double sample_rate_Hz);

/**
 * @brief Run PCIe receiver compliance test.
 *
 * Evaluates receiver performance under stressed conditions:
 * - Applies worst-case channel model (insertion loss per spec)
 * - Adds sinusoidal jitter at compliance frequencies
 * - Adds random jitter to meet stressed eye targets
 * - Measures post-equalization BER
 * - Verifies equalization convergence
 *
 * @param result             Initialized PCIe result
 * @param stressed_waveform  Received waveform after stressed channel
 * @param num_samples        Number of samples
 * @param sample_rate_Hz     Sample rate
 * @param channel_loss_dB    Channel insertion loss at Nyquist
 * @return                   0 on success
 *
 * Complexity: O(n × UI_count)
 */
int pcie_run_rx_tests(
    PCIeComplianceResult *result,
    const double *stressed_waveform,
    size_t num_samples,
    double sample_rate_Hz,
    double channel_loss_dB);

/**
 * @brief Evaluate overall PCIe compliance.
 *
 * @param result  Populated PCIe test result
 *
 * Complexity: O(lanes × measurements)
 */
void pcie_evaluate_compliance(PCIeComplianceResult *result);

/**
 * @brief Generate a formatted PCIe compliance report.
 *
 * @param result    PCIe compliance result
 * @param buffer    Output buffer (caller-allocated)
 * @param bufsize   Buffer size
 * @return          Number of bytes written
 *
 * Complexity: O(measurements)
 */
int pcie_generate_report(
    const PCIeComplianceResult *result,
    char *buffer,
    size_t bufsize);

/**
 * @brief Compute PCIe stressed eye calibration targets.
 *
 * For Rx compliance testing, the stressed signal generator must
 * produce a specific eye opening at the Rx pins. This function
 * computes the required TJ, SJ, and RJ to achieve the target
 * stressed eye height and width.
 *
 * @param gen                  PCIe generation
 * @param channel_loss_dB      Channel insertion loss at Nyquist
 * @param target_eye_height_mV Output: target stressed eye height
 * @param target_eye_width_UI  Output: target stressed eye width
 * @param target_tj_UI         Output: target total jitter
 * @param target_sj_freq_MHz   Output: target sinusoidal jitter frequency
 * @return                     0 on success
 *
 * Complexity: O(1)
 *
 * Reference: PCIe Base Spec Rev 5.0 §8.4.2 (Stressed Eye Calibration)
 */
int pcie_stressed_eye_targets(
    PCIeGeneration gen,
    double channel_loss_dB,
    double *target_eye_height_mV,
    double *target_eye_width_UI,
    double *target_tj_UI,
    double *target_sj_freq_MHz);

#ifdef __cplusplus
}
#endif

#endif /* PCIE_COMPLIANCE_H */

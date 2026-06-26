/**
 * @file compliance_test.h
 * @brief Core compliance test framework for high-speed serial interfaces
 *
 * Implements the fundamental data structures and types for compliance
 * testing of HDMI, USB, and PCIe physical layers.
 *
 * Knowledge Coverage:
 *   L1 Definitions: ComplianceTestResult, MeasurementType, PassFailStatus
 *   L2 Core Concepts: Compliance testing methodology, limit checking
 *   L4 Fundamental Laws: Measurement uncertainty propagation (GUM)
 *
 * Reference: IEEE Std 181-2011 (Pulse Measurement), JEDEC JESD204B
 * Course Mapping: Stanford EE359 (Wireless), Illinois ECE 451 (EM)
 */

#ifndef COMPLIANCE_TEST_H
#define COMPLIANCE_TEST_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — Core compliance data types
 * ========================================================================== */

/** Maximum number of measured edges in a single acquisition */
#define COMPLIANCE_MAX_EDGES         (1 << 20)   /* 1,048,576 edges */
/** Maximum number of sampler phases for eye reconstruction */
#define COMPLIANCE_MAX_PHASES        256
/** Maximum mask vertices per eye mask polygon */
#define COMPLIANCE_MAX_MASK_VERTICES 64
/** Maximum equalizer taps */
#define COMPLIANCE_MAX_EQ_TAPS       32
/** Maximum number of test lanes */
#define COMPLIANCE_MAX_LANES         16

/**
 * @brief Compliance test standard identifier.
 *
 * Each standard has unique physical layer requirements defined by the
 * corresponding specification body (HDMI Forum, USB-IF, PCI-SIG).
 */
typedef enum {
    STANDARD_HDMI_1_4       = 0x0104,  /* HDMI 1.4 (TMDS up to 3.4 Gbps)    */
    STANDARD_HDMI_2_0       = 0x0200,  /* HDMI 2.0 (TMDS up to 6.0 Gbps)    */
    STANDARD_HDMI_2_1_FRL   = 0x0201,  /* HDMI 2.1 FRL (up to 12 Gbps/lane) */
    STANDARD_USB_2_0_HS     = 0x1002,  /* USB 2.0 High-Speed (480 Mbps)      */
    STANDARD_USB_3_0        = 0x1003,  /* USB 3.0 SuperSpeed (5 Gbps)        */
    STANDARD_USB_3_1_GEN2   = 0x1031,  /* USB 3.1 Gen 2 (10 Gbps)           */
    STANDARD_USB_4_0_GEN3   = 0x1040,  /* USB4 Gen 3 (40 Gbps)              */
    STANDARD_PCIE_1_0       = 0x2001,  /* PCIe 1.0 (2.5 GT/s)               */
    STANDARD_PCIE_2_0       = 0x2002,  /* PCIe 2.0 (5.0 GT/s)               */
    STANDARD_PCIE_3_0       = 0x2003,  /* PCIe 3.0 (8.0 GT/s)               */
    STANDARD_PCIE_4_0       = 0x2004,  /* PCIe 4.0 (16.0 GT/s)              */
    STANDARD_PCIE_5_0       = 0x2005,  /* PCIe 5.0 (32.0 GT/s)              */
    STANDARD_PCIE_6_0       = 0x2006,  /* PCIe 6.0 (64.0 GT/s, PAM4)        */
    STANDARD_CUSTOM          = 0xFFFF
} ComplianceStandard;

/**
 * @brief Physical measurement type for compliance testing.
 */
typedef enum {
    MEAS_EYE_DIAGRAM        = 0,  /* Eye diagram (height, width, mask)      */
    MEAS_JITTER_TOTAL       = 1,  /* Total jitter (TJ) at specified BER     */
    MEAS_JITTER_RANDOM      = 2,  /* Random jitter (RJ,RMS)                 */
    MEAS_JITTER_DETERM      = 3,  /* Deterministic jitter (DJ, peak-peak)   */
    MEAS_JITTER_PERIODIC    = 4,  /* Periodic jitter (PJ)                   */
    MEAS_JITTER_DCD         = 5,  /* Duty-cycle distortion jitter           */
    MEAS_JITTER_BUJ         = 6,  /* Bounded uncorrelated jitter            */
    MEAS_TDR_IMPEDANCE      = 7,  /* Time-domain reflectometry impedance    */
    MEAS_S_PARAMETER        = 8,  /* S-parameter (S11, S21 etc.)            */
    MEAS_RISE_TIME          = 9,  /* 20%-80% rise/fall time                 */
    MEAS_SKEW_INTRA_PAIR    = 10, /* Intra-pair skew (differential)         */
    MEAS_SKEW_INTER_LANE    = 11, /* Inter-lane (channel-to-channel) skew   */
    MEAS_VOLTAGE_SWING      = 12, /* Differential voltage swing (Vdiff-pp)  */
    MEAS_COMMON_MODE_VOLT   = 13, /* Common-mode voltage                    */
    MEAS_CLK_DATA_RECOVERY  = 14, /* Clock-data recovery lock time          */
    MEAS_EQ_COEFFICIENTS    = 15, /* Equalizer adapted coefficients          */
    MEAS_BER_CONTOUR        = 16, /* BER contour / bathtub curve            */
    MEAS_POWER_SPECTRUM     = 17, /* Power spectral density of jitter       */
    MEAS_SSC_PROFILE        = 18, /* Spread-spectrum clocking profile       */
    MEAS_COUNT              = 19
} MeasurementType;

/**
 * @brief Pass/fail status per measurement.
 */
typedef enum {
    RESULT_PASS             = 0,  /* Measurement within spec limits         */
    RESULT_FAIL             = 1,  /* Measurement outside spec limits        */
    RESULT_MARGINAL         = 2,  /* Within 10% of limit boundary           */
    RESULT_NOT_APPLICABLE   = 3,  /* Test not applicable to this standard   */
    RESULT_ERROR            = 4   /* Measurement error (signal quality)     */
} PassFailStatus;

/**
 * @brief Confidence level for statistical compliance measurements.
 *
 * Per PCIe Base Spec Rev 5.0 §8.4.2, BER measurements require
 * specified confidence intervals.
 */
typedef enum {
    CONFIDENCE_90_PCT       = 90,
    CONFIDENCE_95_PCT       = 95,
    CONFIDENCE_99_PCT       = 99,
    CONFIDENCE_99_9_PCT     = 999,  /* 99.9% = Q-scale ~3.29               */
    CONFIDENCE_99_99_PCT    = 9999  /* 99.99% for ultra-reliable            */
} ConfidenceLevel;

/* ==========================================================================
 * L2: Core Concepts — Measurement data structures
 * ========================================================================== */

/**
 * @brief Time-domain waveform sample point.
 *
 * Each sample represents a single voltage measurement at a specific
 * time offset relative to a trigger event. The trigger is typically
 * the recovered clock edge.
 */
typedef struct {
    double time;           /* Time in seconds from trigger            */
    double voltage;        /* Measured voltage in volts               */
    uint64_t bit_index;    /* Bit position in pattern sequence        */
} WaveformSample;

/**
 * @brief Edge timing measurement for jitter analysis.
 *
 * For each detected edge crossing, we record the actual crossing time
 * and compute the time interval error (TIE) relative to the ideal
 * (recovered) clock.
 *
 * Theorem (Dual-Dirac Jitter Model, IEEE Std 802.3bj Annex 92A):
 *   TJ(BER) = α(BER) * RJ_rms + DJ_δδ
 * where α(BER) is the crest factor derived from the complementary
 * error function: α(BER) = √2 * erfc⁻¹(2*BER).
 */
typedef struct {
    double actual_time;    /* Measured crossing time (s)              */
    double ideal_time;     /* Recovered ideal clock time (s)          */
    double tie;            /* Time Interval Error = actual - ideal    */
    int    edge_type;      /* 0=falling, 1=rising edge                */
    double slew_rate;      /* Local slew rate at crossing (V/s)       */
} EdgeTiming;

/**
 * @brief Single measurement result.
 */
typedef struct {
    MeasurementType type;          /* What was measured                    */
    double          value;         /* Primary measured value               */
    double          uncertainty;   /* Measurement uncertainty (1-σ)        */
    double          spec_min;      /* Lower specification limit            */
    double          spec_max;      /* Upper specification limit            */
    double          margin;        /* Margin to limit (positive = inside)  */
    PassFailStatus  status;        /* Pass/fail determination              */
    ConfidenceLevel confidence;    /* Statistical confidence level         */
    char            description[128]; /* Human-readable description        */
    char            unit[32];      /* Unit string (e.g., "ps", "mV")       */
} MeasurementResult;

/**
 * @brief Aggregate compliance test report.
 *
 * Holds all measurement results for a single device under test (DUT)
 * against a specific compliance standard.
 *
 * Implementation follows USB-IF Compliance Program methodology
 * (USB 3.2 Spec §6.8 Electrical Compliance Testing).
 */
typedef struct {
    ComplianceStandard standard;          /* Target standard                */
    char        dut_identifier[64];       /* Device under test ID           */
    double      ambient_temp;             /* Ambient temperature (°C)       */
    double      supply_voltage;           /* Supply voltage (V)             */
    uint32_t    num_measurements;         /* Number of measurements taken   */
    MeasurementResult measurements[128];  /* Individual measurement results */
    uint32_t    num_warnings;             /* Count of marginal results      */
    uint32_t    num_errors;              /* Count of hard failures          */
    uint32_t    timestamp;               /* Test completion time (Unix)     */
    bool        overall_pass;            /* All required tests passed       */
    char        report_filepath[256];    /* Path to generated report        */
} ComplianceReport;

/* ==========================================================================
 * L3: Mathematical Structures — Statistical and curve-fit data
 * ========================================================================== */

/**
 * @brief Bathtub curve data point.
 *
 * The bathtub curve plots BER vs. sampling time offset. It is the
 * cumulative distribution function (CDF) of the jitter PDF convolved
 * with the transition density.
 *
 * Mathematical foundation:
 *   BER(Δt) = (ρ_t/2) * [erfc((Δt - μ)/σ√2) + erfc((-Δt - μ)/σ√2)]
 * where ρ_t is transition density, μ is mean jitter, σ is RJ rms.
 *
 * Reference: Agilent AN 5989-5903EN "Analyzing Jitter Using
 * Keysight EZJIT Plus Software"
 */
typedef struct {
    double time_offset;    /* Sampling time offset from center (UI)    */
    double ber_measured;   /* Measured bit error ratio                 */
    double ber_fitted;     /* Fitted BER from Dual-Dirac model         */
    double lower_bound;    /* Lower confidence bound (e.g., Q-scale)   */
    double upper_bound;    /* Upper confidence bound                    */
} BathtubPoint;

/**
 * @brief Jitter frequency spectrum bin.
 *
 * For periodic jitter (PJ) identification, spectral analysis of the
 * TIE sequence reveals discrete spurs corresponding to periodic
 * interference sources (e.g., switching power supply at 100 kHz).
 *
 * Theorem (Parseval for jitter spectrum):
 *   Total jitter power = ∑|J(f_k)|² · Δf = TIE_rms²
 */
typedef struct {
    double frequency;      /* Frequency of this bin (Hz)               */
    double magnitude;      /* Jitter magnitude at this freq (s)        */
    double phase;          /* Phase at this frequency (radians)        */
} JitterSpectrumBin;

/**
 * @brief Q-scale transformation data for jitter extrapolation.
 *
 * The Q-scale transforms BER to a linear scale for extrapolation
 * to low BER values (e.g., 10⁻¹²) from higher BER measurements
 * (e.g., 10⁻⁶).
 *
 * Q(BER) = √2 · erfc⁻¹(2 · BER)
 *
 * This linearizes the RJ contribution, enabling separation of
 * RJ (slope) from DJ (intercept).
 */
typedef struct {
    double *ber_values;    /* Array of measured BER values             */
    double *q_values;      /* Corresponding Q-scale values             */
    size_t  count;         /* Number of data points                    */
    double  slope;         /* Fitted slope = 1/(RJ_rms * √2)          */
    double  intercept;     /* Fitted intercept related to DJ_δδ       */
    double  r_squared;     /* Goodness-of-fit (R²)                    */
} QScaleFit;

/* ==========================================================================
 * L4: Fundamental Laws — Jitter budgeting and BER prediction
 * ========================================================================== */

/**
 * @brief Compute the crest factor α for a given BER target.
 *
 * From Dual-Dirac model:
 *   α(BER) = √2 · erfc⁻¹(2 · BER)
 *
 * This is the number of RJ standard deviations needed to achieve
 * the specified BER. For BER = 10⁻¹², α ≈ 14.069.
 * For BER = 10⁻¹⁵, α ≈ 15.888.
 *
 * @param ber  Target bit error ratio (e.g., 1e-12)
 * @return     Crest factor α(BER)
 *
 * Time complexity: O(1) — numerical approximation of erfc⁻¹
 * Space complexity: O(1)
 */
double compliance_crest_factor(double ber);

/**
 * @brief Predict total jitter (TJ) at a target BER from jitter components.
 *
 * TJ(BER) = α(BER) · RJ_rms + DJ_δδ
 *
 * This is the fundamental jitter budget equation per
 * Fibre Channel MJSQ (Methodologies for Jitter and Signal Quality).
 *
 * @param rj_rms    Random jitter RMS value (seconds)
 * @param dj_dd     Deterministic jitter dual-Dirac delta (seconds)
 * @param target_ber Target bit error ratio
 * @return          Predicted total jitter (seconds)
 *
 * Complexity: O(1)
 * Reference: IEEE 802.3bj Annex 92A, FC-MJSQ Rev 16
 */
double compliance_predict_tj(double rj_rms, double dj_dd, double target_ber);

/**
 * @brief Compute measurement uncertainty propagation.
 *
 * For a function f(x₁, ..., xₙ) with independent measurements,
 * the combined standard uncertainty per GUM (Guide to the
 * Expression of Uncertainty in Measurement, JCGM 100:2008):
 *
 *   u_c²(f) = ∑ᵢ (∂f/∂xᵢ)² · u²(xᵢ)
 *
 * @param uncertainties  Array of individual measurement uncertainties
 * @param sensitivities  Array of sensitivity coefficients (∂f/∂xᵢ)
 * @param count          Number of contributing sources
 * @return               Combined standard uncertainty
 *
 * Complexity: O(n)
 */
double compliance_combined_uncertainty(
    const double *uncertainties,
    const double *sensitivities,
    size_t count);

/* ==========================================================================
 * Core API — Compliance Test Framework
 * ========================================================================== */

/**
 * @brief Initialize a new compliance test report.
 *
 * @param report    Pointer to report struct to initialize
 * @param standard  Target compliance standard
 * @param dut_id    Device under test identifier string
 *
 * Complexity: O(1)
 */
void compliance_report_init(
    ComplianceReport *report,
    ComplianceStandard standard,
    const char *dut_id);

/**
 * @brief Add a measurement result to the compliance report.
 *
 * This function checks the measured value against the specification
 * limits and auto-assigns pass/fail/marginal status.
 *
 * @param report  The compliance report to append to
 * @param type    Measurement type
 * @param value   Measured value
 * @param uncertainty   Measurement uncertainty (1-sigma)
 * @param spec_min      Lower specification limit
 * @param spec_max      Upper specification limit
 *
 * Complexity: O(1)
 */
void compliance_report_add_measurement(
    ComplianceReport *report,
    MeasurementType type,
    double value,
    double uncertainty,
    double spec_min,
    double spec_max);

/**
 * @brief Evaluate overall compliance: all required tests must pass.
 *
 * Iterates all measurements, flags failures and marginals,
 * sets report->overall_pass accordingly.
 *
 * @param report  The compliance report to evaluate
 *
 * Complexity: O(n) where n is number of measurements
 * Per USB-IF Compliance Program: any single FAIL = overall FAIL
 */
void compliance_report_evaluate(ComplianceReport *report);

/**
 * @brief Look up the standard name string from its enum value.
 *
 * @param standard  The standard enum value
 * @return          Pointer to static string (e.g., "HDMI 2.1 FRL")
 *
 * Complexity: O(1)
 */
const char *compliance_standard_name(ComplianceStandard standard);

/**
 * @brief Get the data rate for a given standard in bits per second.
 *
 * @param standard  The standard enum value
 * @return          Nominal data rate in bps (0 = unknown)
 *
 * Complexity: O(1)
 */
double compliance_standard_data_rate(ComplianceStandard standard);

/**
 * @brief Convert measurement type to human-readable string.
 *
 * @param type  Measurement type enum value
 * @return      Static string description
 *
 * Complexity: O(1)
 */
const char *measurement_type_name(MeasurementType type);

/**
 * @brief Convert pass/fail status to human-readable string.
 *
 * @param status  Result status enum value
 * @return        Static string (e.g., "PASS", "FAIL")
 *
 * Complexity: O(1)
 */
const char *pass_fail_status_name(PassFailStatus status);

/**
 * @brief Generate a formatted text report from the compliance results.
 *
 * Produces a multi-line report with all measurements, limits,
 * margins, and overall pass/fail verdict.
 *
 * @param report   The populated compliance report
 * @param buffer   Output buffer (caller-allocated)
 * @param bufsize  Size of output buffer in bytes
 * @return         Number of bytes written (excluding null terminator)
 *
 * Complexity: O(n) where n is number of measurements
 */
int compliance_report_generate_text(
    const ComplianceReport *report,
    char *buffer,
    size_t bufsize);

#ifdef __cplusplus
}
#endif

#endif /* COMPLIANCE_TEST_H */

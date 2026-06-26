/**
 * @file equalization_test.h
 * @brief Equalizer compliance testing for high-speed serial links
 *
 * Implements equalization analysis and compliance verification for
 * CTLE (Continuous-Time Linear Equalizer), DFE (Decision Feedback
 * Equalizer), and FFE (Feed-Forward Equalizer) used in HDMI 2.1 FRL,
 * USB 3.2/4.0, and PCIe 3.0/4.0/5.0/6.0 physical layers.
 *
 * Knowledge Coverage:
 *   L1 Definitions: CTLE, DFE, FFE, tap coefficients, transfer function
 *   L2 Core Concepts: ISI mitigation, zero-forcing, MMSE adaptation
 *   L3 Math Structures: Convolution, z-transform, pole-zero analysis
 *   L5 Algorithms: LMS adaptation, zero-forcing equalization
 *
 * Reference:
 *   - PCIe Base Spec Rev 5.0 §8.3.3 (Equalization)
 *   - USB 4.0 Spec §6.5 (Transmitter Equalization)
 *   - Proakis & Salehi, "Digital Communications" (2008) Ch.10
 * Course Mapping: MIT 6.450, Stanford EE359, Berkeley EE123
 */

#ifndef EQUALIZATION_TEST_H
#define EQUALIZATION_TEST_H

#include "compliance_test.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — Equalizer data structures
 * ========================================================================== */

/** Maximum feed-forward equalizer taps */
#define EQ_FFE_MAX_TAPS         16
/** Maximum DFE taps */
#define EQ_DFE_MAX_TAPS         16
/** Maximum CTLE peaking filter stages */
#define EQ_CTLE_MAX_STAGES      4
/** LMS adaptation maximum iterations */
#define EQ_LMS_MAX_ITERATIONS   10000
/** LMS convergence threshold */
#define EQ_LMS_CONVERGE_EPS     1e-9

/**
 * @brief Equalizer type enumeration.
 */
typedef enum {
    EQ_TYPE_CTLE           = 0,  /* Continuous-Time Linear Equalizer        */
    EQ_TYPE_DFE            = 1,  /* Decision Feedback Equalizer             */
    EQ_TYPE_FFE            = 2,  /* Feed-Forward Equalizer (Tx pre-emphasis) */
    EQ_TYPE_CTLE_DFE       = 3,  /* Cascade: CTLE + DFE                     */
    EQ_TYPE_CTLE_FFE       = 4   /* Cascade: CTLE + FFE                     */
} EqualizerType;

/**
 * @brief Continuous-Time Linear Equalizer (CTLE).
 *
 * CTLE is an analog filter that boosts high-frequency content to
 * compensate for channel loss. Common implementations include:
 * - Single-pole high-pass with peaking
 * - Multi-stage with programmable peaking gain
 *
 * Transfer function (1-stage):
 *   H(s) = (ω_p1 · (s + ω_z)) / (ω_z · (s + ω_p2))
 * where ω_z < ω_p2 produces high-frequency peaking.
 *
 * PCIe 4.0 CTLE specification defines DC gain and peaking gain.
 */
typedef struct {
    uint32_t num_stages;                       /* Number of CTLE stages     */
    double   dc_gain_dB;                       /* DC gain in dB             */
    double   peaking_gain_dB;                  /* High-frequency peaking in dB */
    double   pole_freq[EQ_CTLE_MAX_STAGES];    /* Pole frequencies (Hz)     */
    double   zero_freq[EQ_CTLE_MAX_STAGES];    /* Zero frequencies (Hz)     */
    double   bandwidth_Hz;                     /* -3dB bandwidth (Hz)       */
    bool     adaptive;                         /* Adaptive vs fixed CTLE    */
} CTLEConfig;

/**
 * @brief Decision Feedback Equalizer (DFE).
 *
 * DFE uses previously detected symbols to cancel post-cursor ISI.
 * Unlike FFE, DFE does not amplify noise because it uses quantized
 * decisions rather than noisy analog samples.
 *
 * Operation:
 *   ỹ[n] = y[n] - ∑_{k=1}^{N} d[k] · a[n-k]
 * where y[n] is the input sample after CTLE, a[n-k] are previous
 * decisions, and d[k] are the DFE tap coefficients.
 *
 * PCIe 5.0 DFE supports up to 16 taps with 1-bit resolution each.
 */
typedef struct {
    uint32_t num_taps;                     /* Number of DFE taps            */
    double   taps[EQ_DFE_MAX_TAPS];        /* DFE tap coefficients          */
    double   step_size;                    /* LMS adaptation step size (μ)  */
    bool     converged;                    /* Whether LMS has converged      */
    double   final_mse;                    /* Mean squared error at convergence */
    uint32_t iterations;                   /* Iterations to converge        */
} DFEConfig;

/**
 * @brief Feed-Forward Equalizer (FFE) / Transmitter Pre-emphasis.
 *
 * FFE is typically implemented at the transmitter as pre-emphasis
 * (de-emphasis in PCIe terms). It boosts the first post-transition
 * bit to counteract channel loss.
 *
 * Operation (3-tap FFE):
 *   y[n] = c[-1]·x[n-1] + c[0]·x[n] + c[1]·x[n+1]
 *
 * PCIe defines presets with specific pre-shoot and de-emphasis ratios:
 *   P4: C[-1]=0, C[0]=1, C[1]=-0.167 (3.5 dB de-emphasis)
 *   P7: C[-1]=0, C[0]=1, C[1]=-0.250 (6.0 dB de-emphasis)
 */
typedef struct {
    uint32_t num_taps;                     /* Total number of taps          */
    int      precursor_taps;               /* Number of pre-cursor taps     */
    double   taps[EQ_FFE_MAX_TAPS];        /* FFE tap coefficients          */
    double   de_emphasis_dB;               /* De-emphasis ratio in dB       */
    double   pre_shoot_dB;                 /* Pre-shoot ratio in dB         */
    double   boost_dB;                     /* Total boost in dB             */
} FFEConfig;

/**
 * @brief Equalization test result for a specific configuration.
 *
 * Evaluates the equalizer's ability to open the eye sufficiently
 * for the target BER. Used in PCIe link equalization testing.
 */
typedef struct {
    EqualizerType type;                    /* Equalizer type tested         */
    CTLEConfig    ctle;                    /* CTLE configuration            */
    DFEConfig     dfe;                     /* DFE configuration             */
    FFEConfig     ffe;                     /* FFE configuration             */
    double        eye_height_before;       /* Eye height before EQ (mV)     */
    double        eye_width_before;        /* Eye width before EQ (UI)      */
    double        eye_height_after;        /* Eye height after EQ (mV)      */
    double        eye_width_after;         /* Eye width after EQ (UI)       */
    double        ber_before;              /* Estimated BER before EQ       */
    double        ber_after;               /* Estimated BER after EQ        */
    bool          compliance_pass;         /* Meets eye opening target      */
    uint32_t      adaptation_time_ms;      /* Time to adapt (ms)            */
} EQTestResult;

/* ==========================================================================
 * L2: Core Concepts — Channel and pulse response
 * ========================================================================== */

/**
 * @brief Sampled channel pulse response.
 *
 * Represents the channel's single-bit response (SBR), which is the
 * fundamental characterization for ISI analysis and equalizer design.
 */
typedef struct {
    double   *samples;                     /* Pulse response samples        */
    size_t    length;                      /* Number of samples             */
    double    sample_period;               /* Sample period (s)             */
    double    cursor_index;                /* Main cursor sample index      */
    double    cursor_value;                /* Main cursor amplitude         */
} PulseResponse;

/* ==========================================================================
 * Core API — Equalizer analysis
 * ========================================================================== */

/**
 * @brief Initialize a CTLE configuration with specified peaking.
 *
 * @param ctle              CTLE config to initialize
 * @param dc_gain_dB        DC gain
 * @param peaking_gain_dB   High-frequency peaking gain
 * @param bandwidth_Hz      -3dB bandwidth
 * @param num_stages        Number of peaking stages (1-4)
 * @return                  0 on success
 *
 * Complexity: O(1)
 */
int eq_ctle_init(
    CTLEConfig *ctle,
    double dc_gain_dB,
    double peaking_gain_dB,
    double bandwidth_Hz,
    uint32_t num_stages);

/**
 * @brief Compute CTLE frequency response magnitude at a given frequency.
 *
 * Evaluates |H(jω)| for the CTLE transfer function.
 *
 * @param ctle       CTLE configuration
 * @param freq_Hz    Frequency in Hz
 * @return           Magnitude in linear units (not dB)
 *
 * Complexity: O(stages)
 */
double eq_ctle_magnitude(
    const CTLEConfig *ctle,
    double freq_Hz);

/**
 * @brief Apply CTLE to a sampled waveform.
 *
 * Filters the input waveform through the CTLE transfer function.
 * Uses bilinear transform to convert s-domain poles/zeros to
 * z-domain for digital implementation.
 *
 * @param ctle            CTLE configuration
 * @param input           Input waveform samples
 * @param output          Output waveform (caller allocated)
 * @param num_samples     Number of samples
 * @param sample_rate_Hz  Sample rate in Hz
 * @return                0 on success
 *
 * Complexity: O(num_samples · stages)
 *
 * Algorithm: Bilinear transform IIR filter
 *   For each s-domain stage (pole p_k, zero z_k):
 *     Map to z-domain: H(z) = H(s) | s = 2·Fs·(z-1)/(z+1)
 *     Apply as biquad cascade
 */
int eq_ctle_apply(
    const CTLEConfig *ctle,
    const double *input,
    double *output,
    size_t num_samples,
    double sample_rate_Hz);

/**
 * @brief Initialize DFE taps using LMS adaptation on training data.
 *
 * Adapts DFE coefficient taps to minimize mean squared error
 * between equalized output and known training sequence.
 *
 * @param dfe              DFE config (step_size must be set)
 * @param training_input   Received samples after CTLE
 * @param training_symbols Known transmitted symbols (-1, +1)
 * @param num_symbols      Training sequence length
 * @return                 0 on success
 *
 * Complexity: O(num_symbols · iterations · taps)
 *
 * Algorithm: LMS adaptation per Proakis §10.3.3
 *   For each iteration k:
 *     For each symbol n:
 *       est = y[n] - Σ d[i] · â[n-i]
 *       â = sign(est)
 *       For each tap i:
 *         d[i] += μ · error · â[n-i]
 *       error = training_symbols[n] - est
 *
 * Reference: Widrow & Hoff (1960), Proakis & Salehi (2008)
 */
int eq_dfe_adapt_lms(
    DFEConfig *dfe,
    const double *training_input,
    const double *training_symbols,
    size_t num_symbols);

/**
 * @brief Apply DFE to received samples.
 *
 * Equalizes the input samples using the trained DFE taps.
 *
 * @param dfe          Trained DFE configuration
 * @param input        Received samples after CTLE
 * @param output       Equalized samples (caller allocated)
 * @param num_samples  Number of samples to process
 * @return             0 on success
 *
 * Complexity: O(num_samples · taps)
 */
int eq_dfe_apply(
    const DFEConfig *dfe,
    const double *input,
    double *output,
    size_t num_samples);

/**
 * @brief Compute FFE tap coefficients using zero-forcing criterion.
 *
 * Zero-forcing equalizer completely cancels ISI at the cost of
 * potential noise enhancement.
 *
 * Given the channel pulse response h[n], the ZF equalizer taps c[n]
 * satisfy: h[n] * c[n] = δ[n - delay]
 *
 * This is solved by inverting the Toeplitz convolution matrix.
 *
 * @param ffe            FFE config to populate
 * @param pulse_response Channel pulse response
 * @param target_cursor  Desired main tap index
 * @return               0 on success
 *
 * Complexity: O(taps³) for matrix inversion
 *
 * Reference: Proakis §10.1.2 (Zero-Forcing Equalizer)
 */
int eq_ffe_zero_forcing(
    FFEConfig *ffe,
    const PulseResponse *pulse_response,
    int target_cursor);

/**
 * @brief Compute PCIe standard FFE preset coefficients.
 *
 * PCIe Base Spec §8.3.3 defines 11 preset equalization configurations:
 *
 * | Preset | Pre-shoot (dB) | De-emphasis (dB) | C[-1] | C[0] | C[+1] |
 * |--------|----------------|------------------|-------|------|--------|
 * | P4     | 0              | -3.5            | 0     | 1    | -0.167 |
 * | P7     | 0              | -6.0            | 0     | 1    | -0.250 |
 * | P10    | 0              | -3.5            | 0     | 1    | -0.167 |
 *
 * @param ffe     FFE config to populate
 * @param preset  PCIe preset number (0-10)
 * @return        0 on success, non-zero if invalid preset
 *
 * Complexity: O(1)
 */
int eq_ffe_pcie_preset(
    FFEConfig *ffe,
    int preset);

/**
 * @brief Compute total equalizer boost at Nyquist frequency.
 *
 * Evaluates the combined frequency response of CTLE + FFE at
 * the Nyquist frequency (bit_rate / 2).
 *
 * @param ctle           CTLE configuration
 * @param ffe            FFE configuration
 * @param bit_rate       Data rate in bps
 * @return               Total boost at Nyquist in dB
 *
 * Complexity: O(ffe_taps)
 */
double eq_combined_nyquist_boost(
    const CTLEConfig *ctle,
    const FFEConfig *ffe,
    double bit_rate);

/**
 * @brief Estimate equalized eye opening.
 *
 * Predicts post-equalization eye height and width using the
 * pulse response and equalizer coefficients.
 *
 * @param pulse_response  Channel pulse response
 * @param ctle            CTLE config (NULL if not used)
 * @param dfe             DFE config (NULL if not used)
 * @param ffe             FFE config (NULL if not used)
 * @param eye_height      Output: predicted eye height (normalized)
 * @param eye_width       Output: predicted eye width (UI)
 * @return                0 on success
 *
 * Complexity: O(pulse_len · taps)
 *
 * Algorithm: Convolve pulse response with equalizer response,
 * then extract eye opening from combined pulse response using
 * peak distortion analysis.
 */
int eq_predict_eye_opening(
    const PulseResponse *pulse_response,
    const CTLEConfig *ctle,
    const DFEConfig *dfe,
    const FFEConfig *ffe,
    double *eye_height,
    double *eye_width);

/**
 * @brief Verify PCIe equalization compliance.
 *
 * Checks whether the adapted equalizer settings meet the PCIe
 * compliance requirements: minimum eye height, minimum eye width,
 * and convergence within the allowed time.
 *
 * @param result         Equalizer test result to check
 * @param gen            PCIe generation (1-6)
 * @param eye_height_min Minimum required eye height (mV)
 * @param eye_width_min  Minimum required eye width (UI)
 * @return               true if compliant
 *
 * Complexity: O(1)
 */
bool eq_verify_pcie_compliance(
    const EQTestResult *result,
    int gen,
    double eye_height_min,
    double eye_width_min);

#ifdef __cplusplus
}
#endif

#endif /* EQUALIZATION_TEST_H */

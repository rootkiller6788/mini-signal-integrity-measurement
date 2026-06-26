/**
 * @file eye_diagram.h
 * @brief Eye Diagram Construction and Analysis for Signal Integrity
 *
 * Knowledge Mapping:
 *   L1 Definitions:  Eye diagram, eye height, eye width, jitter, BER contour
 *   L2 Concepts:     ISI (Inter-Symbol Interference), unit interval (UI),
 *                    rise/fall time, extinction ratio
 *   L3 Math:         Convolution of pulse response with random bit sequence,
 *                    statistical eye from S-parameters
 *   L4 Laws:         Nyquist ISI criterion, matched filter bound
 *   L5 Algorithms:   Double edge response superposition, statistical eye
 *                    from S21 impulse response, peak distortion analysis
 *   L6 Problems:     PCIe Gen3/4/5 eye compliance, USB 3.0 eye mask test,
 *                    DDR5 DQ eye analysis
 *
 * Reference: B. Analui et al., "Statistical Eye Diagram for High-Speed
 *            Interconnects", IEEE Trans. Advanced Packaging, 2006.
 *            J. Caroselli, "Modeling and Analysis of High-Speed Links",
 *            DesignCon, 2005.
 *
 * Applications: PCIe, USB, DDR, HDMI, SerDes, Tesla, SpaceX, iPhone
 */

#ifndef EYE_DIAGRAM_H
#define EYE_DIAGRAM_H

#include "s_parameter.h"

/* ============================================================================
 * L1: Eye Diagram Core Definitions
 * ============================================================================ */

/**
 * @brief Eye diagram measurement configuration
 */
typedef struct {
    double    bit_rate_bps;      /**< Data rate in bits per second */
    double    ui_s;              /**< Unit interval = 1/bit_rate */
    int       num_bits;          /**< Number of bits to simulate */
    int       samples_per_ui;    /**< Time resolution per UI */
    double    rise_time_s;       /**< 20%-80% rise time */
    double    fall_time_s;       /**< 80%-20% fall time */
    double    voltage_high;      /**< Logic high voltage */
    double    voltage_low;       /**< Logic low voltage */
    int       pattern_type;      /**< 0=PRBS7, 1=PRBS15, 2=PRBS31, 3=clock */
    double    rj_rms_s;          /**< Random jitter RMS */
    double    dj_pp_s;           /**< Deterministic jitter peak-to-peak */
    double    dcd_pp_s;          /**< Duty cycle distortion peak-to-peak */
} eye_config_t;

/**
 * @brief Eye diagram measurement results
 */
typedef struct {
    double    eye_height_v;      /**< Vertical eye opening at center */
    double    eye_width_s;       /**< Horizontal eye opening at center */
    double    eye_width_ui;      /**< Eye width in UI */
    double    eye_amplitude_v;   /**< Total amplitude (high-low) */
    double    rj_rms_s;          /**< Measured random jitter RMS */
    double    tj_pp_s;           /**< Total jitter peak-to-peak at BER=1e-12 */
    double    dj_pp_s;           /**< Decomposed deterministic jitter */
    double    rise_time_s;       /**< Measured 20%-80% rise time */
    double    fall_time_s;       /**< Measured 80%-20% fall time */
    double    extinction_ratio_db; /**< ER = 10*log10(P1/P0) */
    double    q_factor;          /**< Q = (mu1-mu0)/(sigma1+sigma0) */
    double    ber_estimate;      /**< Estimated BER from Q-factor */
    int       is_mask_violation; /**< 1 if eye mask violated */
    double    mask_margin_v;     /**< Margin to mask in voltage */
    double    mask_margin_s;     /**< Margin to mask in time */
} eye_result_t;

/**
 * @brief Eye mask definition (e.g., PCIe Base Spec mask)
 */
typedef struct {
    double    x1_ui, y1_v;       /**< Upper-left corner */
    double    x2_ui, y2_v;       /**< Upper-right corner */
    double    x3_ui, y3_v;       /**< Lower-left corner */
    double    x4_ui, y4_v;       /**< Lower-right corner */
    char      name[64];          /**< Mask name (e.g., "PCIe_Gen4") */
} eye_mask_t;

/**
 * @brief Bathtub curve data for jitter analysis
 */
typedef struct {
    double   *ber_levels;        /**< BER values [10^-3, 10^-4, ..., 10^-12] */
    double   *eye_widths;        /**< Eye width at each BER */
    int       num_levels;
    double    tj_at_1e12;        /**< Total jitter at BER=1e-12 */
} bathtub_curve_t;

/* ============================================================================
 * L2: Eye Diagram Generation Methods
 * ============================================================================ */

/**
 * @brief Generate eye diagram from S-parameter channel response
 *
 * Algorithm (Statistical Eye - Peak Distortion Analysis):
 *   1. Compute pulse response from S21(f) via IFFT
 *   2. Construct single-bit response (SBR) = pulse response
 *   3. For each sampling phase, compute:
 *        y(t) = sum_k b_k * h(t - k*UI)
 *      where b_k is the k-th bit (+1 or -1)
 *   4. Accumulate histogram at each sampling phase
 *   5. Extract eye opening from histogram at BER threshold
 *
 * Complexity: O(N_bits * N_samples_per_UI)
 */
int eye_diagram_from_sparam(const sparam_dataset_t *ds,
                              const eye_config_t *config,
                              eye_result_t *result);

/**
 * @brief Generate eye diagram using double-edge response (DER) method
 *
 * More accurate than single-bit response for nonlinear channels.
 * DER = step_response(t) - step_response(t - UI)
 *
 * Reference: B. Casper et al., "An Accurate and Efficient Analysis
 *            Method for Multi-Gb/s Chip-to-Chip Signaling Schemes",
 *            VLSI Symp., 2002.
 */
int eye_diagram_der_method(const sparam_dataset_t *ds,
                             const eye_config_t *config,
                             eye_result_t *result);

/**
 * @brief Compute statistical eye from channel S-parameters
 *
 * Uses the method from Analui et al. (2006):
 *   - Compute pulse response from S21
 *   - Convolve with random bit sequence
 *   - Build probability density at each sampling phase
 *   - Extract eye contours at specified BER
 *
 * This is the preferred method for >10 Gbps links where
 * exhaustive bit-by-bit simulation is too slow.
 */
int eye_diagram_statistical(const sparam_dataset_t *ds,
                              const eye_config_t *config,
                              eye_result_t *result);

/* ============================================================================
 * L3: Eye Diagram Analysis
 * ============================================================================ */

/**
 * @brief Measure eye height at a given horizontal position
 *
 * Eye height is the vertical opening between the inner edges
 * of the upper and lower histograms at the eye center.
 *
 * @param waveform   Time-domain eye data
 * @param num_ui     Number of UIs in waveform
 * @param samples_ui Samples per UI
 * @param ber        Target BER (e.g., 1e-12)
 * @return Eye height in volts
 */
double eye_measure_height(const double *waveform, int num_ui,
                           int samples_ui, double ber);

/**
 * @brief Measure eye width at a given vertical position
 *
 * Eye width is the horizontal opening between the inner edges
 * of the left and right histograms at the zero crossing.
 */
double eye_measure_width(const double *waveform, int num_ui,
                          int samples_ui, double ber);

/**
 * @brief Measure rise time from eye diagram
 *
 * Rise time = time from 20% to 80% of full amplitude
 * on the rising edge at eye center.
 */
double eye_measure_rise_time(const double *waveform, int num_ui,
                              int samples_ui, double ui_s);

/**
 * @brief Measure fall time from eye diagram
 */
double eye_measure_fall_time(const double *waveform, int num_ui,
                              int samples_ui, double ui_s);

/**
 * @brief Check eye mask compliance
 *
 * Returns 1 if any sample falls inside the mask polygon.
 */
int eye_check_mask(const double *waveform, int num_ui,
                    int samples_ui, const eye_mask_t *mask,
                    double *margin_v, double *margin_s);

/* ============================================================================
 * L4: Jitter Analysis
 * ============================================================================ */

/**
 * @brief Jitter decomposition: separate RJ, DJ, DCD
 *
 * Algorithm (Spectral method):
 *   1. Measure TIE (Time Interval Error) at each edge
 *   2. Compute TIE spectrum via FFT
 *   3. RJ = RMS of noise floor in spectrum
 *   4. DJ = peak-to-peak of deterministic spectral components
 *   5. DCD = even-odd difference in TIE
 *
 * Reference: Fibre Channel MJSQ, "Methodologies for Jitter and
 *            Signal Quality Specification"
 */
int eye_jitter_decomposition(const double *tie_data, int num_edges,
                              double *rj_rms, double *dj_pp,
                              double *dcd_pp);

/**
 * @brief Build bathtub curve from TIE histogram
 *
 * Bathtub curve shows eye width vs BER by integrating
 * the jitter histogram tails.
 *
 * Complexity: O(N_histogram * N_BER_levels)
 */
int eye_bathtub_curve(const double *tie_data, int num_edges,
                       bathtub_curve_t *bathtub);

/**
 * @brief Compute total jitter at a given BER from bathtub curve
 *
 * TJ(BER) = DJ + alpha(BER) * RJ
 *
 * where alpha(BER) is the crest factor for Gaussian noise:
 *   alpha ? 14.069 at BER=1e-12 (Q-function inverse)
 */
double eye_total_jitter(double rj_rms, double dj_pp, double ber);

/* ============================================================================
 * L5: Advanced Eye Analysis
 * ============================================================================ */

/**
 * @brief Compute channel operating margin (COM) per IEEE 802.3
 *
 * COM quantifies the signal-to-noise ratio at the receiver
 * decision point, accounting for ISI, crosstalk, jitter, and noise.
 *
 * Reference: IEEE 802.3 Annex 93A, "Channel Operating Margin"
 */
double eye_channel_operating_margin(const sparam_dataset_t *ds,
                                      const eye_config_t *config);

/**
 * @brief Estimate BER from eye diagram Q-factor
 *
 * BER = 0.5 * erfc(Q / sqrt(2))
 *
 * Q = (mu1 - mu0) / (sigma1 + sigma0)
 *
 * This is accurate for thermal-noise-dominated channels.
 */
double eye_ber_from_qfactor(double q_factor);

/**
 * @brief Compute Q-factor from eye statistics
 *
 * Q = (V_high_avg - V_low_avg) / (sigma_high + sigma_low)
 */
double eye_qfactor_from_histogram(const double *levels_high,
                                   const double *levels_low,
                                   int num_samples);

/**
 * @brief Standard eye masks
 *
 * @param mask_name  One of: "PCIe_Gen3", "PCIe_Gen4", "PCIe_Gen5",
 *                   "USB3_5G", "USB3_10G", "HDMI_2_1", "DDR5"
 * @return Predefined mask, or all-zeros if name not found
 */
eye_mask_t eye_mask_get_standard(const char *mask_name);

/* ============================================================================
 * Memory Management
 * ============================================================================ */

eye_result_t *eye_result_alloc(void);
void eye_result_free(eye_result_t *result);
bathtub_curve_t *eye_bathtub_alloc(int num_levels);
void eye_bathtub_free(bathtub_curve_t *bathtub);
void eye_config_init(eye_config_t *config, double bit_rate_bps);

#endif /* EYE_DIAGRAM_H */

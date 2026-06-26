/**
 * @file    eye_diagram.h
 * @brief   Eye Diagram Measurement — Data Structures and API
 *
 * Defines core data structures for eye diagram construction, analysis,
 * and mask compliance testing. Implements the concepts from:
 *   - Agilent Application Note 1550-15: "Understanding Eye Diagram Measurements"
 *   - Tektronix "Fundamentals of Eye Diagrams" (2020)
 *   - Derickson & Muller "Digital Communications Test and Measurement" (2008)
 *
 * Eye diagram = superposition of all possible bit sequences on a single
 * unit interval, revealing signal integrity metrics.
 *
 * @course  Stanford EE359, MIT 6.450, Berkeley EE123, ETH 227-0436
 * @level   L1 Definitions, L2 Core Concepts
 */

#ifndef EYE_DIAGRAM_H
#define EYE_DIAGRAM_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Constants ─────────────────────────────────────────────────────────── */

/** Maximum number of UI divisions in histogram (horizontal resolution) */
#define EYE_HISTOGRAM_BINS_X   128

/** Maximum number of voltage bins in histogram (vertical resolution) */
#define EYE_HISTOGRAM_BINS_Y   64

/** Maximum number of mask polygon vertices */
#define EYE_MASK_MAX_VERTICES  32

/** Default number of samples to accumulate before analysis */
#define EYE_DEFAULT_SAMPLE_COUNT 100000

/** Default bit period in picoseconds (10 Gbps) */
#define EYE_DEFAULT_BIT_PERIOD_PS 100.0

/* ─── L1: Core Data Structure Definitions ───────────────────────────────── */

/**
 * @brief Eye diagram measurement configuration.
 *
 * Configures the sampling parameters for eye diagram construction.
 * The eye diagram overlays all bit periods onto a single UI window.
 *
 * Reference: Tektronix "Fundamentals of Eye Diagrams" (2020), Section 2.1
 */
typedef struct {
    double bit_period_ps;        /**< Unit interval (UI) in picoseconds */
    double samples_per_ui;       /**< Number of sample points per UI */
    double trigger_level_mv;     /**< Trigger threshold in millivolts */
    double voltage_scale_mv;     /**< Full-scale voltage range in mV */
    int    histogram_bins_x;     /**< Number of horizontal histogram bins */
    int    histogram_bins_y;     /**< Number of vertical histogram bins */
    double histogram_v_min_mv;   /**< Lower bound of voltage histogram (mV) */
    double histogram_v_max_mv;   /**< Upper bound of voltage histogram (mV) */
    int    accumulate_count;     /**< Number of UI to accumulate */
} eye_diagram_config_t;

/**
 * @brief 2D histogram accumulator for eye diagram rendering.
 *
 * Each bin [x][y] counts how many sample points fall into a specific
 * (time_offset, voltage) cell within the UI window.
 *
 * Reference: Agilent AN 1550-15, Section 3.2 "Eye Diagram Construction"
 */
typedef struct {
    uint64_t bins[EYE_HISTOGRAM_BINS_X][EYE_HISTOGRAM_BINS_Y];
    double   x_edges[EYE_HISTOGRAM_BINS_X + 1];  /**< Time bin edges (0 to 1 UI) */
    double   y_edges[EYE_HISTOGRAM_BINS_Y + 1];  /**< Voltage bin edges (mV) */
    int      nx;                                 /**< Number of x bins */
    int      ny;                                 /**< Number of y bins */
    uint64_t total_samples;                      /**< Total accumulated samples */
} eye_diagram_histogram_t;

/**
 * @brief Eye opening measurement results.
 *
 * Contains all primary eye diagram metrics extracted from the 2D histogram
 * or directly from waveform data.
 *
 *   Eye Height (vertical opening):
 *     The vertical distance between the inner edges of the '1' level
 *     and '0' level distributions at the center of the eye.
 *
 *   Eye Width (horizontal opening):
 *     The time interval where the eye is open, measured at the
 *     50% crossing level.
 *
 *   Eye Amplitude:
 *     The mean voltage difference between logic '1' and logic '0' levels.
 *
 *   Q-factor:
 *     Q = (μ₁ - μ₀) / (σ₁ + σ₀)
 *     A measure of signal-to-noise ratio in the eye.
 *
 * Reference: Proakis & Salehi (2008), Chap 4.3
 * Reference: Agilent AN 1550-15, Section 4 "Eye Measurements"
 */
typedef struct {
    /* ── Vertical metrics ── */
    double eye_height_mv;        /**< Vertical eye opening (mV) */
    double eye_amplitude_mv;     /**< Logic '1' to '0' level difference (mV) */
    double level_one_mean_mv;    /**< Mean voltage of logic '1' level (mV) */
    double level_zero_mean_mv;   /**< Mean voltage of logic '0' level (mV) */
    double level_one_sigma_mv;   /**< Std dev of logic '1' level noise (mV) */
    double level_zero_sigma_mv;  /**< Std dev of logic '0' level noise (mV) */
    double eye_height_db;        /**< Eye height as ratio: 20*log10(1_amp/0_amp) */

    /* ── Horizontal metrics ── */
    double eye_width_ps;         /**< Horizontal eye opening (ps) */
    double eye_width_ui;         /**< Horizontal eye opening (fraction of UI) */
    double crossing_percent;     /**< Crossing point as percentage of amplitude */
    double crossing_time_ps;     /**< Absolute crossing time from UI start (ps) */

    /* ── Timing metrics ── */
    double rise_time_ps;         /**< 20%-80% rise time (ps) */
    double fall_time_ps;         /**< 80%-20% fall time (ps) */
    double setup_time_ps;        /**< Estimated setup time at BER threshold (ps) */
    double hold_time_ps;         /**< Estimated hold time at BER threshold (ps) */

    /* ── Quality metrics ── */
    double q_factor;             /**< Q-factor = (μ₁-μ₀)/(σ₁+σ₀) */
    double extinction_ratio_db;  /**< Extinction ratio = 10*log10(P1/P0) (dB) */
    double extinction_ratio_lin; /**< Extinction ratio = P1/P0 (linear) */
    double snr_db;               /**< Signal-to-noise ratio derived from eye (dB) */

    /* ── Closure metrics ── */
    double vertical_closure_pct; /**< How much the eye is vertically closed (%) */
    double horizontal_closure_pct; /**< How much the eye is horizontally closed (%) */

    /* ── Estimated jitter at crossing ── */
    double rms_jitter_at_crossing_ps;   /**< RMS jitter at crossing point (ps) */
    double pp_jitter_at_crossing_ps;    /**< Peak-to-peak jitter at crossing (ps) */
} eye_diagram_result_t;

/**
 * @brief Eye mask polygon vertex.
 *
 * Eye masks are defined as polygons in (time, voltage) space.
 * Standard masks: PCIe, USB, Ethernet, Fibre Channel, etc.
 *
 * Reference: Tektronix "Eye Mask Testing" (2020)
 */
typedef struct {
    double time_ui;    /**< Time coordinate in UI (0 to 1) */
    double voltage_mv; /**< Voltage coordinate in mV */
} eye_mask_vertex_t;

/**
 * @brief Eye mask definition (polygon).
 *
 * An eye mask defines forbidden regions where the eye must NOT intersect.
 * Compliance testing checks whether the eye diagram trace stays outside
 * the mask regions.
 *
 * Reference: PCIe Base Spec 5.0, Section 4.3.4
 */
typedef struct {
    eye_mask_vertex_t vertices[EYE_MASK_MAX_VERTICES];
    int               num_vertices;    /**< Number of vertices in polygon */
    char              standard[32];    /**< Compliance standard name (e.g., "PCIe 3.0") */
    double            bit_rate_gbps;   /**< Associated data rate (Gbps) */
    double            mask_margin_pct; /**< Required margin from mask (%) */
} eye_mask_t;

/**
 * @brief Sample point for eye diagram accumulation.
 *
 * Each sample represents one measured (time, voltage) pair, stamped
 * relative to the recovered clock edge.
 */
typedef struct {
    double time_offset_ps;   /**< Time offset from reference clock edge (ps) */
    double voltage_mv;       /**< Measured voltage (mV) */
    int    bit_value;        /**< Associated bit: 0, 1, or -1 (unknown) */
} eye_sample_t;

/* ─── L2: Eye Diagram Core Operations ───────────────────────────────────── */

/**
 * @brief Initialize eye diagram configuration with default values.
 *
 * Sets standard parameters for a 10 Gbps NRZ signal.
 * Complexity: O(1)
 */
void eye_diagram_config_init(eye_diagram_config_t *config);

/**
 * @brief Initialize the 2D histogram accumulator.
 *
 * Resets all bins to zero and sets up bin edges uniformly.
 * Complexity: O(nx * ny)
 */
void eye_diagram_histogram_init(eye_diagram_histogram_t *hist,
                                 const eye_diagram_config_t *config);

/**
 * @brief Add a single sample to the eye diagram histogram.
 *
 * Increments the bin count at the corresponding (time_offset, voltage) position.
 * Complexity: O(1)
 */
void eye_diagram_histogram_add_sample(eye_diagram_histogram_t *hist,
                                       double time_offset_ui,
                                       double voltage_mv);

/**
 * @brief Compute eye diagram result from waveform samples.
 *
 * Processes raw waveform data to extract all eye diagram metrics.
 * Samples are assumed to be uniformly spaced and contain multiple UI.
 *
 * @param samples      Array of voltage samples
 * @param num_samples  Number of samples
 * @param samples_per_ui Samples per unit interval
 * @param config       Measurement configuration
 * @param result       Output: computed eye diagram metrics
 *
 * Complexity: O(num_samples)
 *
 * Reference: Derickson & Muller (2008), Chap 8 "Eye Diagram Analysis"
 */
void eye_diagram_compute(const double *samples, size_t num_samples,
                          double samples_per_ui,
                          const eye_diagram_config_t *config,
                          eye_diagram_result_t *result);

/**
 * @brief Compute eye diagram result from a 2D histogram.
 *
 * Extracts all metrics from a pre-accumulated histogram.
 * Complexity: O(nx * ny)
 */
void eye_diagram_compute_from_histogram(const eye_diagram_histogram_t *hist,
                                         const eye_diagram_config_t *config,
                                         eye_diagram_result_t *result);

/* ─── L2: Individual Eye Metric Functions ───────────────────────────────── */

/**
 * @brief Compute vertical eye opening (eye height).
 *
 * Eye Height = (μ₁ - 3σ₁) - (μ₀ + 3σ₀)
 * Measures the vertical opening at the center of the eye (0.5 UI)
 * after accounting for 3-sigma noise margins on each level.
 *
 * Complexity: O(N) where N = number of samples at center region
 *
 * @param samples      Array of (time_offset_ui, voltage_mv) pairs
 * @param num_samples  Number of samples
 * @param config       Measurement configuration
 * @return Eye height in mV, or -1.0 if insufficient data
 *
 * Reference: Agilent AN 1550-15, Eq. 4.1
 * Reference: Proakis & Salehi (2008), Section 4.3-2
 */
double eye_diagram_eye_height(const eye_sample_t *samples, size_t num_samples,
                               const eye_diagram_config_t *config);

/**
 * @brief Compute horizontal eye opening (eye width).
 *
 * Measures the time interval where the eye stays open at the
 * 50% crossing level (midpoint between logic '1' and '0').
 *
 * Complexity: O(N)
 *
 * @param samples      Array of (time_offset_ui, voltage_mv) pairs
 * @param num_samples  Number of samples
 * @param config       Measurement configuration
 * @return Eye width in UI fraction (0 to 1)
 *
 * Reference: Derickson & Muller (2008), Section 8.3
 */
double eye_diagram_eye_width(const eye_sample_t *samples, size_t num_samples,
                              const eye_diagram_config_t *config);

/**
 * @brief Compute 20%-80% rise time.
 *
 * Measures transition time from 20% to 80% of the eye amplitude
 * on rising edges. Average of all rising edges in the sample set.
 *
 * Complexity: O(N)
 *
 * @param samples      Array of samples
 * @param num_samples  Number of samples
 * @param amplitude_mv Eye amplitude reference
 * @return Rise time in picoseconds
 *
 * Reference: Sedra & Smith (2020), Section 1.6 "Pulse Parameters"
 */
double eye_diagram_rise_time(const eye_sample_t *samples, size_t num_samples,
                              double bit_period_ps, double amplitude_mv);

/**
 * @brief Compute 80%-20% fall time on falling edges.
 *
 * Complexity: O(N)
 *
 * @return Fall time in picoseconds
 */
double eye_diagram_fall_time(const eye_sample_t *samples, size_t num_samples,
                              double bit_period_ps, double amplitude_mv);

/**
 * @brief Compute crossing point percentage.
 *
 * Crossing point = 100 * (V_cross - V_0) / (V_1 - V_0)
 * Where V_cross is the voltage at which rising and falling edges intersect.
 * Ideal NRZ: 50%. Deviations indicate asymmetry.
 *
 * Complexity: O(N)
 *
 * Reference: Tektronix "Fundamentals of Eye Diagrams" (2020), Section 3.5
 */
double eye_diagram_crossing_percent(const eye_sample_t *samples,
                                     size_t num_samples,
                                     double level_one_mv,
                                     double level_zero_mv);

/**
 * @brief Compute Q-factor from eye diagram statistics.
 *
 * Q = (μ₁ - μ₀) / (σ₁ + σ₀)
 *
 * Where:
 *   μ₁ = mean voltage of logic '1' samples at eye center
 *   μ₀ = mean voltage of logic '0' samples at eye center
 *   σ₁ = standard deviation of logic '1' noise
 *   σ₀ = standard deviation of logic '0' noise
 *
 * Assumes Gaussian noise on each level.
 * Complexity: O(N)
 *
 * Reference: Agrawal (2021), Section 5.2.1 "Q-Factor"
 * Reference: Derickson & Muller (2008), Section 4.2
 */
double eye_diagram_q_factor(const eye_sample_t *samples, size_t num_samples,
                             const eye_diagram_config_t *config);

/**
 * @brief Compute extinction ratio from eye diagram.
 *
 * ER_linear = P1 / P0  (ratio of average optical/electrical power at '1' to '0')
 * ER_dB = 10 * log10(P1 / P0)
 *
 * Complexity: O(N)
 *
 * Reference: Agrawal (2021), Section 4.1.2 "Extinction Ratio"
 */
double eye_diagram_extinction_ratio(const eye_sample_t *samples,
                                     size_t num_samples,
                                     const eye_diagram_config_t *config);

/**
 * @brief Compute SNR from eye diagram.
 *
 * SNR_dB = 10 * log10(eye_height² / (σ₁² + σ₀²))
 *
 * Complexity: O(1) (uses precomputed statistics)
 */
double eye_diagram_snr(const eye_diagram_result_t *result);

/**
 * @brief Test if eye diagram passes a polygon mask.
 *
 * Uses ray-casting (even-odd rule) to determine if any eye trace pixel
 * falls within the mask polygon. The mask defines forbidden regions.
 *
 * Complexity: O(N * V) where N = histogram bins, V = mask vertices
 *
 * @param hist    2D histogram of eye diagram
 * @param mask    Polygon mask definition
 * @param margin_mv Voltage margin to add to mask boundary (mV)
 * @return 1 if eye passes (no violation), 0 if mask violation detected
 *
 * Reference: PCIe Base Spec 5.0, Section 4.3.4 "Eye Mask"
 * Reference: Foley et al. "Computer Graphics: Principles and Practice",
 *            Section 3.7 "Point-in-Polygon Test"
 */
int eye_diagram_mask_test(const eye_diagram_histogram_t *hist,
                           const eye_mask_t *mask,
                           double margin_mv);

/**
 * @brief Create a standard eye mask for common interface standards.
 *
 * @param standard_name  e.g., "PCIe3", "USB3", "10Gbase-KR"
 * @param bit_rate_gbps  Data rate in Gbps
 * @param mask           Output mask definition
 * @return 0 on success, -1 if standard not recognized
 *
 * Supported standards: PCIe3, PCIe4, USB3, USB4, 10Ge, 25Ge, 100Ge
 */
int eye_diagram_mask_create(const char *standard_name,
                             double bit_rate_gbps,
                             eye_mask_t *mask);

/**
 * @brief Compute RMS jitter at eye crossing.
 *
 * Estimates random jitter from the width of the crossing point
 * distribution in the eye diagram histogram.
 *
 * Complexity: O(ny) where ny = vertical bins at crossing
 *
 * @param hist Eye diagram histogram
 * @param config Measurement configuration
 * @return RMS jitter in picoseconds
 *
 * Reference: Tektronix "Jitter Analysis" Application Note (2020)
 */
double eye_diagram_jitter_estimate(const eye_diagram_histogram_t *hist,
                                    const eye_diagram_config_t *config);

/**
 * @brief Compute vertical eye closure percentage.
 *
 * Closure = 100 * (1 - eye_height / eye_amplitude)
 * 0% = perfectly open, 100% = completely closed.
 *
 * Complexity: O(1)
 */
double eye_diagram_vertical_closure(const eye_diagram_result_t *result);

/**
 * @brief Compute horizontal eye closure percentage.
 *
 * Closure = 100 * (1 - eye_width_ui)
 * 0% = full UI width open, 100% = completely closed.
 *
 * Complexity: O(1)
 */
double eye_diagram_horizontal_closure(const eye_diagram_result_t *result);

/**
 * @brief Generate a simple ASCII text report of eye diagram results.
 *
 * Complexity: O(1)
 *
 * @param result  Eye diagram results
 * @param buffer  Output buffer
 * @param buf_size Buffer size in bytes
 * @return Number of characters written (excluding null terminator)
 */
int eye_diagram_report(const eye_diagram_result_t *result,
                        const eye_mask_t *mask,
                        int mask_pass,
                        char *buffer, size_t buf_size);

#ifdef __cplusplus
}
#endif

#endif /* EYE_DIAGRAM_H */

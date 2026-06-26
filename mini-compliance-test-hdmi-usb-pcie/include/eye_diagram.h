/**
 * @file eye_diagram.h
 * @brief Eye diagram construction and analysis for compliance testing
 *
 * Implements eye diagram measurement algorithms used in HDMI, USB, and
 * PCIe physical layer compliance. The eye diagram is the primary tool
 * for assessing signal quality in high-speed serial links.
 *
 * Knowledge Coverage:
 *   L1 Definitions: EyeDiagram, EyeMetrics, EyeMask, EyeOpening
 *   L2 Core Concepts: Eye construction via equivalent-time sampling
 *   L3 Math Structures: 2D histogram, contour finding, bathtub fitting
 *   L5 Algorithms: Eye height/width measurement, mask test, Q-factor
 *
 * Reference: Keysight App Note 5989-5903EN (Eye Diagram Analysis)
 * Course Mapping: Stanford EE359, Berkeley EE105, ETH 227-0436
 */

#ifndef EYE_DIAGRAM_H
#define EYE_DIAGRAM_H

#include "compliance_test.h"
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — Eye diagram data structures
 * ========================================================================== */

/** Eye diagram grid dimensions */
#define EYE_GRID_TIME_BINS      1024
#define EYE_GRID_VOLT_BINS      512
/** Maximum number of mask polygons per eye */
#define EYE_MAX_MASK_POLYGONS   8
/** Default number of UI to overlay for eye construction */
#define EYE_DEFAULT_OVERLAY_UI  2000000

/**
 * @brief Eye mask polygon vertex.
 *
 * An eye mask defines a forbidden region in the eye diagram.
 * The device passes compliance if no waveform samples fall within
 * the mask region at the center of the eye.
 *
 * HDMI 2.1 CTS §6.2.3 defines the TMDS eye mask.
 * PCIe Base Spec §8.3.2 defines the Rx eye mask.
 * USB 3.2 §6.8.3 defines the SuperSpeed eye mask.
 */
typedef struct {
    double time_ui;    /* Time coordinate in unit intervals (0..1) */
    double voltage;    /* Voltage coordinate in volts              */
} EyeMaskVertex;

/**
 * @brief Eye mask polygon for compliance limit checking.
 */
typedef struct {
    EyeMaskVertex vertices[COMPLIANCE_MAX_MASK_VERTICES];
    uint32_t      vertex_count;     /* Number of vertices             */
    bool          is_forbidden;     /* true = forbidden region        */
    char          name[64];         /* Mask identifier                */
} EyeMaskPolygon;

/**
 * @brief Complete eye diagram with 2D histogram.
 *
 * The eye diagram is constructed by overlaying many unit intervals (UI)
 * of the received waveform. This produces a 2-dimensional histogram
 * (time vs. voltage) that reveals signal quality characteristics:
 * vertical eye opening (noise margin), horizontal eye opening
 * (timing margin), and the shape of transitions.
 */
typedef struct {
    /* Grid dimensions and data */
    uint32_t time_bins;          /* Horizontal resolution              */
    uint32_t volt_bins;          /* Vertical resolution                */
    double   time_min;           /* Start time in UI (-0.5 typical)   */
    double   time_max;           /* End time in UI (0.5 typical)      */
    double   volt_min;           /* Minimum voltage (V)               */
    double   volt_max;           /* Maximum voltage (V)               */
    uint32_t *histogram;         /* 2D histogram [tbin + vbin*tbins]  */
    uint64_t total_hits;         /* Total number of samples accumulated */

    /* Acquisition parameters */
    double   bit_rate;           /* Data rate (bps)                    */
    double   ui_period;          /* Unit interval period (s)           */
    uint64_t ui_count;           /* Number of UI overlaid              */
    bool     is_differential;    /* True for differential signaling    */

    /* Cached eye metrics */
    bool     metrics_valid;      /* Set when metrics computed          */
} EyeDiagram;

/**
 * @brief Computed eye diagram metrics.
 *
 * These metrics characterize the signal quality and are compared
 * against compliance limits defined by each standard.
 *
 * Eye Height: The vertical opening at the center of the eye,
 *             measuring noise margin. Reduced by ISI and crosstalk.
 * Eye Width:  The horizontal opening at the center, measuring
 *             timing margin. Reduced by jitter.
 * Q-Factor:   Eye height / (2 * σ_noise), the signal-to-noise
 *             ratio in the voltage domain.
 *
 * Reference: Maxim Integrated App Note 5091
 */
typedef struct {
    /* Core eye metrics */
    double  eye_height_V;        /* Vertical opening at optimal sample point (V) */
    double  eye_width_UI;        /* Horizontal opening at optimal slice level (UI) */
    double  eye_height_at_zero;  /* Eye height at time = 0 UI center              */
    double  eye_width_at_zero;   /* Eye width at voltage = 0 center               */
    double  optimal_sample_time; /* Time offset for maximum eye height (UI)       */
    double  optimal_slice_level; /* Voltage level for maximum eye width (V)       */

    /* Level metrics */
    double  level_one_mean;      /* Mean voltage of logic '1'                    */
    double  level_one_rms;       /* RMS noise of logic '1'                       */
    double  level_zero_mean;     /* Mean voltage of logic '0'                    */
    double  level_zero_rms;      /* RMS noise of logic '0'                       */
    double  amplitude;           /* Mean peak-to-peak amplitude (V)               */

    /* Quality metrics */
    double  q_factor;            /* Signal quality factor: (μ1-μ0)/(σ1+σ0)       */
    double  extinction_ratio;    /* μ1/μ0 ratio (linear)                          */
    double  crossing_percentage; /* Crossing point as % of amplitude              */
    double  rise_time_20_80;     /* 20%-80% rise time (s)                         */
    double  fall_time_20_80;     /* 20%-80% fall time (s)                         */
    double  rms_noise;           /* Aggregate RMS noise at sampling point         */

    /* Mask results */
    int     mask_polygons_tested;/* Number of mask polygons checked               */
    int     mask_polygons_passed;/* Number of mask polygons passed                */
    int     mask_hits;           /* Total number of mask violation samples        */
    bool    mask_pass;           /* All masks passed (no hits)                     */
} EyeMetrics;

/* ==========================================================================
 * Core API — Eye diagram construction and analysis
 * ========================================================================== */

/**
 * @brief Initialize an eye diagram structure.
 *
 * Allocates the 2D histogram and sets acquisition parameters.
 *
 * @param eye           Pointer to EyeDiagram to initialize
 * @param bit_rate      Data rate in bits per second
 * @param time_bins     Horizontal grid resolution (typically 512-2048)
 * @param volt_bins     Vertical grid resolution (typically 256-1024)
 * @param volt_min      Expected minimum voltage
 * @param volt_max      Expected maximum voltage
 * @param is_differential  True for differential signals
 * @return              0 on success, non-zero on error
 *
 * Complexity: O(tbins * vbins) for histogram allocation/zeroing
 */
int eye_diagram_init(
    EyeDiagram *eye,
    double bit_rate,
    uint32_t time_bins,
    uint32_t volt_bins,
    double volt_min,
    double volt_max,
    bool is_differential);

/**
 * @brief Free resources allocated by eye_diagram_init().
 *
 * @param eye  EyeDiagram to free
 *
 * Complexity: O(1)
 */
void eye_diagram_free(EyeDiagram *eye);

/**
 * @brief Add a single waveform sample to the eye diagram histogram.
 *
 * The sample's time is wrapped into [time_min, time_max] modulo UI,
 * and the voltage is binned into the histogram. This implements
 * equivalent-time sampling reconstruction.
 *
 * @param eye    Target eye diagram
 * @param time   Sample time offset from reference edge (s)
 * @param voltage  Sample voltage (V)
 *
 * Complexity: O(1)
 *
 * Algorithm: Equivalent-time overlay
 *   t_wrap = fmod(time / ui_period + 0.5, 1.0) - 0.5  // wrap to [-0.5, 0.5)
 *   bin_t = (t_wrap - time_min) / (time_max - time_min) * time_bins
 *   bin_v = (voltage - volt_min) / (volt_max - volt_min) * volt_bins
 */
void eye_diagram_add_sample(
    EyeDiagram *eye,
    double time,
    double voltage);

/**
 * @brief Add multiple waveform samples from an array.
 *
 * @param eye      Target eye diagram
 * @param samples  Array of waveform samples
 * @param count    Number of samples
 *
 * Complexity: O(count)
 */
void eye_diagram_add_samples(
    EyeDiagram *eye,
    const WaveformSample *samples,
    size_t count);

/**
 * @brief Build eye diagram from edge timing data.
 *
 * Given an array of edge times and a complete waveform record,
 * reconstruct the eye diagram by slicing the waveform into
 * unit-interval segments and overlaying them.
 *
 * @param eye            Target eye diagram
 * @param waveform       Full waveform voltage array
 * @param waveform_len   Length of waveform array
 * @param sample_period  Time between waveform samples (s)
 * @param edges          Array of detected edge crossing times
 * @param edge_count     Number of detected edges
 *
 * @return 0 on success, non-zero on error
 *
 * Complexity: O(waveform_len * edge_count / oversampling)
 *
 * Algorithm: This implements the standard "infinite persistence"
 * eye diagram as used in oscilloscopes (Tektronix DPO, Keysight
 * Infiniium). Each detected edge defines a reference point; the
 * waveform is then sliced at integer UI offsets from the reference
 * and accumulated into the histogram.
 */
int eye_diagram_build_from_waveform(
    EyeDiagram *eye,
    const double *waveform,
    size_t waveform_len,
    double sample_period,
    const double *edges,
    size_t edge_count);

/**
 * @brief Compute all eye metrics from the accumulated histogram.
 *
 * This calculates eye height, width, Q-factor, levels, rise/fall
 * times, and crossing percentage.
 *
 * @param eye     Eye diagram with accumulated histogram
 * @param metrics Pointer to EyeMetrics struct to populate
 * @return        0 on success, non-zero if insufficient data
 *
 * Complexity: O(time_bins * volt_bins)
 *
 * Algorithm Overview:
 *   1. Compute level_one_mean / level_zero_mean from histogram
 *      projections away from transitions (center region)
 *   2. Compute vertical slices to find minimum opening = eye height
 *   3. Compute horizontal slices to find minimum opening = eye width
 *   4. Rise/fall time from 20%-80% crossings of averaged transition
 *   5. Q-factor = (μ1-μ0) / (σ1+σ0) per Personick (BSTJ 1973)
 */
int eye_diagram_compute_metrics(
    const EyeDiagram *eye,
    EyeMetrics *metrics);

/**
 * @brief Apply an eye mask and check for violations.
 *
 * Tests whether any histogram samples fall within the forbidden
 * region defined by the eye mask polygon. The mask is checked
 * against the raw histogram to count violations.
 *
 * @param eye    Eye diagram with histogram data
 * @param mask   Mask polygon definition
 * @param hit_count  Output: number of histogram hits inside mask
 * @return       0 if no violations, non-zero if violations found
 *
 * Complexity: O(time_bins * volt_bins) worst case;
 *             uses bounding box optimization for typical case.
 *
 * Algorithm: Point-in-polygon test (ray casting) for each
 * histogram bin center. Forbidden region hits are counted.
 */
int eye_diagram_check_mask(
    const EyeDiagram *eye,
    const EyeMaskPolygon *mask,
    int *hit_count);

/**
 * @brief Extract vertical eye slice (histogram at a fixed time offset).
 *
 * Returns the voltage distribution at a specific horizontal position.
 * This is useful for computing Q-factor at the optimal sampling point.
 *
 * @param eye       Eye diagram
 * @param time_ui   Time offset in UI (-0.5 to 0.5)
 * @param slice     Output array for voltage histogram slice
 * @param slice_len Length of slice array (= volt_bins)
 * @return          0 on success
 *
 * Complexity: O(volt_bins)
 */
int eye_diagram_vertical_slice(
    const EyeDiagram *eye,
    double time_ui,
    uint32_t *slice,
    size_t slice_len);

/**
 * @brief Extract horizontal eye slice (histogram at a fixed voltage).
 *
 * Returns the time distribution at a specific vertical level.
 * This is the basis for bathtub curve construction.
 *
 * @param eye         Eye diagram
 * @param voltage     Voltage level (V)
 * @param slice       Output array for time histogram slice
 * @param slice_len   Length of slice array (= time_bins)
 * @return            0 on success
 *
 * Complexity: O(time_bins)
 */
int eye_diagram_horizontal_slice(
    const EyeDiagram *eye,
    double voltage,
    uint32_t *slice,
    size_t slice_len);

/**
 * @brief Compute the bathtub curve from the eye diagram.
 *
 * The bathtub curve shows BER vs. sampling time offset. It is
 * constructed by integrating the horizontal histogram at the
 * optimal decision threshold.
 *
 * @param eye     Eye diagram
 * @param points  Output array of bathtub curve points
 * @param max_points  Maximum number of points to output
 * @return        Number of points written
 *
 * Complexity: O(time_bins * volt_bins)
 */
int eye_diagram_to_bathtub(
    const EyeDiagram *eye,
    BathtubPoint *points,
    size_t max_points);

#ifdef __cplusplus
}
#endif

#endif /* EYE_DIAGRAM_H */

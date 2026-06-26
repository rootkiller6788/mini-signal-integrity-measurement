/**
 * @file    jitter_analysis.h
 * @brief   Jitter Measurement and Analysis — Data Structures and API
 *
 * Comprehensive jitter measurement framework covering:
 *   - Time Interval Error (TIE), Period Jitter, Cycle-to-Cycle Jitter
 *   - Random Jitter (RJ), Deterministic Jitter (DJ): PJ, DDJ, BUJ
 *   - Dual-Dirac model for total jitter extrapolation
 *   - Jitter histogram analysis and Gaussian tail fitting
 *
 * Reference textbooks:
 *   - Li, M. "Jitter, Noise, and Signal Integrity at High-Speed" (2008) — core reference
 *   - Agilent Application Note 1449-1: "Jitter Analysis Techniques"
 *   - Tektronix "Understanding and Characterizing Timing Jitter" (2012)
 *   - Fibre Channel MJSQ (Methodologies for Jitter and Signal Quality)
 *   - PCI Express Base Specification 5.0, Section 4.3
 *
 * Jitter Classification:
 *   Total Jitter (TJ)
 *   ├── Random Jitter (RJ) — unbounded, Gaussian distribution
 *   └── Deterministic Jitter (DJ) — bounded
 *       ├── Periodic Jitter (PJ) — sinusoidal modulation
 *       ├── Data-Dependent Jitter (DDJ) — ISI, duty cycle distortion
 *       └── Bounded Uncorrelated Jitter (BUJ) — crosstalk, other bounded sources
 *
 * @course  Stanford EE359, MIT 6.450, Berkeley EE123, ETH 227-0436
 * @level   L1 Definitions, L2 Core Concepts, L3 Mathematical Structures
 */

#ifndef JITTER_ANALYSIS_H
#define JITTER_ANALYSIS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Constants ─────────────────────────────────────────────────────────── */

/** Maximum number of TIE samples for analysis */
#define JITTER_MAX_SAMPLES      1000000

/** Maximum number of jitter histogram bins */
#define JITTER_HISTOGRAM_BINS   1024

/** Default BER level for TJ specification (10^-12 for high-speed serial) */
#define JITTER_DEFAULT_BER      1e-12

/** Maximum cycles for N-cycle jitter */
#define JITTER_MAX_N_CYCLE      1000000

/* ─── L1: Core Jitter Type Definitions ──────────────────────────────────── */

/**
 * @brief Jitter type classification per FC-MJSQ standard.
 *
 * Reference: Fibre Channel MJSQ Rev 10.0, Table 2.1
 * Reference: Li (2008), Chap 2 "Jitter Classification"
 */
typedef enum {
    JITTER_TYPE_TOTAL,            /**< TJ = RJ + DJ (total jitter) */
    JITTER_TYPE_RANDOM,           /**< RJ — Gaussian unbounded jitter */
    JITTER_TYPE_DETERMINISTIC,    /**< DJ — bounded jitter */
    JITTER_TYPE_PERIODIC,         /**< PJ — sinusoidal jitter */
    JITTER_TYPE_DATA_DEPENDENT,   /**< DDJ — ISI + duty cycle distortion */
    JITTER_TYPE_BOUNDED_UNCORR,   /**< BUJ — crosstalk, bounded but uncorrelated */
    JITTER_TYPE_SINUSOIDAL,       /**< Sinusoidal jitter (specific case of PJ) */
    JITTER_TYPE_DUTY_CYCLE,       /**< DCD — duty cycle distortion */
    JITTER_TYPE_INTERSYMBOL,      /**< ISI — inter-symbol interference jitter */
} jitter_type_t;

/**
 * @brief Jitter measurement domain.
 *
 * Reference: Li (2008), Section 3.1 "Jitter Measurement Basics"
 */
typedef enum {
    JITTER_DOMAIN_TIME,           /**< Time domain (TIE histogram, bathtub) */
    JITTER_DOMAIN_FREQUENCY,      /**< Frequency domain (phase noise spectrum) */
    JITTER_DOMAIN_STATISTICAL,    /**< Statistical (PDF, CDF, bathtub extrapolation) */
} jitter_domain_t;

/**
 * @brief Edge identification for TIE computation.
 *
 * Reference: Agilent AN 1449-1, Section 2 "Edge Detection"
 */
typedef enum {
    JITTER_EDGE_RISING,           /**< Rising edge crossing threshold */
    JITTER_EDGE_FALLING,          /**< Falling edge crossing threshold */
    JITTER_EDGE_BOTH,             /**< Both edges (for full-rate clock) */
} jitter_edge_t;

/**
 * @brief Single Time Interval Error (TIE) measurement.
 *
 * TIE(n) = t_measured(n) - t_ideal(n)
 *
 * Where t_ideal(n) = n * UI for an ideal clock.
 * This is the fundamental jitter measurement — the deviation of
 * each edge from its ideal position.
 *
 * Reference: Li (2008), Section 3.2 "Time Interval Error"
 * Reference: ITU-T G.810 "Definitions of timing jitter"
 */
typedef struct {
    double   tie_value_ps;    /**< TIE value in picoseconds */
    double   ideal_time_ps;   /**< Ideal edge time (ps) */
    double   measured_time_ps;/**< Actual measured edge time (ps) */
    uint64_t edge_index;      /**< Sequential edge number */
    int      is_rising;       /**< 1 = rising edge, 0 = falling edge */
} jitter_tie_t;

/**
 * @brief Jitter histogram.
 *
 * Statistical representation of jitter measurements, showing
 * how frequently each jitter magnitude occurs.
 *
 * Reference: Li (2008), Section 5.1 "Jitter Histogram"
 */
typedef struct {
    uint64_t bins[JITTER_HISTOGRAM_BINS];
    double   bin_edges[JITTER_HISTOGRAM_BINS + 1]; /**< Bin boundaries in ps */
    double   min_ps;         /**< Minimum bin edge (ps) */
    double   max_ps;         /**< Maximum bin edge (ps) */
    double   bin_width_ps;   /**< Width of each bin (ps) */
    int      num_bins;       /**< Number of active bins */
    uint64_t total_counts;   /**< Total samples in histogram */
} jitter_histogram_t;

/**
 * @brief Jitter statistics summary.
 *
 * Reference: Li (2008), Section 3.4 "Jitter Statistics"
 * Reference: Agilent AN 1449-1, Section 3 "Jitter Measurements"
 */
typedef struct {
    /* Basic statistics */
    double   rms_ps;              /**< RMS (1-sigma) jitter in picoseconds */
    double   peak_to_peak_ps;     /**< Peak-to-peak jitter (ps) */
    double   mean_ps;             /**< Mean jitter value (ps) */
    double   median_ps;           /**< Median jitter value (ps) */
    double   std_dev_ps;          /**< Standard deviation (ps) */
    uint64_t num_edges;           /**< Number of edges measured */

    /* Jitter types */
    double   rms_tie_ps;          /**< RMS Time Interval Error (ps) */
    double   pp_tie_ps;           /**< Peak-to-peak TIE (ps) */
    double   rms_period_ps;       /**< RMS period jitter (ps) */
    double   pp_period_ps;        /**< Peak-to-peak period jitter (ps) */
    double   rms_cycle_cycle_ps;  /**< RMS cycle-to-cycle jitter (ps) */
    double   pp_cycle_cycle_ps;   /**< Peak-to-peak cycle-to-cycle jitter (ps) */

    /* N-cycle jitter (for N specified externally) */
    double   n_cycle_jitter_ps;   /**< N-cycle accumulated jitter (ps) */

    /* Long-term jitter */
    double   long_term_rms_ps;    /**< Long-term (accumulated) RMS jitter (ps) */

    /* Histogram-based statistics */
    double   histogram_mode_ps;   /**< Most frequent jitter value (ps) */
    double   histogram_skew;      /**< Histogram skewness */
    double   histogram_kurtosis;  /**< Histogram kurtosis (Gaussian=3) */
} jitter_stats_t;

/**
 * @brief Dual-Dirac model parameters.
 *
 * The Dual-Dirac model decomposes jitter into:
 *   - RJ (Random Jitter): assumed Gaussian with standard deviation σ
 *   - DJ (Deterministic Jitter): modeled as two Dirac delta functions
 *     separated by DJ(δδ), which provides a self-consistent
 *     peak-to-peak estimate.
 *
 * The total jitter PDF is the convolution:
 *   PDF_TJ(t) = PDF_RJ(t) ⊗ [0.5·δ(t - DJ_pp/2) + 0.5·δ(t + DJ_pp/2)]
 *
 * TJ(BER) = 2 · Q_BER · σ_RJ + DJ_δδ
 *
 * Where Q_BER = √2 · erfcinv(2·BER)
 *
 * Reference: Li (2008), Section 4.4 "The Dual-Dirac Model"
 * Reference: Fibre Channel MJSQ Rev 10.0, Section 4.2
 * Reference: Tektronix "Dual-Dirac Jitter Model" White Paper (2010)
 */
typedef struct {
    double   sigma_rj_ps;         /**< RJ standard deviation (ps) */
    double   dj_delta_delta_ps;   /**< DJ(δδ) peak-to-peak estimate (ps) */
    double   tj_at_ber_12_ps;     /**< TJ at BER = 1e-12 (ps) */
    double   tj_at_ber_15_ps;     /**< TJ at BER = 1e-15 (ps) */
    double   rj_fraction;         /**< RJ / TJ ratio (0 to 1) */
    double   dj_fraction;         /**< DJ / TJ ratio (0 to 1) */
    int      model_valid;         /**< 1 if model fit is valid */
    double   fit_quality;         /**< R² of model fit (0 to 1) */
} jitter_dual_dirac_t;

/**
 * @brief Complete jitter decomposition result.
 *
 * TJ = RJ + DJ
 * DJ = PJ + DDJ + BUJ
 *
 * Reference: Li (2008), Section 4.1 "Jitter Separation"
 * Reference: FC-MJSQ Rev 10.0, Section 5
 */
typedef struct {
    /* Total jitter */
    double   tj_rms_ps;           /**< Total RMS jitter (ps) */
    double   tj_pp_at_ber12_ps;   /**< Total jitter at BER=1e-12 (ps) */

    /* Random jitter */
    double   rj_rms_ps;           /**< RMS random jitter (ps) */
    double   rj_sigma_ps;         /**< RJ sigma (same as rms for zero-mean) (ps) */

    /* Deterministic jitter */
    double   dj_pp_ps;            /**< Deterministic jitter peak-to-peak (ps) */

    /* DJ sub-components */
    double   pj_rms_ps;           /**< Periodic jitter RMS (ps) */
    double   pj_pp_ps;            /**< Periodic jitter peak-to-peak (ps) */
    double   pj_frequency_hz;     /**< Dominant PJ frequency (Hz) */
    double   ddj_pp_ps;           /**< Data-dependent jitter peak-to-peak (ps) */
    double   buj_pp_ps;           /**< Bounded uncorrelated jitter peak-to-peak (ps) */
    double   dcd_pp_ps;           /**< Duty cycle distortion (ps) */

    /* Quality metrics */
    double   rj_dj_ratio;         /**< RJ/DJ ratio */
    int      decomposition_valid; /**< 1 if decomposition is self-consistent */
    char     method[32];          /**< Method used: "dual-dirac", "spectral", "tail-fit" */
} jitter_decomposition_t;

/* ─── L2: TIE and Edge Measurement ──────────────────────────────────────── */

/**
 * @brief Compute Time Interval Error (TIE) sequence from edge time measurements.
 *
 * TIE(n) = t_edge(n) - n * UI
 *
 * This is the fundamental jitter measurement. All other jitter metrics
 * derive from the TIE sequence.
 *
 * Complexity: O(N)
 *
 * @param edge_times_ps  Measured edge times in picoseconds (must be N+1 elements for N cycles)
 * @param num_edges      Number of edges (length of edge_times_ps)
 * @param ui_ps          Unit interval in picoseconds
 * @param tie_out        Output TIE array (caller-allocated, num_edges elements)
 * @return Number of TIE samples computed, or -1 on error
 *
 * Reference: Li (2008), Section 3.2 "Time Interval Error"
 * Reference: ITU-T G.810, Section 3.1 "Definitions"
 */
int jitter_tie_compute(const double *edge_times_ps, size_t num_edges,
                        double ui_ps, jitter_tie_t *tie_out);

/**
 * @brief Extract edges from a waveform by detecting threshold crossings.
 *
 * Uses linear interpolation between samples to find the exact crossing time.
 *
 * Complexity: O(N) where N = waveform length
 *
 * @param waveform        Array of voltage samples
 * @param num_samples     Number of samples
 * @param sample_period_ps Sample period (ps)
 * @param threshold_mv    Crossing threshold (mV) — typically 0 mV for differential
 * @param edge_type       Rising, falling, or both edges
 * @param edge_times_ps   Output: detected edge times (caller-allocated)
 * @param max_edges       Maximum number of edges to detect
 * @return Number of edges detected, or -1 on error
 *
 * Reference: Agilent AN 1449-1, Section 2.2 "Threshold Crossing Detection"
 */
int jitter_detect_edges(const double *waveform, size_t num_samples,
                         double sample_period_ps, double threshold_mv,
                         jitter_edge_t edge_type,
                         double *edge_times_ps, size_t max_edges);

/* ─── L2: Jitter Statistics ─────────────────────────────────────────────── */

/**
 * @brief Compute complete jitter statistics from TIE sequence.
 *
 * Computes RMS, peak-to-peak, mean, median, standard deviation.
 * Complexity: O(N log N) for sort (median), O(N) for rest
 *
 * Reference: Li (2008), Section 3.4 "Basic Jitter Statistics"
 */
void jitter_stats_compute(const jitter_tie_t *tie, size_t num_tie,
                           jitter_stats_t *stats);

/**
 * @brief Compute period jitter from TIE sequence.
 *
 * Period Jitter = TIE(n+1) - TIE(n)
 * Measures variation in individual clock periods.
 *
 * Complexity: O(N)
 *
 * @param tie         TIE array
 * @param num_tie     Number of TIE samples
 * @param period_jitter_ps Output: period jitter values (caller-allocated, num_tie-1 elements)
 * @return Number of period jitter samples computed
 *
 * Reference: Li (2008), Section 3.3.1 "Period Jitter"
 */
int jitter_period_compute(const jitter_tie_t *tie, size_t num_tie,
                           double *period_jitter_ps);

/**
 * @brief Compute cycle-to-cycle jitter.
 *
 * Cycle-to-Cycle Jitter = Period(n+1) - Period(n)
 * = TIE(n+2) - 2·TIE(n+1) + TIE(n)
 *
 * Measures the difference between consecutive clock periods.
 * Important for PLL stability analysis.
 *
 * Complexity: O(N)
 *
 * @param tie         TIE array
 * @param num_tie     Number of TIE samples
 * @param cc_jitter_ps Output: cycle-to-cycle jitter (caller-allocated)
 * @return Number of CC jitter samples computed
 *
 * Reference: Li (2008), Section 3.3.2 "Cycle-to-Cycle Jitter"
 */
int jitter_cycle_to_cycle_compute(const jitter_tie_t *tie, size_t num_tie,
                                   double *cc_jitter_ps);

/**
 * @brief Compute N-cycle accumulated jitter.
 *
 * N-Cycle Jitter = TIE(n+N) - TIE(n)
 *
 * Measures jitter accumulation over N clock cycles.
 * For RJ with no correlation, N-cycle RJ = √N · cycle_RJ.
 *
 * Complexity: O(N·M) where M = num_tie - N
 *
 * Reference: Li (2008), Section 3.3.3 "N-Cycle Jitter"
 */
double jitter_n_cycle_compute(const jitter_tie_t *tie, size_t num_tie,
                               int n_cycles);

/**
 * @brief Compute phase jitter (integrated phase noise) from TIE.
 *
 * Phase jitter in radians: φ_rms = 2π · TIE_rms / UI
 *
 * Complexity: O(1) — uses precomputed TIE RMS
 *
 * Reference: Agilent AN 1449-1, Section 6 "Phase Noise and Jitter"
 */
double jitter_phase_rms_rad(const jitter_stats_t *stats, double ui_ps);

/* ─── L5: Jitter Histogram and PDF Analysis ─────────────────────────────── */

/**
 * @brief Build a jitter histogram from TIE array.
 *
 * Complexity: O(N)
 *
 * Reference: Li (2008), Section 5.1 "Jitter Histogram Construction"
 */
void jitter_histogram_build(const jitter_tie_t *tie, size_t num_tie,
                             jitter_histogram_t *hist);

/**
 * @brief Compute Gaussian PDF value at point x.
 *
 * PDF(x) = (1 / (σ√(2π))) · exp(-(x-μ)² / (2σ²))
 *
 * Complexity: O(1)
 */
double jitter_pdf_gaussian(double x, double mean_ps, double sigma_ps);

/**
 * @brief Fit a Gaussian distribution to jitter histogram tails.
 *
 * For RJ estimation: fit a Gaussian to the outer bins of the histogram
 * where deterministic jitter contribution is minimal.
 *
 * Complexity: O(num_bins)
 *
 * @param hist      Jitter histogram
 * @param tail_fraction Fraction of tail bins to use for fit (e.g., 0.1 for 10%)
 * @param mean_out  Output: fitted mean (ps)
 * @param sigma_out Output: fitted sigma (RJ estimate) (ps)
 * @return 0 on success, -1 if insufficient tail data
 *
 * Reference: Li (2008), Section 5.2 "Gaussian Tail Fitting"
 */
int jitter_histogram_gaussian_fit(const jitter_histogram_t *hist,
                                   double tail_fraction,
                                   double *mean_out, double *sigma_out);

/* ─── L5: Dual-Dirac Jitter Separation ──────────────────────────────────── */

/**
 * @brief Estimate RJ sigma using the Dual-Dirac model.
 *
 * Uses the jitter histogram tails to estimate the Gaussian sigma
 * of random jitter. The Dual-Dirac model assumes that DJ can be
 * modeled as two delta functions at ±DJ_δδ/2.
 *
 * Algorithm:
 *   1. Fit Gaussian to left tail of histogram → σ_L
 *   2. Fit Gaussian to right tail of histogram → σ_R
 *   3. σ_RJ = (σ_L + σ_R) / 2
 *
 * Complexity: O(num_bins)
 *
 * @param hist        Jitter histogram
 * @param sigma_rj_ps Output: RJ sigma estimate (ps)
 * @return 0 on success, -1 on failure
 *
 * Reference: Li (2008), Section 5.3 "The Dual-Dirac Model in Practice"
 * Reference: FC-MJSQ Rev 10.0, Annex B "RJ Estimation"
 */
int jitter_rj_sigma_estimate(const jitter_histogram_t *hist,
                              double *sigma_rj_ps);

/**
 * @brief Estimate DJ peak-to-peak using Dual-Dirac model.
 *
 * DJ_δδ = μ_histogram_right - μ_histogram_left
 * Or equivalently: difference between the means of the two
 * Gaussian-fitted distributions.
 *
 * Complexity: O(num_bins)
 *
 * @param hist    Jitter histogram
 * @param dj_pp_ps Output: DJ(δδ) estimate (ps)
 * @return 0 on success, -1 on failure
 *
 * Reference: Li (2008), Section 5.4 "DJ Estimation"
 */
int jitter_dj_pp_estimate(const jitter_histogram_t *hist, double *dj_pp_ps);

/**
 * @brief Compute Total Jitter at a specified BER level.
 *
 * TJ(BER) = 2 · Q_BER · σ_RJ + DJ_δδ
 *
 * Where Q_BER = √2 · erfcinv(2·BER)
 *
 * This is the industry-standard Dual-Dirac formula used in all
 * high-speed serial standards (PCIe, USB, Ethernet, Fibre Channel).
 *
 * Complexity: O(1)
 *
 * @param sigma_rj_ps  Random jitter sigma (ps)
 * @param dj_pp_ps     Deterministic jitter peak-to-peak (ps)
 * @param ber          Target BER (e.g., 1e-12)
 * @return TJ at specified BER in picoseconds
 *
 * Reference: Li (2008), Section 4.4 "Dual-Dirac TJ Formula"
 * Reference: FC-MJSQ Rev 10.0, Section 4.2.3 "TJ(BER) Calculation"
 */
double jitter_tj_at_ber(double sigma_rj_ps, double dj_pp_ps, double ber);

/**
 * @brief Perform full jitter decomposition: TJ → RJ + DJ.
 *
 * Complexity: O(num_bins)
 *
 * @param tie       TIE array
 * @param num_tie   Number of TIE samples
 * @param ber       Target BER for TJ calculation
 * @param result    Output: decomposition result
 * @return 0 on success, -1 on failure
 *
 * Reference: Li (2008), Section 4 "Jitter Separation"
 */
int jitter_decompose(const jitter_tie_t *tie, size_t num_tie,
                      double ber, jitter_decomposition_t *result);

/**
 * @brief Verify self-consistency of jitter decomposition.
 *
 * Checks: TJ ≈ RJ + DJ (within tolerance)
 *         RJ fraction + DJ fraction ≈ 1.0
 *         DJ ≥ sum of sub-components
 *
 * Complexity: O(1)
 *
 * @param result Decomposition to verify
 * @return 1 if self-consistent, 0 if inconsistent
 */
int jitter_verify_decomposition(const jitter_decomposition_t *result);

/**
 * @brief Generate a readable jitter analysis report.
 *
 * Complexity: O(1)
 *
 * @return Number of characters written
 */
int jitter_report(const jitter_decomposition_t *decomp,
                   const jitter_stats_t *stats,
                   char *buffer, size_t buf_size);

#ifdef __cplusplus
}
#endif

#endif /* JITTER_ANALYSIS_H */

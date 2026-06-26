/**
 * @file    ber_test.h
 * @brief   Bit Error Rate Measurement — Data Structures and API
 *
 * BER (Bit Error Rate) is the most fundamental digital communication quality metric:
 *   BER = N_errors / N_total_bits
 *
 * This module covers:
 *   - BER measurement with confidence intervals
 *   - Q-factor ↔ BER conversion: BER = 0.5·erfc(Q/√2)
 *   - Bathtub curve construction and extrapolation
 *   - BER contour generation
 *   - Required sample sizes for statistical confidence
 *
 * Key theorem (L4):
 *   BER = 0.5 · erfc(Q / √2)   ← Gaussian noise channel model
 *   Q   = √2 · erfcinv(2·BER)  ← Inverse relationship
 *
 * Reference:
 *   - Proakis & Salehi "Digital Communications" (2008), Chap 4
 *   - Agilent AN 1399: "BER Measurement with Confidence"
 *   - Derickson & Muller "Digital Communications Test and Measurement" (2008)
 *   - FC-MJSQ Rev 10.0, Section 3
 *
 * @course  Stanford EE359, MIT 6.450, ETH 227-0436
 * @level   L1 Definitions, L4 Fundamental Laws, L5 Algorithms
 */

#ifndef BER_TEST_H
#define BER_TEST_H

#include <stddef.h>
#include <stdint.h>
#include "eye_diagram.h"
#include "jitter_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── L1: Core BER Data Structures ──────────────────────────────────────── */

/**
 * @brief BER measurement configuration.
 *
 * Specifies the parameters for a BER measurement campaign.
 *
 * Reference: Agilent AN 1399, Section 2 "BER Test Setup"
 */
typedef struct {
    double   target_ber;         /**< Target BER for pass/fail (e.g., 1e-12) */
    double   confidence_level;   /**< Required confidence (e.g., 0.95 for 95%) */
    double   data_rate_gbps;     /**< Data rate in Gbps */
    int      max_bits;           /**< Maximum bits to test (0 = unlimited) */
    int      pattern_length;     /**< PRBS pattern length (7, 9, 11, 15, 23, 31) */
    int      error_threshold;    /**< Stop if errors exceed threshold (0 = unlimited) */
    double   time_limit_sec;     /**< Maximum test duration in seconds (0 = unlimited) */
    int      use_burst_mode;     /**< 1 = burst errors counted separately */
} ber_config_t;

/**
 * @brief BER measurement result.
 *
 * Contains both the raw BER measurement and statistical confidence
 * bounds.
 *
 * Reference: Agilent AN 1399, Section 3 "BER Results"
 */
typedef struct {
    double   ber_measured;       /**< Measured BER = errors / bits */
    uint64_t total_bits;         /**< Total number of bits tested */
    uint64_t error_count;        /**< Number of bit errors detected */
    double   ber_lower;          /**< Lower confidence bound */
    double   ber_upper;          /**< Upper confidence bound */
    double   confidence;         /**< Actual confidence level achieved */
    double   q_measured;         /**< Measured Q-factor = √2·erfcinv(2·BER) */
    double   snr_required_db;    /**< Required SNR for target BER (dB) */
    int      is_errored_second;  /**< 1 if any error in the last second */
    double   error_free_seconds; /**< Number of error-free seconds */
    double   measurement_time_sec; /**< Total measurement time (sec) */
} ber_result_t;

/**
 * @brief Bathtub curve data.
 *
 * The bathtub curve shows BER vs sampling time offset within a UI.
 * It reveals timing margin: the horizontal eye opening at any BER.
 *
 * Reference: Li (2008), Section 4.5 "The Bathtub Curve"
 * Reference: Derickson & Muller (2008), Section 8.5
 */
typedef struct {
    double  *time_offsets_ui;    /**< Time offsets in UI (array) */
    double  *ber_values;        /**< BER at each time offset (array) */
    double  *q_values;          /**< Q-factor at each time offset (array) */
    int      num_points;         /**< Number of points in the curve */
    double   ui_width_ps;        /**< Unit interval width (ps) */
    double   ber_min;            /**< Minimum BER measured */
    double   ber_max;            /**< Maximum BER measured */
    double   left_opening_ui;    /**< Left eye opening at 1e-12 BER (UI) */
    double   right_opening_ui;   /**< Right eye opening at 1e-12 BER (UI) */
    double   total_opening_ui;   /**< Total eye opening at 1e-12 BER (UI) */
} bathtub_curve_t;

/**
 * @brief BER contour data (2D map of BER vs time and voltage).
 *
 * Shows how BER varies across the eye diagram — a full 2D picture
 * of signal quality.
 *
 * Reference: Derickson & Muller (2008), Section 8.6 "BER Contour"
 */
typedef struct {
    double  *ber_contour;        /**< BER values in [ny][nx] row-major order */
    double  *time_grid;          /**< Time grid points (nx elements) */
    double  *voltage_grid;       /**< Voltage grid points (ny elements) */
    int      nx;                 /**< Number of time points */
    int      ny;                 /**< Number of voltage points */
    double   ber_min;            /**< Minimum BER in contour */
    double   ber_max;            /**< Maximum BER in contour */
} ber_contour_t;

/* ─── L1: BER Core Function ─────────────────────────────────────────────── */

/**
 * @brief Compute BER from error count and total bits.
 *
 * BER = N_errors / N_total_bits
 *
 * Complexity: O(1)
 *
 * @param error_count   Number of bit errors
 * @param total_bits    Total number of bits
 * @return BER (0 to 0.5, where 0.5 = random guess)
 */
double ber_compute(uint64_t error_count, uint64_t total_bits);

/* ─── L4: Q-factor ↔ BER Conversion (Fundamental Law) ───────────────────── */

/**
 * @brief Convert Q-factor to BER.
 *
 * BER = 0.5 · erfc(Q / √2)
 *
 * This is the fundamental relationship for a binary baseband signal
 * with Gaussian noise (AWGN channel). Derived from the Gaussian
 * tail probability.
 *
 * Complexity: O(1) (uses erfc approximation)
 *
 * @param q_factor  Quality factor (unitless, ≥ 0)
 * @return BER (0 to 0.5)
 *
 * Reference: Proakis & Salehi (2008), Eq. 4.3-21
 * Reference: Agrawal (2021), Section 5.1.2
 */
double ber_q_to_ber(double q_factor);

/**
 * @brief Convert BER to Q-factor.
 *
 * Q = √2 · erfcinv(2·BER)
 *
 * The inverse relationship. Used to estimate required signal quality
 * for a target BER.
 *
 * Complexity: O(1) (uses erfcinv approximation)
 *
 * @param ber  Bit error rate (0 to 0.5)
 * @return Q-factor (≥ 0)
 *
 * Reference: Proakis & Salehi (2008), Eq. 4.3-22
 */
double ber_ber_to_q(double ber);

/* ─── L5: Error Function Computations ───────────────────────────────────── */

/**
 * @brief Compute erfc(x) — complementary error function.
 *
 * erfc(x) = 1 - erf(x) = (2/√π) ∫_x^∞ e^{-t²} dt
 *
 * Uses a rational Chebyshev approximation accurate to ~1e-12.
 * Complexity: O(1)
 *
 * Reference: Cody (1969), "Rational Chebyshev Approximations for the
 *            Error Function", Mathematics of Computation
 * Reference: Abramowitz & Stegun (1964), Section 7.1
 */
double ber_erfc(double x);

/**
 * @brief Compute erfcinv(y) — inverse complementary error function.
 *
 * Used primarily for Q-factor calculation from BER.
 * Complexity: O(1)
 *
 * Reference: Giles (2016), "Approximating the erfcinv function",
 *            GPU Computing Gems
 */
double ber_erfcinv(double y);

/**
 * @brief Compute erfc using series expansion.
 *
 * Used for educational comparison and verification.
 * Complexity: O(N_terms) ≈ O(50) for typical accuracy
 */
double ber_erfc_series(double x, int n_terms);

/**
 * @brief Compute erfc using continued fraction representation.
 *
 * For large x (> 4), continued fraction is more efficient than series.
 * Complexity: O(1) with fixed iterations
 *
 * Reference: Abramowitz & Stegun (1964), Eq. 7.1.14
 */
double ber_erfc_contfrac(double x);

/* ─── L5: Bathtub Curve Construction ────────────────────────────────────── */

/**
 * @brief Build a bathtub curve from TIE measurements.
 *
 * For each time offset within the UI, estimates the BER by
 * counting how many TIE samples exceed that offset.
 *
 * The ideal bathtub curve for RJ-only:
 *   BER(t) = 0.5 · erfc((0.5·UI - |t|) / (√2 · σ_RJ))
 *
 * With DJ added (Dual-Dirac model):
 *   BER(t) = 0.25·erfc(...DJ_pp/2 - |t|...) + 0.25·erfc(...DJ_pp/2 + |t|...)
 *
 * Complexity: O(N · M) where N = num_points, M = num_tie
 *
 * @param tie          TIE array
 * @param num_tie      Number of TIE samples
 * @param ui_ps        Unit interval (ps)
 * @param num_points   Number of points in bathtub curve
 * @param curve        Output: bathtub curve (caller must allocate arrays)
 * @return 0 on success, -1 on error
 *
 * Reference: Li (2008), Section 4.5 "Bathtub Curve Construction"
 */
int ber_bathtub_curve_build(const jitter_tie_t *tie, size_t num_tie,
                             double ui_ps, int num_points,
                             bathtub_curve_t *curve);

/**
 * @brief Extrapolate the bathtub curve to a lower BER.
 *
 * Uses the Dual-Dirac model to extrapolate beyond the measured range:
 *   1. Fit RJ sigma from bathtub curve tails
 *   2. Estimate DJ_pp from bathtub curve shift
 *   3. Compute BER(t) at any t using the Dual-Dirac model
 *
 * Complexity: O(num_points)
 *
 * @param curve       Pre-built bathtub curve
 * @param target_ber  BER to extrapolate to (e.g., 1e-15)
 * @return Eye opening at target BER in UI fraction
 *
 * Reference: Tektronix "Bathtub Curve Extrapolation" (2010)
 * Reference: Li (2008), Section 4.6 "BER Extrapolation"
 */
double ber_bathtub_extrapolate(const bathtub_curve_t *curve,
                                double target_ber);

/**
 * @brief Free memory allocated for bathtub curve arrays.
 *
 * Complexity: O(1)
 */
void ber_bathtub_curve_free(bathtub_curve_t *curve);

/* ─── L5: BER Confidence Analysis ───────────────────────────────────────── */

/**
 * @brief Compute BER confidence interval.
 *
 * Uses the Wilson score interval (preferred over normal approx for low BER).
 * For N_errors = 0: upper bound = 1 - CL^(1/N)
 *
 * Complexity: O(1)
 *
 * @param error_count    Number of errors
 * @param total_bits     Total bits tested
 * @param confidence     Desired confidence level (e.g., 0.95)
 * @param lower          Output: lower bound of BER
 * @param upper          Output: upper bound of BER
 *
 * Reference: Agilent AN 1399, Section 4 "BER Confidence Intervals"
 * Reference: Wilson (1927), "Probable Inference, the Law of Succession,
 *            and Statistical Inference", JASA
 */
void ber_confidence_interval(uint64_t error_count, uint64_t total_bits,
                              double confidence,
                              double *lower, double *upper);

/**
 * @brief Compute required number of bits for a BER test.
 *
 * For zero error testing:
 *   N_bits = -ln(1 - CL) / BER_target
 *
 * For N_errors ≥ 1:
 *   N_bits = χ²_α(2·N+2) / (2 · BER_target)
 *
 * Complexity: O(1)
 *
 * @param target_ber    Target BER
 * @param confidence    Desired confidence level
 * @param allowed_errors Allowed error count (0 for zero-error test)
 * @return Required number of bits
 *
 * Reference: Agilent AN 1399, Section 5 "Required Test Time"
 * Reference: Proakis & Salehi (2008), Section 4.5-2
 */
uint64_t ber_required_bits(double target_ber, double confidence,
                            int allowed_errors);

/**
 * @brief Compute test duration given data rate.
 *
 * Test time (sec) = N_bits / data_rate (bps)
 *
 * Complexity: O(1)
 */
double ber_test_duration_sec(uint64_t required_bits, double data_rate_gbps);

/**
 * @brief Run a simulated BER test: compare transmitted vs received bits.
 *
 * Complexity: O(num_bits)
 *
 * @param tx_bits     Transmitted bit sequence
 * @param rx_bits     Received bit sequence
 * @param num_bits    Number of bits to compare
 * @param result      Output: BER result
 * @return 0 on success, -1 on null input
 */
int ber_test_compare(const uint8_t *tx_bits, const uint8_t *rx_bits,
                      size_t num_bits, ber_result_t *result);

/* ─── L5: BER Contour ───────────────────────────────────────────────────── */

/**
 * @brief Generate a BER contour from eye diagram histogram.
 *
 * For each (time, voltage) grid point, estimates the BER by computing
 * the probability that the signal crosses the decision threshold at
 * that sampling phase.
 *
 * Complexity: O(Nx · Ny · N_samples)
 *
 * @param hist      Eye diagram histogram
 * @param config    Measurement configuration
 * @param nx        Number of time grid points
 * @param ny        Number of voltage grid points
 * @param contour   Output: BER contour (caller allocates arrays)
 * @return 0 on success, -1 on error
 *
 * Reference: Derickson & Muller (2008), Section 8.6
 */
int ber_contour_generate(const eye_diagram_histogram_t *hist,
                          const eye_diagram_config_t *config,
                          int nx, int ny,
                          ber_contour_t *contour);

/**
 * @brief Free memory allocated for BER contour.
 *
 * Complexity: O(1)
 */
void ber_contour_free(ber_contour_t *contour);

/**
 * @brief Generate a text report of BER measurement results.
 *
 * Complexity: O(1)
 *
 * @return Number of characters written
 */
int ber_report(const ber_result_t *result, char *buffer, size_t buf_size);

#ifdef __cplusplus
}
#endif

#endif /* BER_TEST_H */

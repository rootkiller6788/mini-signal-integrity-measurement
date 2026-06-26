/**
 * @file jitter_analysis.h
 * @brief Jitter measurement, decomposition, and analysis
 *
 * Implements jitter analysis algorithms used in high-speed serial
 * interface compliance testing. Covers TIE measurement, jitter
 * decomposition (RJ, DJ, PJ, DCD, BUJ), spectral analysis, and
 * bathtub curve extrapolation.
 *
 * Knowledge Coverage:
 *   L1 Definitions: JitterComponents, TIESequence, JitterSpectrum
 *   L2 Core Concepts: Random jitter, deterministic jitter, jitter budget
 *   L3 Math Structures: PDF fitting, dual-Dirac model, Q-scale
 *   L4 Fundamental Laws: Dual-Dirac jitter model (FC-MJSQ), Parseval
 *   L5 Algorithms: Spectral jitter separation, tail-fit method
 *
 * Reference:
 *   - Fibre Channel MJSQ Rev 16 (Methodologies for Jitter)
 *   - IEEE 802.3bj Annex 92A (Jitter budget)
 *   - Keysight EZJIT Plus documentation
 * Course Mapping: MIT 6.450, Stanford EE359, ETH 227-0436
 */

#ifndef JITTER_ANALYSIS_H
#define JITTER_ANALYSIS_H

#include "compliance_test.h"
#include <stdint.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Definitions — Jitter data structures
 * ========================================================================== */

/** Maximum FFT size for jitter spectral analysis */
#define JITTER_MAX_FFT_SIZE     (1 << 18)  /* 262144 points */
/** Maximum number of PJ spurs to detect */
#define JITTER_MAX_PJ_SPURS     64
/** Default TIE sequence length for analysis */
#define JITTER_DEFAULT_TIE_LEN  1000000

/**
 * @brief Time Interval Error (TIE) sequence.
 *
 * The fundamental input to jitter analysis. TIE is the difference
 * between the actual edge crossing time and the ideal (recovered
 * clock) edge time. TIE can be measured directly by a real-time
 * oscilloscope or computed from waveform data.
 *
 * Definition (JEDEC JESD65B):
 *   TIE(n) = t_actual(n) - t_ideal(n)
 *
 * where t_ideal(n) = n · UI + φ_recovered(n).
 */
typedef struct {
    double    *tie_values;      /* TIE array in seconds                     */
    double    *actual_times;    /* Actual crossing times (s)                */
    size_t     length;          /* Number of TIE samples                    */
    double     ui_period;       /* Unit interval (s)                        */
    double     sample_rate;     /* Effective sampling rate of TIE (Hz)      */
    bool       clock_recovered; /* Whether CDR has been applied             */
} TIESequence;

/**
 * @brief Jitter component breakdown.
 *
 * Total jitter (TJ) at a given BER is decomposed into:
 *   TJ(BER) = DJ_δδ + α(BER) · RJ_rms
 *
 * where DJ is further decomposed:
 *   DJ = DDJ + PJ + BUJ
 *   DDJ = DCD + ISI
 *
 * Reference: FC-MJSQ Rev 16, JEDEC JESD65B
 */
typedef struct {
    /* Random jitter (Gaussian) */
    double  rj_rms;             /* RJ RMS value (seconds)                    */
    double  rj_rms_lower;       /* Lower confidence bound                    */
    double  rj_rms_upper;       /* Upper confidence bound                    */

    /* Deterministic jitter components */
    double  dj_total_pp;        /* Total DJ peak-to-peak (seconds)           */
    double  dj_delta_delta;     /* DJ δδ from Dual-Dirac model (seconds)     */

    /* Sub-components of DJ */
    double  dcd_pp;             /* Duty-cycle distortion (seconds)           */
    double  isi_pp;             /* Inter-symbol interference (seconds)       */
    double  pj_pp;              /* Periodic jitter peak-to-peak (seconds)    */
    double  buj_pp;             /* Bounded uncorrelated jitter (seconds)     */

    /* Periodic jitter spurs */
    struct {
        double frequency;       /* Spur frequency (Hz)                      */
        double amplitude;       /* Spur amplitude (seconds pk)              */
    } pj_spurs[JITTER_MAX_PJ_SPURS];
    int     pj_spur_count;      /* Number of detected PJ spurs              */

    /* Total jitter predictions */
    double  tj_1e12;            /* TJ at BER = 10⁻¹²                        */
    double  tj_1e15;            /* TJ at BER = 10⁻¹⁵                        */

    /* Jitter PDF statistics */
    double  tie_mean;           /* Mean TIE (seconds)                        */
    double  tie_rms;            /* RMS TIE (seconds)                         */
    double  tie_peak_to_peak;   /* Peak-to-peak TIE (seconds)                */
    double  tie_stddev;         /* Standard deviation of TIE (seconds)       */

    /* Quality metrics */
    double  q_scale_slope;      /* Q-scale fit slope                        */
    double  q_scale_intercept;  /* Q-scale fit intercept                     */
    double  q_scale_r2;         /* Q-scale linearity R²                     */
    bool    model_valid;        /* Whether decomposition converged           */
} JitterComponents;

/**
 * @brief Period jitter measurement.
 *
 * Period jitter is the deviation of each clock period from the
 * ideal (average) period.
 *
 *   Period Jitter(n) = T_actual(n) - T_ideal
 *
 * where T_actual(n) = t(n+1) - t(n) is the nth measured period.
 */
typedef struct {
    double    *period_jitter;   /* Array of period jitter values (s)         */
    double    *periods;         /* Array of measured periods (s)             */
    size_t     length;          /* Number of period measurements             */
    double     mean_period;     /* Mean period (s)                            */
    double     rms_jitter;      /* RMS of period jitter (s)                   */
    double     peak_to_peak;    /* Peak-to-peak period jitter (s)             */
} PeriodJitter;

/**
 * @brief Cycle-to-cycle jitter measurement.
 *
 * Cycle-to-cycle jitter is the difference in period between two
 * consecutive clock cycles:
 *
 *   C2C Jitter(n) = T_actual(n+1) - T_actual(n)
 *
 * This is important for PLL stability analysis.
 */
typedef struct {
    double    *c2c_jitter;      /* Array of cycle-to-cycle jitter (s)        */
    size_t     length;          /* Number of measurements                     */
    double     rms_jitter;      /* RMS of C2C jitter (s)                      */
    double     peak_to_peak;    /* Peak-to-peak C2C jitter (s)                */
} CycleToCycleJitter;

/* ==========================================================================
 * Core API — Jitter measurement
 * ========================================================================== */

/**
 * @brief Compute TIE sequence from edge timing data and ideal clock.
 *
 * Given actual edge crossing times and the unit interval, computes
 * the Time Interval Error (TIE) for each edge.
 *
 * @param edges          Array of detected edge crossing times (s)
 * @param edge_count     Number of edges
 * @param ui_period      Nominal unit interval (s)
 * @param tie_seq        Output: allocated and populated TIE sequence
 * @return               0 on success, non-zero on error
 *
 * Complexity: O(n) where n = edge_count
 *
 * Algorithm: First-order CDR approximation
 *   For each edge i:
 *     ideal_time = edges[0] + i * ui_period
 *     tie[i] = edges[i] - ideal_time
 */
int jitter_compute_tie(
    const double *edges,
    size_t edge_count,
    double ui_period,
    TIESequence *tie_seq);

/**
 * @brief Free resources in a TIE sequence.
 *
 * @param tie_seq  TIE sequence to free
 *
 * Complexity: O(1)
 */
void jitter_free_tie(TIESequence *tie_seq);

/**
 * @brief Compute period jitter from edge timing.
 *
 * @param edges       Array of edge crossing times (s)
 * @param edge_count  Number of edges (must be ≥ 2)
 * @param pj          Output: period jitter measurement
 * @return            0 on success
 *
 * Complexity: O(n)
 */
int jitter_compute_period(
    const double *edges,
    size_t edge_count,
    PeriodJitter *pj);

/**
 * @brief Free resources in a period jitter structure.
 *
 * @param pj  Period jitter to free
 *
 * Complexity: O(1)
 */
void jitter_free_period(PeriodJitter *pj);

/**
 * @brief Compute cycle-to-cycle jitter from period measurements.
 *
 * @param edges       Array of edge crossing times (s)
 * @param edge_count  Number of edges (must be ≥ 3)
 * @param c2c         Output: cycle-to-cycle jitter measurement
 * @return            0 on success
 *
 * Complexity: O(n)
 */
int jitter_compute_c2c(
    const double *edges,
    size_t edge_count,
    CycleToCycleJitter *c2c);

/**
 * @brief Free resources in a cycle-to-cycle jitter structure.
 *
 * @param c2c  C2C jitter to free
 *
 * Complexity: O(1)
 */
void jitter_free_c2c(CycleToCycleJitter *c2c);

/* ==========================================================================
 * L5: Algorithms — Jitter decomposition
 * ========================================================================== */

/**
 * @brief Decompose jitter into RJ, DJ components using the spectral method.
 *
 * Implements the spectral jitter separation algorithm. The TIE sequence
 * is transformed to the frequency domain via FFT. Periodic jitter (PJ)
 * appears as narrow spectral spurs above the noise floor. Random jitter
 * (RJ) forms the broadband noise floor.
 *
 * Algorithm:
 *   1. Compute FFT of TIE sequence (rectangular window)
 *   2. Identify PJ spurs: any bin exceeding Nσ_i above local median
 *   3. Estimate RJ from remaining spectrum: RJ_rms ≈ √(∑|noise|²) / √N
 *   4. Inverse FFT of PJ-only spectrum → time-domain PJ waveform
 *   5. DJ = residual after subtracting RJ estimate
 *
 * Mathematical basis (Parseval's theorem):
 *   TIE_rms² = (1/N) · ∑|TIE_fft[k]|²
 *   RJ_rms²  = (1/N) · ∑|noise_fft[k]|²  (spurs removed)
 *   PJ_pp    ≈ 2 · max(|PJ_time|)  (peak-to-peak)
 *
 * @param tie_seq     Input TIE sequence
 * @param components  Output: decomposed jitter components
 * @param spur_threshold_rms  Number of RMS above floor to flag as spur
 * @return            0 on success
 *
 * Complexity: O(N log N) where N = tie_seq->length (FFT dominates)
 *
 * Reference: Keysight EZJIT Plus Algorithm (US Patent 7,899,638)
 */
int jitter_decompose_spectral(
    const TIESequence *tie_seq,
    JitterComponents *components,
    double spur_threshold_rms);

/**
 * @brief Decompose jitter using the tail-fit (Q-scale) method.
 *
 * The tail-fit method separates RJ and DJ by analyzing the tails
 * of the jitter PDF. On a Q-scale plot, pure RJ produces a straight
 * line. DJ manifests as deviation from this line.
 *
 * Algorithm:
 *   1. Build jitter histogram from TIE sequence
 *   2. Convert histogram CDF to Q-scale: Q = √2 · erfc⁻¹(2·BER)
 *   3. Fit line to Q-scale tails (points where |Q| > 3)
 *   4. RJ_rms = 1 / (slope · √2)
 *   5. DJ_δδ = |intercept / slope|
 *
 * @param tie_seq     Input TIE sequence
 * @param components  Output: decomposed jitter components
 * @return            0 on success
 *
 * Complexity: O(N log N) for sorting, O(N) for fitting
 *
 * Reference: Fibre Channel MJSQ Rev 16 §6.2
 */
int jitter_decompose_tailfit(
    const TIESequence *tie_seq,
    JitterComponents *components);

/**
 * @brief Compute the power spectral density of jitter.
 *
 * Transforms the TIE sequence to frequency domain and returns
 * the magnitude spectrum. This reveals periodic jitter sources
 * such as power supply ripple, crosstalk, or reference clock spurs.
 *
 * @param tie_seq     Input TIE sequence
 * @param spectrum    Output array of spectrum bins (caller pre-allocated)
 * @param max_bins    Maximum number of bins
 * @return            Number of bins actually written
 *
 * Complexity: O(N log N) via FFT
 *
 * Theorem (Parseval):
 *   ∑|tie[n]|² = (1/N) · ∑|TIE[k]|²
 * The total jitter power in time domain equals that in frequency domain.
 */
int jitter_power_spectrum(
    const TIESequence *tie_seq,
    JitterSpectrumBin *spectrum,
    size_t max_bins);

/**
 * @brief Fit the Dual-Dirac model to jitter data.
 *
 * The Dual-Dirac model represents the total jitter PDF as the
 * convolution of a Gaussian (RJ) with two Dirac delta functions
 * (DJ). This is the industry-standard model for jitter budgeting.
 *
 * PDF(t) = 0.5 · [G(t; -DJ_δδ/2, σ) + G(t; +DJ_δδ/2, σ)]
 *
 * where G(t; μ, σ) is the Gaussian PDF.
 *
 * @param tie_seq     Input TIE sequence
 * @param components  Output: fitted model parameters
 * @return            0 on convergence, non-zero if fit failed
 *
 * Complexity: O(N log N)
 *
 * Reference: IEEE 802.3bj Annex 92A, Equation (92A-2)
 */
int jitter_fit_dual_dirac(
    const TIESequence *tie_seq,
    JitterComponents *components);

/**
 * @brief Compute bathtub curve from jitter PDF.
 *
 * The bathtub curve shows BER as a function of sampling time offset.
 * It is the cumulative distribution function of the jitter,
 * integrated from the tails.
 *
 * BER(Δt) = (ρ_t/2) · [Q_left(Δt) + Q_right(Δt)]
 *
 * where ρ_t is the transition density and Q_left/right are the
 * probabilities of the jitter exceeding the sampling window.
 *
 * @param components  Jitter decomposition result
 * @param transition_density  Fraction of UI containing transitions
 * @param ui_period   Unit interval (s)
 * @param points      Output bathtub curve array (caller-allocated)
 * @param max_points  Maximum number of points
 * @return            Number of points written
 *
 * Complexity: O(n) where n = max_points
 */
int jitter_bathtub_curve(
    const JitterComponents *components,
    double transition_density,
    double ui_period,
    BathtubPoint *points,
    size_t max_points);

/**
 * @brief Estimate BER from eye opening and jitter.
 *
 * Given the eye height, eye width, RJ RMS, and DJ peak-to-peak,
 * estimate the BER floor using the Dual-Dirac model.
 *
 * BER ≈ 0.5 · erfc((eye_width · UI - 0.5·DJ_pp) / (RJ_rms · √8))
 *      + 0.5 · erfc(eye_height / (σ_noise · √8))
 *
 * @param eye_height_V  Eye height in volts
 * @param eye_width_UI  Eye width in UI
 * @param rj_rms        Random jitter RMS (s)
 * @param dj_pp         Deterministic jitter peak-to-peak (s)
 * @param sigma_noise   RMS noise voltage (V)
 * @param ui_period     Unit interval (s)
 * @return              Estimated BER (0 = no errors, 0.5 = closed eye)
 *
 * Complexity: O(1)
 */
double jitter_estimate_ber(
    double eye_height_V,
    double eye_width_UI,
    double rj_rms,
    double dj_pp,
    double sigma_noise,
    double ui_period);

/**
 * @brief Generate a report of jitter analysis results.
 *
 * Writes a formatted text report of jitter decomposition results,
 * including RJ, DJ, PJ spurs, TJ at various BER levels, and
 * compliance against standard jitter budgets.
 *
 * @param components  Jitter decomposition result
 * @param stream      Output file stream (e.g., stdout)
 *
 * Complexity: O(1)
 */
void jitter_report(
    const JitterComponents *components,
    FILE *stream);

#ifdef __cplusplus
}
#endif

#endif /* JITTER_ANALYSIS_H */

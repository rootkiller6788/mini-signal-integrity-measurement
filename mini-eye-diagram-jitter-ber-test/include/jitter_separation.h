/**
 * @file    jitter_separation.h
 * @brief   Advanced Jitter Separation Algorithms
 *
 * Implements multiple industry-standard jitter separation methods:
 *   1. Dual-Dirac tail-fit (FC-MJSQ standard)
 *   2. Spectral method for periodic jitter (PJ) extraction
 *   3. Tail-fit method for RJ estimation
 *   4. Pattern-based DDJ separation
 *   5. Median-track method for DDJ estimation
 *   6. CDF fitting method
 *
 * Jitter separation is the process of decomposing total jitter (TJ)
 * into its constituent components:
 *
 *   TJ(t) = RJ(t) + DJ(t)
 *   DJ(t) = PJ(t) + DDJ(t) + BUJ(t) + DCD(t)
 *
 * The Dual-Dirac model is the industry-standard simplification:
 *   TJ(BER) = 2·Q_BER·σ_RJ + DJ_δδ
 *
 * Reference:
 *   - Li, M. "Jitter, Noise, and Signal Integrity at High-Speed" (2008)
 *   - FC-MJSQ Rev 10.0, Annex B-C
 *   - Tektronix "Jitter Separation Methods" White Paper (2012)
 *   - Agilent AN 1449-2: "Advanced Jitter Analysis"
 *
 * @course  Stanford EE359, MIT 6.450, Berkeley EE123
 * @level   L5 Algorithms, L8 Advanced Topics
 */

#ifndef JITTER_SEPARATION_H
#define JITTER_SEPARATION_H

#include <stddef.h>
#include <stdint.h>
#include "jitter_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── L8: Advanced Jitter Separation Methods ────────────────────────────── */

/**
 * @brief Perform Dual-Dirac jitter separation.
 *
 * The standard method per FC-MJSQ:
 *   1. Build TIE histogram
 *   2. Fit Gaussians to left and right tails → estimate σ_RJ
 *   3. Compute DJ_δδ = distance between tail means → self-consistent DJ
 *   4. Compute TJ at specified BER using TJ = 2·Q_BER·σ_RJ + DJ_δδ
 *
 * Complexity: O(N + B·log B) where N = num_tie, B = histogram bins
 *
 * @param tie       TIE array
 * @param num_tie   Number of TIE samples
 * @param ber       Target BER for TJ calculation
 * @param result    Output: Dual-Dirac parameters
 * @return 0 on success, -1 if histogram insufficient
 *
 * Reference: FC-MJSQ Rev 10.0, Section 4.2 "Dual-Dirac Model"
 * Reference: Li (2008), Section 5.3
 */
int jitter_sep_dual_dirac(const jitter_tie_t *tie, size_t num_tie,
                           double ber, jitter_dual_dirac_t *result);

/**
 * @brief Perform spectral jitter separation to extract PJ.
 *
 * Converts TIE to frequency domain and identifies periodic components:
 *   1. Compute TIE power spectrum (via autocorrelation or FFT)
 *   2. Identify peaks above noise floor → PJ frequencies
 *   3. Extract PJ magnitudes at each identified frequency
 *   4. Subtract PJ from total TIE → non-PJ residual
 *
 * Complexity: O(N log N) using FFT, or O(N·K) for K frequency bins
 *
 * @param tie         TIE array
 * @param num_tie     Number of TIE samples
 * @param sample_rate_hz TIE sample rate (Hz, = data_rate for edge-sampled)
 * @param pj_freqs_hz  Output: detected PJ frequencies (caller-allocated)
 * @param pj_mags_ps   Output: PJ magnitudes in ps (caller-allocated)
 * @param max_pj_tones Maximum number of PJ tones to detect
 * @param pj_rms_out   Output: total PJ RMS (ps)
 * @param pj_pp_out    Output: total PJ peak-to-peak (ps)
 * @return Number of PJ tones detected, or -1 on error
 *
 * Reference: Agilent AN 1449-2, Section 3 "Spectral Jitter Separation"
 * Reference: Li (2008), Section 5.5 "Spectrum-Based PJ Extraction"
 */
int jitter_sep_spectral(const jitter_tie_t *tie, size_t num_tie,
                         double sample_rate_hz,
                         double *pj_freqs_hz, double *pj_mags_ps,
                         int max_pj_tones,
                         double *pj_rms_out, double *pj_pp_out);

/**
 * @brief Perform tail-fit RJ estimation.
 *
 * Improved RJ estimation using only the tails of the jitter histogram,
 * where DJ contribution is minimal (DJ has bounded support, so tails
 * are pure RJ Gaussian).
 *
 * Algorithm:
 *   1. Sort TIE array
 *   2. Select lowest p% and highest p% of sorted values
 *   3. Fit Gaussian to each tail using maximum likelihood
 *   4. σ_RJ = average of left and right tail sigmas
 *
 * Complexity: O(N log N)
 *
 * @param tie         TIE array
 * @param num_tie     Number of TIE samples
 * @param tail_percent Percentage of data to use from each tail (e.g., 5.0)
 * @param sigma_rj_ps Output: Estimated RJ sigma (ps)
 * @param mean_rj_ps  Output: Estimated RJ mean (ps)
 * @return 0 on success, -1 if insufficient data
 *
 * Reference: Li (2008), Section 5.7 "Tail-Fit Method"
 * Reference: Keysight "RJ Estimation Using Tail Fitting" (2020)
 */
int jitter_sep_tail_fit(const jitter_tie_t *tie, size_t num_tie,
                         double tail_percent,
                         double *sigma_rj_ps, double *mean_rj_ps);

/**
 * @brief Separate DDJ by pattern averaging.
 *
 * DDJ is deterministic and pattern-dependent. By averaging TIE for
 * each unique bit pattern, we can isolate the DDJ contribution.
 *
 * Algorithm:
 *   1. Group consecutive TIE samples by preceding N-bit pattern
 *   2. Compute mean TIE for each pattern → DDJ(bit_pattern)
 *   3. DDJ_pp = max(DDJ) - min(DDJ) over all patterns
 *
 * Complexity: O(N · 2^N_pattern_bits)
 *
 * @param tie           TIE array
 * @param num_tie       Number of TIE samples
 * @param pattern_bits  Length of pattern to analyze (3 to 8)
 * @param ddj_pp_ps     Output: DDJ peak-to-peak (ps)
 * @param ddj_by_pattern Output: DDJ mean for each pattern (caller-allocated, 2^N elements)
 * @return Number of patterns with valid data, or -1 on error
 *
 * Reference: Li (2008), Section 5.8 "DDJ Separation by Pattern"
 * Reference: FC-MJSQ Rev 10.0, Annex C "DDJ Analysis"
 */
int jitter_sep_ddj_by_pattern(const jitter_tie_t *tie, size_t num_tie,
                               int pattern_bits,
                               double *ddj_pp_ps,
                               double *ddj_by_pattern);

/**
 * @brief Separate DDJ using median-track method.
 *
 * The median track filters out RJ by computing the running median
 * of the TIE sequence, leaving the deterministic component (DDJ + PJ).
 *
 * Algorithm:
 *   1. Compute running median of TIE with window size W = pattern length
 *   2. median_track[n] = median(TIE[n-W/2 ... n+W/2])
 *   3. DDJ ≈ median_track (after removing PJ via spectral analysis)
 *
 * Complexity: O(N · W) for naive, O(N log W) with sliding window
 *
 * @param tie           TIE array
 * @param num_tie       Number of TIE samples
 * @param window_size   Median window width (edges)
 * @param ddj_track_out Output: DDJ track values (caller-allocated, num_tie)
 * @return 0 on success, -1 on error
 *
 * Reference: Li (2008), Section 5.9 "Median-Track Method"
 * Reference: "Median-Based Jitter Separation", IEEE D&T 2006
 */
int jitter_sep_median_track(const jitter_tie_t *tie, size_t num_tie,
                             int window_size, double *ddj_track_out);

/**
 * @brief Perform jitter separation by CDF fitting.
 *
 * Fits the theoretical TJ CDF (Dual-Dirac convolved with Gaussian)
 * to the measured TIE CDF to estimate σ_RJ and DJ_pp.
 *
 * The theoretical CDF:
 *   CDF_TJ(t) = 0.5·erfc((t - DJ_pp/2) / (σ·√2)) / 2
 *             + 0.5·erfc((t + DJ_pp/2) / (σ·√2)) / 2
 *
 * Algorithm:
 *   1. Build empirical CDF from sorted TIE
 *   2. Minimize KS distance between empirical and theoretical CDF
 *   3. Return best-fit σ_RJ and DJ_pp
 *
 * Complexity: O(N · I) where I = iterations for optimization
 *
 * @param tie        TIE array
 * @param num_tie    Number of TIE samples
 * @param sigma_rj_ps Output: Fitted RJ sigma (ps)
 * @param dj_pp_ps   Output: Fitted DJ peak-to-peak (ps)
 * @param ks_stat    Output: Kolmogorov-Smirnov statistic (goodness of fit)
 * @return 0 on success, -1 on failure
 *
 * Reference: Li (2008), Section 5.10 "CDF Fitting"
 * Reference: "K-S Test for Jitter Model Validation", EDN 2008
 */
int jitter_sep_cdf_fit(const jitter_tie_t *tie, size_t num_tie,
                        double *sigma_rj_ps, double *dj_pp_ps,
                        double *ks_stat);

/**
 * @brief Estimate PJ frequency and magnitude using autocorrelation.
 *
 * PJ = A·sin(2π·f_pj·t + φ)
 * The autocorrelation of TIE reveals periodic components:
 *   R_TIE(τ) ≈ 0.5·A²·cos(2π·f_pj·τ) + σ²_RJ·δ(τ)
 *
 * Complexity: O(N · max_lag)
 *
 * @param tie           TIE array
 * @param num_tie       Number of TIE samples
 * @param sample_period_ps TIE sample period (ps)
 * @param pj_freq_out   Output: Dominant PJ frequency (Hz)
 * @param pj_mag_out    Output: PJ magnitude RMS (ps)
 * @return 0 if PJ detected, -1 if no significant PJ found
 *
 * Reference: Li (2008), Section 5.6 "Autocorrelation-Based PJ Detection"
 */
int jitter_sep_pj_autocorr(const jitter_tie_t *tie, size_t num_tie,
                            double sample_period_ps,
                            double *pj_freq_out, double *pj_mag_out);

#ifdef __cplusplus
}
#endif

#endif /* JITTER_SEPARATION_H */

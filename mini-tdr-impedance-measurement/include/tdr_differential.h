/**
 * @file    tdr_differential.h
 * @brief   Differential TDR measurements and analysis.
 *
 * Differential TDR simultaneously measures two coupled transmission
 * lines to determine differential impedance, common-mode impedance,
 * odd/even-mode impedances, intra-pair skew, and crosstalk.
 *
 * Knowledge Coverage:
 *   L2 - Core Concepts: Differential impedance, odd/even mode
 *   L7 - Applications: USB, HDMI, PCIe differential pair testing
 *   L8 - Advanced: Multi-port differential TDR
 *
 * Reference:
 *   - Bogatin, E., "Signal and Power Integrity — Simplified",
 *     2nd Ed., Prentice Hall 2010, Chapters 10–11.
 *   - Hall, S.H., Hall, G.W., McCall, J.A., "High-Speed Digital
 *     System Design", Wiley 2000, Chapter 5.
 */

#ifndef TDR_DIFFERENTIAL_H
#define TDR_DIFFERENTIAL_H

#include "tdr_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Differential TDR measurement data for a coupled pair.
 *
 * Stores the independent TDR waveforms for each line in the pair,
 * plus the computed differential and common-mode profiles.
 */
typedef struct {
    TDR_Params   params;                /**< Measurement parameters. */
    TDR_Sample  *line_a;               /**< TDR samples for Line A (positive). */
    TDR_Sample  *line_b;               /**< TDR samples for Line B (negative). */
    TDR_Sample  *differential;         /**< Differential mode profile Z_diff(d). */
    TDR_Sample  *common_mode;          /**< Common mode profile Z_cm(d). */
    TDR_Sample  *odd_mode;             /**< Odd-mode impedance Z_odd(d). */
    TDR_Sample  *even_mode;            /**< Even-mode impedance Z_even(d). */
    size_t       num_samples;          /**< Number of samples per line. */
    double       diff_z0_nominal;      /**< Nominal differential impedance. */
    double       cm_z0_nominal;        /**< Nominal common-mode impedance. */
    double       intra_pair_skew_ps;   /**< Measured intra-pair skew. */
    double       coupling_coefficient; /**< Coupling coefficient k. */
    double       line_spacing_mm;      /**< Center-to-center spacing. */
    double       line_width_mm;        /**< Line width. */
} TDR_DiffPair;

/* ================================================================
 * L2: Differential impedance fundamentals
 * ================================================================ */

/**
 * @brief Compute differential impedance from odd-mode impedance.
 *
 * Formula (L2 — Differential Impedance):
 *   Z_diff = 2 × Z_odd
 *
 * For a pair driven in differential mode (equal and opposite signals),
 * each line sees an effective impedance of Z_odd due to mutual coupling.
 * The differential impedance seen by the differential source is 2×Z_odd.
 *
 * @param z_odd  Odd-mode impedance of a single line (Ohms).
 * @return       Differential impedance (Ohms).
 *
 * Complexity: O(1).  Reference: Bogatin §10.7.
 */
double tdr_diff_z_from_odd(double z_odd);

/**
 * @brief Compute common-mode impedance from even-mode impedance.
 *
 * Formula (L2 — Common-Mode Impedance):
 *   Z_cm = Z_even / 2
 *
 * For a pair driven in common mode (identical signals on both lines),
 * each line sees Z_even. The common-mode impedance is Z_even/2 because
 * the two lines are in parallel from a common-mode perspective.
 *
 * @param z_even  Even-mode impedance of a single line (Ohms).
 * @return        Common-mode impedance (Ohms).
 *
 * Complexity: O(1).  Reference: Bogatin §10.8.
 */
double tdr_cm_z_from_even(double z_even);

/**
 * @brief Compute the coupling coefficient between two transmission lines.
 *
 * Formula (L1 — Coupling Coefficient):
 *   k = (Z_even − Z_odd) / (Z_even + Z_odd)
 *
 * k ranges from 0 (no coupling) to ~0.5 (tightly coupled differential pair).
 *
 * @param z_even  Even-mode impedance (Ohms).
 * @param z_odd   Odd-mode impedance (Ohms).
 * @return        Coupling coefficient k ∈ [0, 1).
 *
 * Complexity: O(1).  Reference: Hall §5.3.
 */
double tdr_coupling_coefficient(double z_even, double z_odd);

/**
 * @brief Compute odd-mode impedance from uncoupled Z0 and coupling.
 *
 * Formula (L4 — Odd-Mode Impedance from Coupling):
 *   Z_odd = Z_0 × √((1 − k) / (1 + k))
 *
 * @param z0_uncoupled  Single-line uncoupled impedance (Ohms).
 * @param k             Coupling coefficient.
 * @return              Odd-mode impedance (Ohms).
 *
 * Complexity: O(1).  Reference: Pozar §7.6.
 */
double tdr_odd_mode_from_z0(double z0_uncoupled, double k);

/**
 * @brief Compute even-mode impedance from uncoupled Z0 and coupling.
 *
 * Formula (L4 — Even-Mode Impedance from Coupling):
 *   Z_even = Z_0 × √((1 + k) / (1 − k))
 *
 * @param z0_uncoupled  Single-line uncoupled impedance (Ohms).
 * @param k             Coupling coefficient.
 * @return              Even-mode impedance (Ohms).
 *
 * Complexity: O(1).  Reference: Pozar §7.6.
 */
double tdr_even_mode_from_z0(double z0_uncoupled, double k);

/* ================================================================
 * L5: Differential TDR profile extraction
 * ================================================================ */

/**
 * @brief Initialize a differential pair measurement structure.
 *
 * Allocates sample arrays for all four modes (line A, line B,
 * differential, common, odd, even).
 *
 * @param pair         Pointer to TDR_DiffPair to initialize.
 * @param params       Measurement parameters.
 * @return             Non-zero on success, 0 on allocation failure.
 *
 * Complexity: O(N).
 */
int tdr_diff_pair_init(TDR_DiffPair *pair, const TDR_Params *params);

/**
 * @brief Free differential pair resources.
 * @param pair  Pointer to TDR_DiffPair.
 */
void tdr_diff_pair_free(TDR_DiffPair *pair);

/**
 * @brief Compute differential TDR profile from two single-ended waveforms.
 *
 * Given the TDR voltage waveforms for Line A and Line B, computes
 * the differential profile:
 *   V_diff(t) = V_A(t) − V_B(t)
 *   Γ_diff(t) = V_diff(t) / V_step − 1
 *   Z_diff(d) = Z_0_diff × (1 + Γ_diff) / (1 − Γ_diff)
 *
 * Also computes the common-mode profile:
 *   V_cm(t) = (V_A(t) + V_B(t)) / 2
 *
 * @param pair           Initialized TDR_DiffPair.
 * @param waveform_a     TDR waveform for Line A.
 * @param waveform_b     TDR waveform for Line B.
 * @return               Number of valid profile points, or -1 on error.
 *
 * Complexity: O(N).  Reference: Tektronix 80E04 Manual §3.4.
 */
int tdr_diff_profile_compute(TDR_DiffPair *pair,
                              const double *waveform_a,
                              const double *waveform_b);

/**
 * @brief Extract odd-mode and even-mode impedance profiles.
 *
 * From the single-ended line A and line B measurements, plus the
 * coupling coefficient, extracts Z_odd(d) and Z_even(d) at each
 * distance point.
 *
 * @param pair  TDR_DiffPair with computed differential profile.
 * @return      Number of points computed, or -1 on error.
 *
 * Complexity: O(N).
 */
int tdr_diff_mode_extraction(TDR_DiffPair *pair);

/* ================================================================
 * L7: Production test metrics for differential interfaces
 * ================================================================ */

/**
 * @brief Measure intra-pair skew.
 *
 * Intra-pair skew is the time/distance difference in electrical
 * length between the two lines of a differential pair.
 *
 * Detected by cross-correlating the TDR edge positions of the
 * two single-ended waveforms. Excessive skew causes mode conversion
 * (differential → common-mode noise).
 *
 * @param pair           TDR_DiffPair with line A and B waveforms.
 * @param skew_ps        Output: detected skew in picoseconds.
 * @param skew_mm        Output: skew in effective distance (mm).
 * @return               0 on success, -1 if no clear edge found.
 *
 * Complexity: O(N).  Reference: Bogatin §11.9.
 */
int tdr_diff_intra_pair_skew(TDR_DiffPair *pair,
                              double *skew_ps,
                              double *skew_mm);

/**
 * @brief Compute mode conversion (SCD21) from differential TDR.
 *
 * Mode conversion occurs when a perfectly differential signal
 * excites a common-mode response due to asymmetry. SCD21 measures
 * the differential-to-common-mode conversion.
 *
 * Approximation from TDR data:
 *   SCD21(dB) ≈ 20×log10(|V_cm| / |V_diff|)
 *
 * @param pair             TDR_DiffPair.
 * @param scd21_db         Output: SCD21 in dB at each point.
 * @param max_points       Maximum output points.
 * @return                 Number of output points, or -1 on error.
 *
 * Complexity: O(N).  Reference: IEEE 370-2020 §6.4.
 */
int tdr_diff_mode_conversion(TDR_DiffPair *pair,
                              double *scd21_db,
                              size_t max_points);

/**
 * @brief Estimate differential-to-common crosstalk from TDR.
 *
 * @param pair       TDR_DiffPair.
 * @param xtalk_db   Output: estimated crosstalk in dB.
 * @return           0 on success.
 *
 * Complexity: O(N).
 */
int tdr_diff_crosstalk_estimate(TDR_DiffPair *pair, double *xtalk_db);

/**
 * @brief Check differential pair impedance against tolerance.
 *
 * Typical tolerances:
 *   USB 2.0: Z_diff = 90 Ω ± 15%
 *   USB 3.0: Z_diff = 90 Ω ± 10%
 *   HDMI:    Z_diff = 100 Ω ± 15%
 *   PCIe:    Z_diff = 85 Ω ± 15% (Gen1-2), 85 Ω ± 10% (Gen3+)
 *
 * @param pair             TDR_DiffPair with computed profile.
 * @param z_diff_nominal   Nominal differential impedance (e.g., 90 for USB).
 * @param tolerance_pct    Percentage tolerance (e.g., 15.0).
 * @param defect_count     Output: number of points out of tolerance.
 * @return                 0 if no violations, 1 if violations exist.
 *
 * Complexity: O(N).
 */
int tdr_diff_compliance_check(TDR_DiffPair *pair,
                               double z_diff_nominal,
                               double tolerance_pct,
                               size_t *defect_count);

#ifdef __cplusplus
}
#endif

#endif /* TDR_DIFFERENTIAL_H */

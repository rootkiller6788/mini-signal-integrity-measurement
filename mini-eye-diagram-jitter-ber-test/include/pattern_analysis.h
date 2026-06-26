/**
 * @file    pattern_analysis.h
 * @brief   PRBS Generation and Pattern-Dependent Analysis — API
 *
 * Pseudo-Random Binary Sequence (PRBS) generation and pattern analysis
 * for signal integrity testing:
 *   - PRBS7, PRBS9, PRBS11, PRBS15, PRBS23, PRBS31 generation via LFSR
 *   - Pattern detection and classification
 *   - Inter-Symbol Interference (ISI) kernel estimation
 *   - Data-Dependent Jitter (DDJ) analysis by pattern
 *   - Run-length analysis
 *
 * PRBS is the standard test pattern for high-speed serial links:
 *   - PCIe uses PRBS15, PRBS23, PRBS31
 *   - USB 3.x uses PRBS15
 *   - Ethernet uses PRBS31
 *   - Fibre Channel uses PRBS7, PRBS23
 *
 * Reference:
 *   - O.153 "Basic parameters for the measurement of error performance
 *     at bit rates below the primary rate" (ITU-T, 1992)
 *   - "PRBS Generation and Detection" (Xilinx XAPP884, 2011)
 *   - Li (2008), Section 3.5 "Pattern-Dependent Effects"
 *
 * @course  Stanford EE359, MIT 6.450, ETH 227-0436
 * @level   L2 Core Concepts, L5 Algorithms, L6 Canonical Problems
 */

#ifndef PATTERN_ANALYSIS_H
#define PATTERN_ANALYSIS_H

#include <stddef.h>
#include <stdint.h>
#include "jitter_analysis.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ─── Constants ─────────────────────────────────────────────────────────── */

/** Maximum PRBS pattern length supported */
#define PRBS_MAX_LENGTH    31

/** Maximum pattern analysis bits */
#define PATTERN_MAX_BITS    16

/** Maximum run-length tracking */
#define RUN_LENGTH_MAX      256

/* ─── L1: PRBS State Structures ─────────────────────────────────────────── */

/**
 * @brief PRBS generator type.
 *
 * Standard PRBS polynomials (primitive polynomials over GF(2)):
 *
 *   PRBS7:  x⁷  + x⁶  + 1                  (period 2⁷ - 1  = 127)
 *   PRBS9:  x⁹  + x⁵  + 1                  (period 2⁹ - 1  = 511)
 *   PRBS11: x¹¹ + x⁹  + 1                  (period 2¹¹ - 1 = 2047)
 *   PRBS15: x¹⁵ + x¹⁴ + 1                  (period 2¹⁵ - 1 = 32767)
 *   PRBS20: x²⁰ + x¹⁷ + 1                  (period 2²⁰ - 1 = 1048575)
 *   PRBS23: x²³ + x¹⁸ + 1                  (period 2²³ - 1 = 8388607)
 *   PRBS31: x³¹ + x²⁸ + 1                  (period 2³¹ - 1 = 2147483647)
 *
 * Reference: ITU-T O.150, O.151, O.153
 */
typedef enum {
    PRBS7  = 7,
    PRBS9  = 9,
    PRBS11 = 11,
    PRBS15 = 15,
    PRBS20 = 20,
    PRBS23 = 23,
    PRBS31 = 31,
} prbs_type_t;

/**
 * @brief Linear Feedback Shift Register (LFSR) state.
 *
 * Implements the standard Galois (modular) LFSR for PRBS generation.
 *
 * XOR taps for each polynomial:
 *   PRBS7:  taps at bits 7, 6
 *   PRBS9:  taps at bits 9, 5
 *   PRBS11: taps at bits 11, 9
 *   PRBS15: taps at bits 15, 14
 *   PRBS23: taps at bits 23, 18
 *   PRBS31: taps at bits 31, 28
 *
 * Reference: Xilinx XAPP884 "PRBS Generation and Detection" (2011)
 */
typedef struct {
    prbs_type_t type;           /**< PRBS type */
    uint32_t    lfsr_state;     /**< Current LFSR state (shift register) */
    uint32_t    seed;           /**< Initial seed value */
    uint64_t    bits_generated; /**< Number of bits generated so far */
    int         polynomial[2];  /**< Tap positions [tap1, tap2] */
    int         length;         /**< LFSR length in bits */
    int         max_run_length; /**< Maximum run length (equals length) */
} prbs_generator_t;

/**
 * @brief Pattern statistics for DDJ analysis.
 *
 * Tracks TIE statistics grouped by the preceding bit pattern.
 *
 * Reference: Li (2008), Section 3.5.1 "Pattern-Dependent Statistics"
 */
typedef struct {
    uint32_t  pattern_value;    /**< Bit pattern as integer (MSB first) */
    int       pattern_length;   /**< Number of bits in pattern */
    double    mean_tie_ps;      /**< Mean TIE for this pattern (ps) */
    double    sigma_tie_ps;     /**< TIE standard deviation for this pattern (ps) */
    uint64_t  occurrence_count; /**< How many times this pattern occurred */
    double    min_tie_ps;       /**< Minimum TIE for this pattern (ps) */
    double    max_tie_ps;       /**< Maximum TIE for this pattern (ps) */
} pattern_stat_t;

/**
 * @brief Inter-Symbol Interference (ISI) kernel.
 *
 * ISI kernel h[n] characterizes how previous bits affect
 * the current bit's timing and amplitude.
 *
 * For linear time-invariant channel:
 *   y[n] = Σ h[k] · x[n-k]
 *
 * Where x[n] ∈ {0, 1} is the transmitted bit and y[n] is the
 * received signal at the sampling instant.
 *
 * Reference: Proakis & Salehi (2008), Section 9.2 "ISI Channel Model"
 */
typedef struct {
    double   kernel[PATTERN_MAX_BITS]; /**< ISI tap weights */
    int      num_taps;                 /**< Number of ISI taps (post-cursor) */
    double   main_cursor;              /**< Main cursor value (h[0]) */
    double   pre_cursor;               /**< Pre-cursor ISI (h[-1]) */
    double   post_cursor_sum;          /**< Sum of post-cursor ISI (Σ h[k>0]) */
    double   isi_margin_loss_db;       /**< Eye closure due to ISI (dB) */
} isi_kernel_t;

/* ─── L5: PRBS Generation ───────────────────────────────────────────────── */

/**
 * @brief Initialize a PRBS generator.
 *
 * Sets up the LFSR with the specified polynomial and seed.
 * The seed MUST be non-zero (all-zeros is a lock-up state for LFSRs).
 *
 * Complexity: O(1)
 *
 * @param gen   PRBS generator to initialize
 * @param type  PRBS type (PRBS7 through PRBS31)
 * @param seed  Initial LFSR seed (non-zero)
 * @return 0 on success, -1 if invalid type or zero seed
 *
 * Reference: ITU-T O.150, Section 2 "PRBS Patterns"
 */
int prbs_generator_init(prbs_generator_t *gen, prbs_type_t type, uint32_t seed);

/**
 * @brief Generate the next bit from a PRBS generator.
 *
 * Advances the LFSR by one step and returns the output bit (0 or 1).
 *
 * Algorithm (Galois LFSR):
 *   output = LFSR[0] (LSB)
 *   feedback = XOR of tapped bits
 *   LFSR >>= 1
 *   LFSR[length-1] = feedback
 *
 * Complexity: O(1)
 */
int prbs_next_bit(prbs_generator_t *gen);

/**
 * @brief Generate N PRBS bits into a byte buffer.
 *
 * Bits are packed MSB first within each byte.
 *
 * Complexity: O(N)
 *
 * @param gen    PRBS generator
 * @param buffer Output byte buffer
 * @param num_bits Number of bits to generate
 * @return Number of bytes written (ceil(num_bits/8))
 */
size_t prbs_generate_bits(prbs_generator_t *gen, uint8_t *buffer,
                           size_t num_bits);

/**
 * @brief Reset PRBS generator to its initial seed.
 *
 * Complexity: O(1)
 */
void prbs_reset(prbs_generator_t *gen);

/**
 * @brief Get the current LFSR state for debugging/synchronization.
 *
 * Complexity: O(1)
 */
uint32_t prbs_get_state(const prbs_generator_t *gen);

/**
 * @brief Detect a PRBS pattern from a received bit stream.
 *
 * Correlates the received bits with locally-generated PRBS patterns
 * to identify which PRBS type is being transmitted.
 *
 * Complexity: O(num_bits · num_prbs_types)
 *
 * @param rx_bits     Received bit sequence
 * @param num_bits    Number of bits
 * @param detected    Output: detected PRBS type
 * @return 0 if pattern detected, -1 if not found
 */
int prbs_detect_pattern(const uint8_t *rx_bits, size_t num_bits,
                         prbs_type_t *detected);

/* ─── L5: Pattern Analysis ──────────────────────────────────────────────── */

/**
 * @brief Extract N-bit patterns from a bit stream and compute statistics.
 *
 * For each unique N-bit pattern found in the bit stream, computes
 * the associated TIE statistics. This is the basis for DDJ analysis.
 *
 * Complexity: O(num_bits · 2^pattern_length)
 *
 * @param bits           Bit sequence
 * @param num_bits       Number of bits
 * @param tie            TIE array (aligned with bit edges)
 * @param num_tie        Number of TIE samples
 * @param pattern_length Pattern length in bits (1-16)
 * @param stats          Output: pattern statistics array (caller-allocated, 2^N)
 * @param max_stats      Maximum number of pattern entries
 * @return Number of patterns with data, or -1 on error
 *
 * Reference: Li (2008), Section 5.8 "Pattern-Based DDJ Analysis"
 */
int pattern_extract_stats(const uint8_t *bits, size_t num_bits,
                           const jitter_tie_t *tie, size_t num_tie,
                           int pattern_length,
                           pattern_stat_t *stats, int max_stats);

/**
 * @brief Compute pattern-dependent jitter by averaging over repeating patterns.
 *
 * For repeating test patterns (not PRBS), the deterministic jitter
 * for each bit position can be directly averaged.
 *
 * Complexity: O(num_repetitions · pattern_length)
 *
 * @param tie              TIE array
 * @param num_tie          Number of TIE measurements
 * @param pattern_length   Pattern length in bits
 * @param ddj_out          Output: DDJ value per bit position (caller-allocated)
 * @return 0 on success, -1 on error
 *
 * Reference: Agilent AN 1449-2, Section 4 "Pattern-Dependent Jitter"
 */
int pattern_ddj_average(const jitter_tie_t *tie, size_t num_tie,
                         int pattern_length, double *ddj_out);

/**
 * @brief Compute ISI kernel from pulse response.
 *
 * Given the system pulse response p(t) sampled at UI intervals,
 * computes the ISI kernel that characterizes how previous bits
 * interfere with the current bit.
 *
 * ISI[n] = p(n · UI) — the sampled pulse response at integer UI offsets.
 *
 * Complexity: O(num_taps)
 *
 * @param pulse_response     Sampled pulse response array
 * @param num_samples        Number of samples in pulse response
 * @param samples_per_ui     Samples per UI
 * @param isi                Output: ISI kernel
 * @return 0 on success, -1 on error
 *
 * Reference: Proakis & Salehi (2008), Section 9.2-1
 * Reference: Johnson & Sethares "Telecommunication Breakdown" (2004), Chap 7
 */
int pattern_isi_kernel(const double *pulse_response, size_t num_samples,
                        double samples_per_ui, isi_kernel_t *isi);

/**
 * @brief Estimate worst-case eye closure from ISI kernel.
 *
 * Worst-case ISI = main_cursor - Σ|h[k]| for all k ≠ 0
 * This gives the minimum eye opening with worst-case bit pattern.
 *
 * Complexity: O(num_taps)
 *
 * @param isi  ISI kernel
 * @return Worst-case eye opening as fraction of main cursor (0 to 1)
 */
double pattern_worst_case_eye(const isi_kernel_t *isi);

/**
 * @brief Analyze run-length distribution in a bit stream.
 *
 * Computes the frequency of consecutive 1's and 0's runs.
 * Important for clock recovery analysis — long runs stress CDR.
 *
 * Complexity: O(num_bits)
 *
 * @param bits           Bit sequence
 * @param num_bits       Number of bits
 * @param run_hist_ones  Output: histogram of 1-run lengths (caller-allocated, RUN_LENGTH_MAX)
 * @param run_hist_zeros Output: histogram of 0-run lengths (caller-allocated, RUN_LENGTH_MAX)
 * @return Maximum run length found
 *
 * Reference: Trischitta & Varma "Jitter in Digital Transmission Systems" (1989), Chap 3
 */
int pattern_run_length_analysis(const uint8_t *bits, size_t num_bits,
                                 uint64_t *run_hist_ones,
                                 uint64_t *run_hist_zeros);

/**
 * @brief Compute the transition density of a bit stream.
 *
 * Transition density = number of 0→1 and 1→0 transitions / total bits
 * Important for CDR design — higher transition density = better clock recovery.
 *
 * Complexity: O(num_bits)
 *
 * @return Transition density (0 to 1)
 */
double pattern_transition_density(const uint8_t *bits, size_t num_bits);

/**
 * @brief Compute the DC balance (ratio of 1's to total bits).
 *
 * DC_balance = count(1) / total_bits
 * 0.5 = perfectly balanced (no DC wander).
 *
 * Complexity: O(num_bits)
 *
 * @return DC balance (0 to 1)
 */
double pattern_dc_balance(const uint8_t *bits, size_t num_bits);

#ifdef __cplusplus
}
#endif

#endif /* PATTERN_ANALYSIS_H */

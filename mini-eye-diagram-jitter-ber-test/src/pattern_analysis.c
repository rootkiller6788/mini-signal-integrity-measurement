/**
 * @file    pattern_analysis.c
 * @brief   PRBS Generation and Pattern-Dependent Analysis — Implementation
 *
 * Implements PRBS generation via LFSR (Linear Feedback Shift Register),
 * pattern extraction for DDJ analysis, ISI kernel estimation,
 * run-length analysis, and bit-stream statistics.
 *
 * PRBS polynomials (primitive over GF(2)):
 *   PRBS7:  G(x) = x⁷ + x⁶ + 1
 *   PRBS9:  G(x) = x⁹ + x⁵ + 1
 *   PRBS11: G(x) = x¹¹ + x⁹ + 1
 *   PRBS15: G(x) = x¹⁵ + x¹⁴ + 1
 *   PRBS23: G(x) = x²³ + x¹⁸ + 1
 *   PRBS31: G(x) = x³¹ + x²⁸ + 1
 *
 * Reference:
 *   - ITU-T O.150, O.151, O.153 "PRBS Patterns for Digital Transmission"
 *   - Xilinx XAPP884 "PRBS Generation and Detection" (2011)
 *   - Li (2008), Section 3.5 "Pattern-Dependent Effects"
 */

#include "pattern_analysis.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

/* ─── L5: PRBS Generation via Galois LFSR ───────────────────────────────── */

int prbs_generator_init(prbs_generator_t *gen, prbs_type_t type, uint32_t seed) {
    if (!gen) return -1;
    if (seed == 0) return -1; /* All-zeros is a lock-up state for LFSRs */

    memset(gen, 0, sizeof(*gen));
    gen->type = type;
    gen->seed = seed;
    gen->lfsr_state = seed;

    switch (type) {
        case PRBS7:
            gen->length = 7;
            gen->polynomial[0] = 7;
            gen->polynomial[1] = 6;
            gen->max_run_length = 7;
            break;
        case PRBS9:
            gen->length = 9;
            gen->polynomial[0] = 9;
            gen->polynomial[1] = 5;
            gen->max_run_length = 9;
            break;
        case PRBS11:
            gen->length = 11;
            gen->polynomial[0] = 11;
            gen->polynomial[1] = 9;
            gen->max_run_length = 11;
            break;
        case PRBS15:
            gen->length = 15;
            gen->polynomial[0] = 15;
            gen->polynomial[1] = 14;
            gen->max_run_length = 15;
            break;
        case PRBS20:
            gen->length = 20;
            gen->polynomial[0] = 20;
            gen->polynomial[1] = 17;
            gen->max_run_length = 20;
            break;
        case PRBS23:
            gen->length = 23;
            gen->polynomial[0] = 23;
            gen->polynomial[1] = 18;
            gen->max_run_length = 23;
            break;
        case PRBS31:
            gen->length = 31;
            gen->polynomial[0] = 31;
            gen->polynomial[1] = 28;
            gen->max_run_length = 31;
            break;
        default:
            return -1;
    }

    /* Ensure seed fits in the register (mask to length bits) */
    if (gen->length < 32) {
        gen->lfsr_state &= (1U << (uint32_t)gen->length) - 1U;
        if (gen->lfsr_state == 0) gen->lfsr_state = 1; /* Avoid lock-up */
    }

    return 0;
}

int prbs_next_bit(prbs_generator_t *gen) {
    if (!gen) return 0;

    /* Galois LFSR:
     *   output = LFSR[0] (LSB) = feedback bit
     *   new_bit = XOR of tapped bits
     *   shift right, new_bit goes to MSB */
    uint32_t state = gen->lfsr_state;
    int len = gen->length;
    int t1 = gen->polynomial[0] - 1; /* 0-indexed tap positions */
    int t2 = gen->polynomial[1] - 1;

    /* Output bit (LSB) */
    int output = state & 1;

    /* Compute feedback = bit[t1] XOR bit[t2] */
    uint32_t bit_t1 = (state >> (uint32_t)t1) & 1U;
    uint32_t bit_t2 = (state >> (uint32_t)t2) & 1U;
    uint32_t feedback = bit_t1 ^ bit_t2;

    /* Shift right by 1, feedback goes to bit (len-1) */
    state >>= 1;
    state |= (feedback << (uint32_t)(len - 1));

    /* Mask to length bits */
    uint32_t mask = (len < 32) ? ((1U << (uint32_t)len) - 1U) : 0xFFFFFFFF;
    state &= mask;

    gen->lfsr_state = state;
    gen->bits_generated++;

    return output;
}

size_t prbs_generate_bits(prbs_generator_t *gen, uint8_t *buffer,
                           size_t num_bits) {
    if (!gen || !buffer || num_bits == 0) return 0;

    size_t num_bytes = (num_bits + 7) / 8;
    memset(buffer, 0, num_bytes);

    for (size_t i = 0; i < num_bits; i++) {
        int bit = prbs_next_bit(gen);
        size_t byte_idx = i / 8;
        int bit_offset = 7 - (int)(i % 8); /* MSB first */
        buffer[byte_idx] |= (uint8_t)(bit << bit_offset);
    }

    return num_bytes;
}

void prbs_reset(prbs_generator_t *gen) {
    if (!gen) return;
    gen->lfsr_state = gen->seed;
    gen->bits_generated = 0;
    /* Re-apply mask */
    if (gen->length < 32) {
        gen->lfsr_state &= (1U << (uint32_t)gen->length) - 1U;
    }
}

uint32_t prbs_get_state(const prbs_generator_t *gen) {
    return gen ? gen->lfsr_state : 0;
}

int prbs_detect_pattern(const uint8_t *rx_bits, size_t num_bits,
                         prbs_type_t *detected) {
    if (!rx_bits || num_bits < 256 || !detected) return -1;

    /* Try each PRBS type and check correlation */
    prbs_type_t types[] = { PRBS7, PRBS9, PRBS11, PRBS15, PRBS20, PRBS23, PRBS31 };
    int num_types = 7;

    int best_type = -1;
    double best_corr = -1.0;

    for (int ti = 0; ti < num_types; ti++) {
        prbs_generator_t gen;
        if (prbs_generator_init(&gen, types[ti], 0x5A5A5A5A) != 0) continue;

        /* Match first few bytes to see if pattern aligns */
        size_t test_bits = num_bits;
        if (test_bits > 10000) test_bits = 10000;

        int matches = 0;
        for (size_t i = 0; i < test_bits; i++) {
            int gen_bit = prbs_next_bit(&gen);
            size_t byte_idx = i / 8;
            int bit_offset = 7 - (int)(i % 8);
            int rx_bit = (rx_bits[byte_idx] >> bit_offset) & 1;
            if (gen_bit == rx_bit) matches++;
        }

        double corr = (double)matches / (double)test_bits;
        if (corr > best_corr) {
            best_corr = corr;
            best_type = ti;
        }
    }

    if (best_corr > 0.95 && best_type >= 0) {
        *detected = types[best_type];
        return 0;
    }

    return -1;
}

/* ─── L5: Pattern Statistics Extraction ─────────────────────────────────── */

int pattern_extract_stats(const uint8_t *bits, size_t num_bits,
                           const jitter_tie_t *tie, size_t num_tie,
                           int pattern_length,
                           pattern_stat_t *stats, int max_stats) {
    if (!bits || !tie || !stats || num_bits < 4 || pattern_length < 2
        || pattern_length > 16 || max_stats < 1) return -1;

    int num_patterns = 1 << pattern_length;
    if (num_patterns > max_stats) return -1;

    /* Initialize pattern stats */
    memset(stats, 0, (size_t)max_stats * sizeof(pattern_stat_t));

    /* Allocate accumulation arrays */
    double *sum_tie = calloc((size_t)num_patterns, sizeof(double));
    double *sum_tie_sq = calloc((size_t)num_patterns, sizeof(double));
    uint64_t *counts = calloc((size_t)num_patterns, sizeof(uint64_t));
    double *min_tie = malloc((size_t)num_patterns * sizeof(double));
    double *max_tie = malloc((size_t)num_patterns * sizeof(double));

    if (!sum_tie || !sum_tie_sq || !counts || !min_tie || !max_tie) {
        free(sum_tie); free(sum_tie_sq); free(counts);
        free(min_tie); free(max_tie);
        return -1;
    }

    for (int p = 0; p < num_patterns; p++) {
        min_tie[p] = 1e300;
        max_tie[p] = -1e300;
    }

    /* Scan bit stream and accumulate TIE per pattern.
     * Pattern = bits[i-pattern_length ... i-1] mapped to integer. */
    size_t max_i = num_bits;
    if (max_i > num_tie) max_i = num_tie;
    if (max_i > num_tie + (size_t)pattern_length)
        max_i = num_tie + (size_t)pattern_length;
    if (max_i > num_bits) max_i = num_bits;

    for (size_t i = (size_t)pattern_length; i < max_i && i < num_tie; i++) {
        /* Build pattern from preceding bits */
        int pattern = 0;
        for (int b = 0; b < pattern_length; b++) {
            size_t bi = i - pattern_length + (size_t)b;
            size_t byte_idx = bi / 8;
            int bit_offset = 7 - (int)(bi % 8);
            int bit = (bits[byte_idx] >> bit_offset) & 1;
            pattern = (pattern << 1) | bit;
        }

        double t_val = tie[i].tie_value_ps;
        sum_tie[pattern] += t_val;
        sum_tie_sq[pattern] += t_val * t_val;
        counts[pattern]++;
        if (t_val < min_tie[pattern]) min_tie[pattern] = t_val;
        if (t_val > max_tie[pattern]) max_tie[pattern] = t_val;
    }

    /* Fill output statistics */
    for (int p = 0; p < num_patterns && p < max_stats; p++) {
        stats[p].pattern_value  = (uint32_t)p;
        stats[p].pattern_length = pattern_length;
        stats[p].occurrence_count = counts[p];

        if (counts[p] >= 2) {
            double mean = sum_tie[p] / (double)counts[p];
            double var = (sum_tie_sq[p]
                         - sum_tie[p] * sum_tie[p] / (double)counts[p])
                         / ((double)counts[p] - 1.0);
            stats[p].mean_tie_ps  = mean;
            stats[p].sigma_tie_ps = (var > 0.0) ? sqrt(var) : 0.0;
            stats[p].min_tie_ps   = min_tie[p];
            stats[p].max_tie_ps   = max_tie[p];
        }
    }

    free(sum_tie); free(sum_tie_sq); free(counts);
    free(min_tie); free(max_tie);

    return num_patterns;
}

/* ─── L5: Pattern-Dependent DDJ ─────────────────────────────────────────── */

int pattern_ddj_average(const jitter_tie_t *tie, size_t num_tie,
                         int pattern_length, double *ddj_out) {
    if (!tie || num_tie < 10 || pattern_length < 2 || !ddj_out) return -1;

    /* For a repeating pattern of length L, DDJ is periodic.
     * Average TIE over each group of L bits to extract DDJ. */
    int n_groups = (int)num_tie / pattern_length;
    if (n_groups < 2) return -1;

    memset(ddj_out, 0, (size_t)pattern_length * sizeof(double));

    for (int pos = 0; pos < pattern_length; pos++) {
        double sum = 0.0;
        int count = 0;
        for (int g = 0; g < n_groups; g++) {
            size_t idx = (size_t)(g * pattern_length + pos);
            if (idx < num_tie) {
                sum += tie[idx].tie_value_ps;
                count++;
            }
        }
        if (count > 0) {
            ddj_out[pos] = sum / (double)count;
        }
    }

    return pattern_length;
}

/* ─── L5: ISI Kernel ────────────────────────────────────────────────────── */

int pattern_isi_kernel(const double *pulse_response, size_t num_samples,
                        double samples_per_ui, isi_kernel_t *isi) {
    if (!pulse_response || num_samples < 10 || samples_per_ui <= 0.0
        || !isi) return -1;

    memset(isi, 0, sizeof(*isi));

    /* Sample the pulse response at integer UI offsets.
     * Main cursor = pulse_response sampled at peak.
     * Pre-cursor = pulse_response at -1 UI.
     * Post-cursors = pulse_response at +1, +2, ... UI */
    int spui = (int)samples_per_ui;
    if (spui < 1) spui = 1;

    /* Find peak (main cursor) */
    double peak = pulse_response[0];
    int peak_idx = 0;
    for (size_t i = 1; i < num_samples; i++) {
        if (fabs(pulse_response[i]) > fabs(peak)) {
            peak = pulse_response[i];
            peak_idx = (int)i;
        }
    }

    isi->main_cursor = peak;
    isi->num_taps = 7;
    if (isi->num_taps > PATTERN_MAX_BITS) isi->num_taps = PATTERN_MAX_BITS;

    /* Pre-cursor: sample at peak_idx - spui */
    int pre_idx = peak_idx - spui;
    if (pre_idx >= 0 && pre_idx < (int)num_samples) {
        isi->pre_cursor = pulse_response[pre_idx];
    }

    /* Post-cursors: sample at peak_idx + k*spui for k=1,2,... */
    double post_sum = 0.0;
    for (int k = 1; k <= isi->num_taps; k++) {
        int idx = peak_idx + k * spui;
        if (idx >= 0 && idx < (int)num_samples) {
            isi->kernel[k - 1] = pulse_response[idx];
            if (k > 1) post_sum += fabs(pulse_response[idx]); /* h[k] for k>1 */
        }
    }
    isi->post_cursor_sum = post_sum;

    /* ISI margin loss:
     * Eye closure = Σ|h[k]| for k ≠ 0 (relative to main cursor) */
    double total_isi = fabs(isi->pre_cursor);
    for (int k = 0; k < isi->num_taps; k++) {
        total_isi += fabs(isi->kernel[k]);
    }
    if (fabs(isi->main_cursor) > 1e-15) {
        isi->isi_margin_loss_db = -20.0 * log10(1.0 - total_isi
                                                 / fabs(isi->main_cursor));
    }

    return 0;
}

double pattern_worst_case_eye(const isi_kernel_t *isi) {
    if (!isi || fabs(isi->main_cursor) < 1e-15) return 0.0;

    double total_isi = fabs(isi->pre_cursor);
    for (int k = 0; k < isi->num_taps; k++) {
        total_isi += fabs(isi->kernel[k]);
    }

    double eye = 1.0 - total_isi / fabs(isi->main_cursor);
    return (eye > 0.0) ? eye : 0.0;
}

/* ─── L5: Run-Length and Bit Statistics ─────────────────────────────────── */

int pattern_run_length_analysis(const uint8_t *bits, size_t num_bits,
                                 uint64_t *run_hist_ones,
                                 uint64_t *run_hist_zeros) {
    if (!bits || num_bits < 2 || !run_hist_ones || !run_hist_zeros) return -1;

    memset(run_hist_ones, 0, RUN_LENGTH_MAX * sizeof(uint64_t));
    memset(run_hist_zeros, 0, RUN_LENGTH_MAX * sizeof(uint64_t));

    int max_run = 0;
    int current_run = 1;
    int prev_bit = -1;

    for (size_t i = 0; i < num_bits; i++) {
        size_t byte_idx = i / 8;
        int bit_offset = 7 - (int)(i % 8);
        int bit = (bits[byte_idx] >> bit_offset) & 1;

        if (bit == prev_bit) {
            current_run++;
        } else {
            /* End of run */
            if (prev_bit >= 0 && current_run < RUN_LENGTH_MAX) {
                if (prev_bit == 1) run_hist_ones[current_run]++;
                else run_hist_zeros[current_run]++;
            }
            if (current_run > max_run) max_run = current_run;
            current_run = 1;
            prev_bit = bit;
        }
    }

    /* Final run */
    if (prev_bit >= 0 && current_run < RUN_LENGTH_MAX) {
        if (prev_bit == 1) run_hist_ones[current_run]++;
        else run_hist_zeros[current_run]++;
    }
    if (current_run > max_run) max_run = current_run;

    return max_run;
}

double pattern_transition_density(const uint8_t *bits, size_t num_bits) {
    if (!bits || num_bits < 2) return 0.0;

    size_t transitions = 0;
    int prev_bit = -1;

    for (size_t i = 0; i < num_bits; i++) {
        size_t byte_idx = i / 8;
        int bit_offset = 7 - (int)(i % 8);
        int bit = (bits[byte_idx] >> bit_offset) & 1;

        if (prev_bit >= 0 && bit != prev_bit) {
            transitions++;
        }
        prev_bit = bit;
    }

    return (double)transitions / (double)(num_bits - 1);
}

double pattern_dc_balance(const uint8_t *bits, size_t num_bits) {
    if (!bits || num_bits == 0) return 0.0;

    size_t ones = 0;
    for (size_t i = 0; i < num_bits; i++) {
        size_t byte_idx = i / 8;
        int bit_offset = 7 - (int)(i % 8);
        ones += (bits[byte_idx] >> bit_offset) & 1;
    }

    return (double)ones / (double)num_bits;
}

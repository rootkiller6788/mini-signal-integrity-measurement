/**
 * @file    ber_test.c
 * @brief   Bit Error Rate Measurement — Implementation
 *
 * Implements BER measurement, Q-factor conversion, bathtub curve
 * construction/extrapolation, BER confidence intervals, and BER contours.
 *
 * Key theorems implemented (L4):
 *   BER = 0.5 · erfc(Q/√2)
 *   Q   = √2 · erfcinv(2·BER)
 *   TJ(BER) = 2·Q_BER·σ_RJ + DJ_δδ
 *
 * Used in compliance testing for: PCIe, USB, Ethernet, Fibre Channel.
 *
 * Reference:
 *   - Proakis & Salehi "Digital Communications" (2008), Chap 4
 *   - Agilent AN 1399: "BER Measurement with Confidence"
 *   - PCI Express Base Specification 5.0
 *   - USB 3.2 Specification
 *   - IEEE 802.3 (Ethernet)
 */

#include "ber_test.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

/* ─── L5: erfc(x) — Rational Chebyshev Approximation ────────────────────── */

/**
 * @brief Compute erfc(x) — complementary error function.
 *
 * erfc(x) = 1 - erf(x) = (2/√π) ∫_x^∞ exp(-t²) dt
 *
 * Delegates to the system's C99 math library erfc() which provides
 * full double-precision accuracy.
 *
 * Reference: ISO C99 §7.12.8.2, Abramowitz & Stegun (1964), Section 7.1
 */
double ber_erfc(double x) {
    return erfc(x);
}

/* ─── L5: erfcinv(y) — Inverse Complementary Error Function ─────────────── */

/**
 * @brief Compute erfcinv(y) — inverse complementary error function.
 *
 * Uses Newton's method with the system erfc for accuracy.
 * Initial guess from asymptotic formula, then Newton refinement.
 *
 * Algorithm:
 *   If y ≥ 2: erfcinv → -∞, return large negative
 *   If y ≤ 0: erfcinv → +∞, return large positive
 *   Use symmetry: erfcinv(y) = -erfcinv(2-y) for y > 1
 *   Newton: x_{k+1} = x_k + (erfc(x_k) - y) / (2/√π · exp(-x_k²))
 *
 * Convergence: ~5 iterations to 1e-15 accuracy.
 *
 * Reference: Giles (2016), "Approximating the erfcinv function"
 * Reference: Press et al., Numerical Recipes (2007), Section 6.2
 */
double ber_erfcinv(double y) {
    if (y >= 2.0) return -1e300;
    if (y <= 0.0) return 1e300;
    if (y > 1.0) {
        return -ber_erfcinv(2.0 - y);
    }

    /* Initial guess using approximate formula */
    double x0;
    if (y < 0.05) {
        /* Tail: asymptotic: x ≈ sqrt(-ln(y·√π)) */
        double w = -log(y * sqrt(M_PI));
        x0 = sqrt(w - 0.5 * log(w));
    } else if (y > 0.95) {
        /* Near 0: erfcinv(1-ε) ≈ 0 */
        x0 = 0.0;
    } else {
        /* Central: linear approximation */
        x0 = 1.1283791670955126 * (y - 0.5) / 1.0;
    }

    /* Newton refinement: x_{k+1} = x_k + (erfc(x_k) - y) / (2/√π · exp(-x²)) */
    for (int iter = 0; iter < 20; iter++) {
        double erfc_x = erfc(x0);
        double err = erfc_x - y;
        if (fabs(err) < 1e-15) break;
        double deriv = -2.0 / sqrt(M_PI) * exp(-x0 * x0);
        double dx = err / deriv;
        x0 -= dx;
        if (fabs(dx) < 1e-15 * fabs(x0)) break;
    }

    return (x0 >= 0.0) ? x0 : 0.0;
}

/* ─── L5: Alternative erfc Implementations (Educational) ────────────────── */

double ber_erfc_series(double x, int n_terms) {
    /* Educational implementation: Taylor series for erf, then erfc = 1 - erf.
     * For comparison with the accurate system erfc. */
    double absx = fabs(x);
    if (absx > 6.0) return erfc(x); /* Fall back to system erfc for large x */

    /* Series: erf(x) = (2/√π) · Σ (-1)^n · x^(2n+1) / (n! · (2n+1)) */
    double sum = 0.0;
    double term = absx;
    for (int n = 0; n < n_terms; n++) {
        sum += term / (2.0 * (double)n + 1.0);
        term *= -absx * absx / ((double)n + 1.0);
        if (fabs(term / (2.0 * (double)(n + 1) + 1.0)) < 1e-16) break;
    }
    double erf_x = 2.0 / sqrt(M_PI) * sum;
    double result = 1.0 - erf_x;
    return (x < 0.0) ? 2.0 - result : result;
}

double ber_erfc_contfrac(double x) {
    /* Educational implementation: continued fraction.
     * For comparison with the accurate system erfc.
     *
     * Continued fraction (Laplace):
     *   erfc(x) = exp(-x²) / (x·√π) · K(1, v, 2v, 3v, ...)
     *   where v = 1/(2x²)
     *
     * Reference: Abramowitz & Stegun, Eq. 7.1.14
     */
    if (x <= 0.0) return 2.0 - ber_erfc_contfrac(-x);
    if (x > 27.0) return 0.0;
    if (x < 0.5) return erfc(x); /* CF converges poorly for small x */

    double v = 0.5 / (x * x);
    int n_terms = 20;

    /* Evaluate continued fraction from bottom */
    double f = 1.0;
    for (int i = n_terms; i >= 1; i--) {
        f = 1.0 + (double)i * v / f;
    }
    f = 1.0 / f;

    return exp(-x * x) / (x * sqrt(M_PI)) * f;
}

/* ─── L1: BER Computation ───────────────────────────────────────────────── */

double ber_compute(uint64_t error_count, uint64_t total_bits) {
    if (total_bits == 0) return 0.5; /* Undefined, return worst case */
    if (error_count > total_bits) return 0.5;
    return (double)error_count / (double)total_bits;
}

/* ─── L4: Q-factor ↔ BER Conversion ─────────────────────────────────────── */

double ber_q_to_ber(double q_factor) {
    if (q_factor <= 0.0) return 0.5;
    return 0.5 * ber_erfc(q_factor / sqrt(2.0));
}

double ber_ber_to_q(double ber) {
    if (ber <= 0.0) return 1000.0;  /* Infinite Q */
    if (ber >= 0.5) return 0.0;
    return sqrt(2.0) * ber_erfcinv(2.0 * ber);
}

/* ─── L5: Bathtub Curve Construction ────────────────────────────────────── */

int ber_bathtub_curve_build(const jitter_tie_t *tie, size_t num_tie,
                             double ui_ps, int num_points,
                             bathtub_curve_t *curve) {
    if (!tie || num_tie < 100 || ui_ps <= 0.0 || num_points < 10
        || !curve) return -1;

    memset(curve, 0, sizeof(*curve));
    curve->num_points = num_points;
    curve->ui_width_ps = ui_ps;

    /* Allocate arrays */
    curve->time_offsets_ui = malloc((size_t)num_points * sizeof(double));
    curve->ber_values       = malloc((size_t)num_points * sizeof(double));
    curve->q_values         = malloc((size_t)num_points * sizeof(double));

    if (!curve->time_offsets_ui || !curve->ber_values || !curve->q_values) {
        ber_bathtub_curve_free(curve);
        return -1;
    }

    /* For each time offset t from -0.5 UI to +0.5 UI (relative to eye center),
     * compute the BER = P(TIE > |t|). This is the probability that a
     * sampling instant at offset t sees a bit error. */
    double half_ui = ui_ps / 2.0;

    /* Sort TIE values for efficient CDF computation */
    double *tie_sorted = malloc(num_tie * sizeof(double));
    if (!tie_sorted) {
        ber_bathtub_curve_free(curve);
        return -1;
    }

    for (size_t i = 0; i < num_tie; i++) {
        tie_sorted[i] = tie[i].tie_value_ps;
    }

    /* Simple sort for CDF */
    for (size_t i = 0; i < num_tie; i++) {
        for (size_t j = i + 1; j < num_tie; j++) {
            if (tie_sorted[j] < tie_sorted[i]) {
                double tmp = tie_sorted[i];
                tie_sorted[i] = tie_sorted[j];
                tie_sorted[j] = tmp;
            }
        }
    }

    curve->ber_min = 1.0;
    curve->ber_max = 0.0;

    for (int i = 0; i < num_points; i++) {
        /* Time offset from center, symmetric bathtub */
        double t_offset = -half_ui + 2.0 * half_ui * (double)i
                          / ((double)num_points - 1.0);
        curve->time_offsets_ui[i] = t_offset / ui_ps;

        /* BER(t) = P(TIE < t_left) + P(TIE > t_right) */
        double t_left  = -half_ui + t_offset;
        double t_right =  half_ui + t_offset;

        /* Count of TIE samples exceeding bounds */
        size_t count = 0;
        for (size_t j = 0; j < num_tie; j++) {
            if (tie_sorted[j] < t_left || tie_sorted[j] > t_right) count++;
        }
        double ber = (double)count / (double)num_tie;
        if (ber < 0.5 / (double)num_tie) ber = 0.5 / (double)num_tie;

        curve->ber_values[i] = ber;
        curve->q_values[i] = (ber > 0.0 && ber < 0.5)
                              ? ber_ber_to_q(ber) : 0.0;

        if (ber < curve->ber_min) curve->ber_min = ber;
        if (ber > curve->ber_max) curve->ber_max = ber;
    }

    free(tie_sorted);

    /* Estimate eye opening at BER=1e-12 */
    curve->left_opening_ui  = ber_bathtub_extrapolate(curve, 1e-12);
    curve->right_opening_ui = curve->left_opening_ui;
    curve->total_opening_ui = 2.0 * curve->left_opening_ui;

    return 0;
}

double ber_bathtub_extrapolate(const bathtub_curve_t *curve,
                                double target_ber) {
    if (!curve || curve->num_points < 10 || target_ber <= 0.0) return 0.0;

    /* Find the deepest measured BER point (minimum in the bathtub) */
    int min_idx = 0;
    double min_ber = curve->ber_values[0];
    for (int i = 1; i < curve->num_points; i++) {
        if (curve->ber_values[i] < min_ber) {
            min_ber = curve->ber_values[i];
            min_idx = i;
        }
    }

    if (min_ber >= target_ber) {
        /* Already measured deep enough */
        double left_edge = 0.0;
        /* Find leftmost point where BER = target_ber */
        for (int i = 0; i < min_idx; i++) {
            if (curve->ber_values[i] >= target_ber
                && curve->time_offsets_ui[i] < 0.0) {
                left_edge = -curve->time_offsets_ui[i];
            }
        }
        return left_edge;
    }

    /* Extrapolate: fit Dual-Dirac model to bathtub curve tails.
     * BER(t) ≈ 0.5 · erfc((|t| - t0) / (√2 · σ))
     * where t0 = DJ_pp/2 and σ = RJ_sigma
     *
     * Take two points on the left bathtub slope and solve for σ and t0.
     */
    /* Find points on the left side of the bathtub (negative time, ascending BER) */
    int idx1 = -1, idx2 = -1;
    for (int i = 0; i < curve->num_points; i++) {
        if (curve->time_offsets_ui[i] < -0.1
            && curve->ber_values[i] > 1e-8
            && curve->ber_values[i] < 0.1) {
            if (idx1 < 0) { idx1 = i; continue; }
            if (idx2 < 0) { idx2 = i; break; }
        }
    }

    if (idx1 < 0 || idx2 < 0) {
        /* Fall back: use simple extrapolation based on Gaussian assumption */
        /* BER(t) ∝ exp(-t²/(2σ²)) → linear in log(BER) vs t² */
        double sum_x = 0.0, sum_y = 0.0, sum_xx = 0.0, sum_xy = 0.0;
        int n = 0;

        for (int i = 0; i < curve->num_points; i++) {
            double t = fabs(curve->time_offsets_ui[i]);
            double ber = curve->ber_values[i];
            if (ber > 1e-10 && ber < 1e-2 && t < 0.4) {
                double x = t * t;
                double y = log10(ber);
                sum_x += x;
                sum_y += y;
                sum_xx += x * x;
                sum_xy += x * y;
                n++;
            }
        }

        if (n >= 3) {
            double slope = (n * sum_xy - sum_x * sum_y)
                           / (n * sum_xx - sum_x * sum_x);
            /* BER ∝ 10^(slope · t²)
             * t_at_BER = sqrt((log10(target_ber) - intercept) / slope) */
            double intercept = (sum_y - slope * sum_x) / (double)n;
            double t2_target = (log10(target_ber) - intercept) / slope;
            if (t2_target > 0.0) return sqrt(t2_target);
        }
        return 0.1; /* Conservative estimate */
    }

    /* Solve for σ and t0 using two BER points on the bathtub slope */
    double t1 = fabs(curve->time_offsets_ui[idx1]);
    double t2 = fabs(curve->time_offsets_ui[idx2]);
    double q1 = ber_ber_to_q(curve->ber_values[idx1]);
    double q2 = ber_ber_to_q(curve->ber_values[idx2]);

    /* t1 = t0 + q1·σ, t2 = t0 + q2·σ */
    double sigma = (t2 - t1) / (q2 - q1);
    double t0 = t1 - q1 * sigma;

    if (sigma <= 0.0 || t0 < 0.0) return 0.0;

    /* t at target BER: t_target = t0 + Q_target · σ */
    double q_target = ber_ber_to_q(target_ber);
    double t_target = t0 + q_target * sigma;

    /* Return eye opening at target BER (half opening, one side) */
    return (t_target > 0.0 && t_target < 0.5) ? t_target : 0.1;
}

void ber_bathtub_curve_free(bathtub_curve_t *curve) {
    if (!curve) return;
    free(curve->time_offsets_ui);
    free(curve->ber_values);
    free(curve->q_values);
    memset(curve, 0, sizeof(*curve));
}

/* ─── L5: BER Confidence Interval ───────────────────────────────────────── */

void ber_confidence_interval(uint64_t error_count, uint64_t total_bits,
                              double confidence,
                              double *lower, double *upper) {
    if (!lower || !upper) return;

    if (total_bits == 0) {
        *lower = 0.0;
        *upper = 0.5;
        return;
    }

    double p = (double)error_count / (double)total_bits;

    /* Wilson score interval — suitable for low error counts.
     * Reference: Wilson, E.B. (1927), "Probable Inference",
     *            J. Amer. Statist. Assoc. 22, pp. 209-212.
     */
    double z = 1.96; /* For 95% confidence (default approximation) */
    if (confidence >= 0.99) z = 2.576;
    else if (confidence >= 0.90) z = 1.645;
    else if (confidence >= 0.80) z = 1.282;

    double n = (double)total_bits;
    double z2 = z * z;

    double denominator = 1.0 + z2 / n;
    double center = (p + z2 / (2.0 * n)) / denominator;
    double margin = z * sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
                    / denominator;

    *lower = center - margin;
    *upper = center + margin;

    if (*lower < 0.0) *lower = 0.0;
    if (*upper > 0.5) *upper = 0.5;

    /* For zero errors: upper bound = 1 - CL^(1/N) */
    if (error_count == 0) {
        *lower = 0.0;
        *upper = 1.0 - pow(1.0 - confidence, 1.0 / (double)total_bits);
    }
}

uint64_t ber_required_bits(double target_ber, double confidence,
                            int allowed_errors) {
    if (target_ber <= 0.0 || target_ber >= 0.5) return 0;
    if (confidence <= 0.0 || confidence >= 1.0) return 0;

    if (allowed_errors == 0) {
        /* Zero-error testing: N = -ln(1 - CL) / BER */
        return (uint64_t)ceil(-log(1.0 - confidence) / target_ber);
    }

    /* For allowed_errors > 0, use Chi-square approximation:
     * N ≈ χ²_{1-CL}(2·E+2) / (2·BER)
     * Simplified: N ≈ (E + 1) / (BER · (1-CL)) for large N */
    double z = 1.96;
    if (confidence >= 0.99) z = 2.576;
    else if (confidence >= 0.90) z = 1.645;

    double p = target_ber;
    double e = (double)allowed_errors;
    double n = (z * z * (1.0 - p) / p + e / p);
    return (uint64_t)ceil(n);
}

double ber_test_duration_sec(uint64_t required_bits, double data_rate_gbps) {
    if (data_rate_gbps <= 0.0) return 1e300;
    double bps = data_rate_gbps * 1e9;
    return (double)required_bits / bps;
}

int ber_test_compare(const uint8_t *tx_bits, const uint8_t *rx_bits,
                      size_t num_bits, ber_result_t *result) {
    if (!tx_bits || !rx_bits || num_bits == 0 || !result) return -1;

    memset(result, 0, sizeof(*result));

    uint64_t error_count = 0;
    for (size_t i = 0; i < num_bits; i++) {
        size_t byte_idx = i / 8;
        uint8_t bit_offset = (uint8_t)(7 - (i % 8));
        uint8_t tx_bit = (tx_bits[byte_idx] >> bit_offset) & 1;
        uint8_t rx_bit = (rx_bits[byte_idx] >> bit_offset) & 1;
        if (tx_bit != rx_bit) error_count++;
    }

    result->total_bits  = num_bits;
    result->error_count = error_count;
    result->ber_measured = (double)error_count / (double)num_bits;
    result->q_measured   = ber_ber_to_q(result->ber_measured);

    /* Default 95% confidence */
    ber_confidence_interval(error_count, num_bits, 0.95,
                             &result->ber_lower, &result->ber_upper);
    result->confidence = 0.95;

    return 0;
}

/* ─── L5: BER Contour ───────────────────────────────────────────────────── */

int ber_contour_generate(const eye_diagram_histogram_t *hist,
                          const eye_diagram_config_t *config,
                          int nx, int ny,
                          ber_contour_t *contour) {
    if (!hist || !config || !contour || nx < 2 || ny < 2) return -1;

    memset(contour, 0, sizeof(*contour));
    contour->nx = nx;
    contour->ny = ny;

    contour->time_grid    = malloc((size_t)nx * sizeof(double));
    contour->voltage_grid = malloc((size_t)ny * sizeof(double));
    contour->ber_contour  = malloc((size_t)(nx * ny) * sizeof(double));

    if (!contour->time_grid || !contour->voltage_grid
        || !contour->ber_contour) {
        ber_contour_free(contour);
        return -1;
    }

    /* Set up grid */
    for (int i = 0; i < nx; i++) {
        contour->time_grid[i] = (double)i / (double)(nx - 1);
    }
    for (int j = 0; j < ny; j++) {
        contour->voltage_grid[j] = config->histogram_v_min_mv
            + (config->histogram_v_max_mv - config->histogram_v_min_mv)
              * (double)j / (double)(ny - 1);
    }

    /* For each grid point, estimate BER from histogram.
     * BER at (t, v) = P(sample at this (t,v) would cause an error)
     * ≈ (count_near_zero_for_1 + count_near_one_for_0) / total_samples */
    contour->ber_min = 0.5;
    contour->ber_max = 0.0;

    double v_mid = (config->histogram_v_min_mv + config->histogram_v_max_mv)
                   / 2.0;

    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            /* Estimate BER at this sampling point:
             * For voltage > v_mid: errors from '0' bits (voltage should be low)
             * For voltage < v_mid: errors from '1' bits (voltage should be high) */
            double v = contour->voltage_grid[j];
            uint64_t errors = 0;
            uint64_t total_near = 0;

            /* Look at histogram bins near this (t,v) */
            int ix_center = (int)((double)i / (double)nx * (double)hist->nx);
            int iy_center = (int)((double)j / (double)ny * (double)hist->ny);

            for (int dix = -1; dix <= 1; dix++) {
                for (int diy = -1; diy <= 1; diy++) {
                    int ix = ix_center + dix;
                    int iy = iy_center + diy;
                    if (ix >= 0 && ix < hist->nx && iy >= 0 && iy < hist->ny) {
                        uint64_t c = hist->bins[ix][iy];
                        total_near += c;
                        /* Simple error model: 'wrong side' of threshold */
                        double bin_v = (hist->y_edges[iy] + hist->y_edges[iy + 1]) / 2.0;
                        if ((v > v_mid && bin_v < v_mid)
                            || (v < v_mid && bin_v > v_mid)) {
                            errors += c;
                        }
                    }
                }
            }

            double ber = (total_near > 0)
                         ? (double)errors / (double)total_near : 0.5;
            contour->ber_contour[j * nx + i] = ber;

            if (ber < contour->ber_min) contour->ber_min = ber;
            if (ber > contour->ber_max) contour->ber_max = ber;
        }
    }

    return 0;
}

void ber_contour_free(ber_contour_t *contour) {
    if (!contour) return;
    free(contour->time_grid);
    free(contour->voltage_grid);
    free(contour->ber_contour);
    memset(contour, 0, sizeof(*contour));
}

/* ─── Report ────────────────────────────────────────────────────────────── */

int ber_report(const ber_result_t *result, char *buffer, size_t buf_size) {
    if (!result || !buffer || buf_size == 0) return 0;

    return snprintf(buffer, buf_size,
        "══════ BER Test Report ══════\n"
        "  BER Measured:    %12.3e\n"
        "  Total Bits:      %12llu\n"
        "  Error Count:     %12llu\n"
        "  BER Lower (95%%):  %12.3e\n"
        "  BER Upper (95%%):  %12.3e\n"
        "  Q-Factor:        %12.2f\n"
        "════════════════════════════\n",
        result->ber_measured,
        (unsigned long long)result->total_bits,
        (unsigned long long)result->error_count,
        result->ber_lower,
        result->ber_upper,
        result->q_measured
    );
}

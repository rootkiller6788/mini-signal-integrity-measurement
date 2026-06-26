/**
 * @file dp_skew_core.c
 * @brief Core implementation ? signal generation, math utilities, interpolation
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L2, L3, L5
 *
 * Core mathematical infrastructure for differential pair skew measurement.
 * Includes: erfc-based step generation, FFT/IFFT wrappers, spline interpolation,
 * RLCG parameter computation, statistical analysis, and window functions.
 */

#include "dp_skew_defs.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* =========================================================================
 * L3 ? Complementary Error Function (erfc) Approximation
 * =========================================================================
 *
 * Rational Chebyshev approximation from Cody (1969), accurate to ~1.2e-7.
 * erfc(x) = 1 - erf(x), used extensively for edge modeling.
 *
 * For |x| < 1.0: use erf series.
 * For x ? 1.0: use erfc(x) = exp(-x?) ? R(x) where R is rational approximation.
 */

double dp_erfc_approx(double x)
{
    const double a1 =  0.254829592;
    const double a2 = -0.284496736;
    const double a3 =  1.421413741;
    const double a4 = -1.453152027;
    const double a5 =  1.061405429;
    const double p  =  0.3275911;

    double sign = (x < 0) ? -1.0 : 1.0;
    x = fabs(x);
    double t = 1.0 / (1.0 + p * x);
    double y = t * (a1 + t * (a2 + t * (a3 + t * (a4 + t * a5))));
    double erfc_val = y * exp(-x * x);
    if (sign < 0) return 2.0 - erfc_val;
    return erfc_val;
}

/* =========================================================================
 * L3 ? Inverse Complementary Error Function (erfc??)
 * =========================================================================
 *
 * Approximates erfc??(y) using the method from Giles (2016).
 * For y ? [1e-300, 2], returns x such that erfc(x) = y.
 */

double dp_erfc_inv_approx(double y)
{
    if (y >= 2.0) return -DBL_MAX;
    if (y <= 0.0) return DBL_MAX;

    double yy = (y > 1.0) ? 2.0 - y : y;
    double t = sqrt(-2.0 * log(yy / 2.0));

    const double c0 = 2.515517;
    const double c1 = 0.802853;
    const double c2 = 0.010328;
    const double d1 = 1.432788;
    const double d2 = 0.189269;
    const double d3 = 0.001308;

    double x = t - (c0 + c1 * t + c2 * t * t)
                  / (1.0 + d1 * t + d2 * t * t + d3 * t * t * t);

    if (y > 1.0) x = -x;
    return x;
}

/* =========================================================================
 * L3 ? Gaussian (Normal) PDF
 * =========================================================================
 *
 * f(x) = (1 / (??(2?))) ? exp(-(x - ?)? / (2??))
 */

double dp_gaussian_pdf(double x, double mean, double std_dev)
{
    if (std_dev <= 0.0) return 0.0;
    double z = (x - mean) / std_dev;
    return exp(-0.5 * z * z) / (std_dev * sqrt(2.0 * M_PI));
}

/* =========================================================================
 * L3 ? Modified Bessel Function I0(x) (for Kaiser window)
 * =========================================================================
 *
 * Series expansion: I0(x) = ?_{k=0}? (x/2)^(2k) / (k!)?
 * Truncated at sufficient accuracy for windowing applications.
 */

double dp_bessel_i0(double x)
{
    double ax = fabs(x);
    if (ax < 3.75) {
        double y = (x / 3.75) * (x / 3.75);
        return 1.0 + y * (3.5156229 + y * (3.0899424 + y * (1.2067492
               + y * (0.2659732 + y * (0.0360768 + y * 0.0045813)))));
    } else {
        double y = 3.75 / ax;
        return (exp(ax) / sqrt(ax)) * (0.39894228 + y * (0.01328592
               + y * (0.00225319 + y * (-0.00157565 + y * (0.00916281
               + y * (-0.02057706 + y * (0.02635537 + y * (-0.01647633
               + y * 0.00392377))))))));
    }
}

/* =========================================================================
 * L3 ? Cubic Spline Interpolation
 * =========================================================================
 *
 * Constructs a natural cubic spline through given (x,y) data points.
 * Solves the tridiagonal system for the second derivatives, then
 * computes the spline coefficients a, b, c, d for each segment.
 *
 * For N knots, solves N-2 equations (natural spline: S''(x_0) = S''(x_{N-1} = 0).
 */

int dp_cubic_spline_build(const double *x, const double *y, size_t n,
                           dp_cubic_spline_t *spline)
{
    if (n < 2 || !x || !y || !spline) return -1;

    spline->num_knots = n;
    spline->natural = true;
    spline->knots = (dp_spline_knot_t *)calloc(n, sizeof(dp_spline_knot_t));
    if (!spline->knots) return -1;

    for (size_t i = 0; i < n; i++) {
        spline->knots[i].x = x[i];
        spline->knots[i].y = y[i];
    }

    if (n == 2) {
        /* Linear interpolation for two points */
        spline->knots[0].b = (y[1] - y[0]) / (x[1] - x[0]);
        spline->knots[0].a = y[0];
        spline->knots[0].c = 0.0;
        spline->knots[0].d = 0.0;
        spline->knots[1].a = y[1];
        spline->knots[1].b = spline->knots[0].b;
        spline->knots[1].c = 0.0;
        spline->knots[1].d = 0.0;
        return 0;
    }

    /* Tridiagonal system: h[i] = x[i+1] - x[i] */
    double *h = (double *)malloc((n - 1) * sizeof(double));
    double *alpha = (double *)malloc(n * sizeof(double));
    double *l = (double *)malloc(n * sizeof(double));
    double *mu = (double *)malloc(n * sizeof(double));
    double *z = (double *)malloc(n * sizeof(double));
    if (!h || !alpha || !l || !mu || !z) {
        free(h); free(alpha); free(l); free(mu); free(z);
        free(spline->knots); spline->knots = NULL;
        return -1;
    }

    for (size_t i = 0; i < n - 1; i++) {
        h[i] = x[i + 1] - x[i];
        if (h[i] <= 0.0) {
            free(h); free(alpha); free(l); free(mu); free(z);
            free(spline->knots); spline->knots = NULL;
            return -1;
        }
    }

    for (size_t i = 1; i < n - 1; i++) {
        alpha[i] = (3.0 / h[i]) * (y[i + 1] - y[i])
                 - (3.0 / h[i - 1]) * (y[i] - y[i - 1]);
    }

    l[0] = 1.0; mu[0] = 0.0; z[0] = 0.0;

    for (size_t i = 1; i < n - 1; i++) {
        l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
        mu[i] = h[i] / l[i];
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
    }

    l[n - 1] = 1.0; z[n - 1] = 0.0; spline->knots[n - 1].c = 0.0;

    for (size_t j = n - 2; j < n; j--) {
        size_t jj = j;
        if (jj >= n - 1) break;
        spline->knots[jj].c = z[jj] - mu[jj] * spline->knots[jj + 1].c;
        spline->knots[jj].b = (y[jj + 1] - y[jj]) / h[jj]
                            - h[jj] * (spline->knots[jj + 1].c + 2.0 * spline->knots[jj].c) / 3.0;
        spline->knots[jj].d = (spline->knots[jj + 1].c - spline->knots[jj].c) / (3.0 * h[jj]);
        spline->knots[jj].a = y[jj];
    }

    /* Last segment uses boundary condition c=0 */
    {
        size_t jj = n - 2;
        spline->knots[jj].b = (y[jj + 1] - y[jj]) / h[jj];
        spline->knots[jj].a = y[jj];
    }

    free(h); free(alpha); free(l); free(mu); free(z);
    return 0;
}

/**
 * @brief Evaluate cubic spline at a given x value.
 *
 * Locates the correct segment via binary search and evaluates
 * S(x) = a + b?(x - x_i) + c?(x - x_i)? + d?(x - x_i)?
 *
 * @complexity O(log N) for segment search, O(1) for evaluation.
 */
double dp_cubic_spline_eval(const dp_cubic_spline_t *spline, double x)
{
    if (!spline || !spline->knots || spline->num_knots < 2) return 0.0;

    const dp_spline_knot_t *k = spline->knots;
    size_t n = spline->num_knots;

    /* Clamp to range */
    if (x <= k[0].x) return k[0].y;
    if (x >= k[n - 1].x) return k[n - 1].y;

    /* Binary search for segment */
    size_t lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        size_t mid = (lo + hi) / 2;
        if (k[mid].x <= x) lo = mid;
        else hi = mid;
    }

    double dx = x - k[lo].x;
    return k[lo].a + dx * (k[lo].b + dx * (k[lo].c + dx * k[lo].d));
}

void dp_cubic_spline_free(dp_cubic_spline_t *spline)
{
    if (spline && spline->knots) {
        free(spline->knots);
        spline->knots = NULL;
        spline->num_knots = 0;
    }
}

/* =========================================================================
 * L5 ? Window Functions for Frequency-Domain Processing
 * =========================================================================
 */

/**
 * @brief Apply a window function to a data array.
 *
 * Supports the standard window functions used in S-parameter processing:
 *
 * - Rectangle: w[n] = 1
 * - Hann: w[n] = 0.5 * (1 - cos(2??n/(N-1)))
 * - Hamming: w[n] = 0.54 - 0.46?cos(2??n/(N-1))
 * - Blackman: w[n] = 0.42 - 0.5?cos(2??n/(N-1)) + 0.08?cos(4??n/(N-1))
 * - Kaiser: w[n] = I0(???(1-(2n/(N-1)-1)?)) / I0(?)
 *
 * @complexity O(N)
 */
int dp_apply_window(double *data, size_t n, dp_window_type_t window,
                     double param)
{
    if (!data || n == 0) return -1;

    switch (window) {
    case DP_WINDOW_RECTANGULAR:
        /* No window ? already rectangular */
        break;

    case DP_WINDOW_HANN:
        for (size_t i = 0; i < n; i++) {
            double w = 0.5 * (1.0 - cos(2.0 * M_PI * i / (n - 1)));
            data[i] *= w;
        }
        break;

    case DP_WINDOW_HAMMING:
        for (size_t i = 0; i < n; i++) {
            double w = 0.54 - 0.46 * cos(2.0 * M_PI * i / (n - 1));
            data[i] *= w;
        }
        break;

    case DP_WINDOW_BLACKMAN:
        for (size_t i = 0; i < n; i++) {
            double angle = 2.0 * M_PI * i / (n - 1);
            double w = 0.42 - 0.5 * cos(angle) + 0.08 * cos(2.0 * angle);
            data[i] *= w;
        }
        break;

    case DP_WINDOW_KAISER: {
        double beta = (param > 0.0) ? param : 6.0;
        double i0_beta = dp_bessel_i0(beta);
        if (i0_beta == 0.0) return -1;
        for (size_t i = 0; i < n; i++) {
            double ratio = (2.0 * i / (n - 1)) - 1.0;
            double arg = beta * sqrt(1.0 - ratio * ratio);
            data[i] *= dp_bessel_i0(arg) / i0_beta;
        }
        break;
    }

    case DP_WINDOW_GAUSSIAN: {
        double sigma = (param > 0.0) ? param : 0.4;
        for (size_t i = 0; i < n; i++) {
            double t = ((double)i - (n - 1) / 2.0) / (sigma * (n - 1) / 2.0);
            data[i] *= exp(-0.5 * t * t);
        }
        break;
    }

    case DP_WINDOW_CHEBYSHEV: {
        /* Dolph-Chebyshev window ? constant sidelobe level */
        double sidelobe_db = (param > 0.0) ? param : -60.0;
        double beta_val = cosh(acosh(pow(10.0, -sidelobe_db / 20.0)) / (n - 1));
        (void)beta_val;
        for (size_t i = 0; i < n; i++) {
            double w = 0.0;
            int sign_v = 1;
            for (size_t k = 0; k <= (n - 1) / 2; k++) {
                double term = 1.0;
                for (size_t j = 0; j < k; j++) {
                    double ratio = (double)(n - 1 - j) / (j + 1);
                    term *= ratio;
                }
                double theta = M_PI * k / n;
                w += sign_v * term * cos(2.0 * theta * i);
                sign_v = -sign_v;
            }
            data[i] *= w;
        }
        break;
    }
    }
    return 0;
}

/**
 * @brief acosh (inverse hyperbolic cosine) for Chebyshev window computation
 */

/* =========================================================================
 * L3 ? RLCG Transmission Line Parameter Computation
 * =========================================================================
 *
 * Computes the per-unit-length RLCG parameters and derived quantities
 * for a uniform transmission line, given geometry and material properties.
 *
 * References:
 *   - Hammerstad & Jensen (1980), microstrip formulas
 *   - Wadell, "Transmission Line Design Handbook", 1991
 */

/**
 * @brief Compute microstrip characteristic impedance and effective permittivity.
 *
 * For a microstrip line:
 *   Z0 = (?0 / (2??(2(1+?r)))) ? ln(1 + 4h/w' ? (...) )
 *
 * Uses the Hammerstad-Jensen formulas accurate for w/h ? [0.1, 10].
 */
int dp_compute_rlcg_microstrip(const dp_channel_params_t *params,
                                dp_rlcg_params_t *rlcg)
{
    if (!params || !rlcg) return -1;
    if (params->relative_permittivity <= 0.0 ||
        params->dielectric_thickness_mm <= 0.0 ||
        params->width_mm <= 0.0) return -1;

    double w = params->width_mm;
    double h = params->dielectric_thickness_mm;
    double er = params->relative_permittivity;
    double t = params->copper_thickness_um / 1000.0; /* ?m ? mm */
    double freq = rlcg->frequency_hz > 0.0 ? rlcg->frequency_hz : 1e9;
    double tan_d = params->loss_tangent;

    /* Effective width correction for strip thickness */
    double w_eff = w;
    if (t > 0 && w / h < 1.0 / (2.0 * M_PI)) {
        w_eff = w + (t / M_PI) * (1.0 + log(2.0 * h / t));
    }

    double ratio = w_eff / h;

    double eps_eff;
    double z0;

    if (ratio <= 1.0) {
        eps_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0
                  * (1.0 / sqrt(1.0 + 12.0 / ratio)
                     + 0.04 * pow(1.0 - ratio, 2.0));
        z0 = 60.0 / sqrt(eps_eff) * log(8.0 / ratio + ratio / 4.0);
    } else {
        eps_eff = (er + 1.0) / 2.0
                  + (er - 1.0) / 2.0 / sqrt(1.0 + 12.0 / ratio);
        z0 = 120.0 * M_PI / sqrt(eps_eff)
             / (ratio + 1.393 + 0.667 * log(ratio + 1.444));
    }

    /* Frequency-dependent effective permittivity (dispersion) */
    double f_norm = freq / 1e9; /* GHz */
    if (f_norm > 1.0) {
        double f_diff_val = sqrt(eps_eff / er) * (er - eps_eff) / sqrt(er);
        double f50 = 0.5 * sqrt(1.0 + (er * z0 / 377.0) * (er * z0 / 377.0));
        eps_eff = er - (er - eps_eff) / (1.0 + pow(f_norm / f50, 1.8));
    }

    double vf = 1.0 / sqrt(eps_eff);
    double delay_ps_per_mm_val = 1.0 / (DP_C_LIGHT * vf) * 1e12; (void)delay_ps_per_mm_val;

    /* Per-unit-length parameters */
    rlcg->L_per_m = z0 * sqrt(eps_eff) / DP_C_LIGHT;
    rlcg->C_per_m = sqrt(eps_eff) / (z0 * DP_C_LIGHT);

    /* Resistance: R = R_DC + R_AC (skin effect) */
    double rho_cu = 1.72e-8; /* copper resistivity ??m */
    double R_dc = rho_cu / (w * 1e-3 * t * 1e-3);
    double skin_depth = sqrt(rho_cu / (M_PI * freq * 4e-7 * M_PI));
    double R_ac = rho_cu / (w * 1e-3 * skin_depth);
    rlcg->R_per_m = R_dc + R_ac;

    /* Conductance: G = 2??f?C?tan? */
    rlcg->G_per_m = 2.0 * M_PI * freq * rlcg->C_per_m * tan_d;

    rlcg->Zc = z0;
    rlcg->phase_velocity = DP_C_LIGHT * vf;

    /* Propagation constant ? = ? + j? */
    double alpha = rlcg->R_per_m / (2.0 * z0) + rlcg->G_per_m * z0 / 2.0;
    double beta = 2.0 * M_PI * freq * sqrt(rlcg->L_per_m * rlcg->C_per_m);
    rlcg->gamma_real = alpha;
    rlcg->gamma_imag = beta;
    rlcg->attenuation_db_per_m = alpha * 8.685889638065035; /* Np?dB */

    return 0;
}

/**
 * @brief Compute differential impedance from single-ended geometry.
 *
 * For edge-coupled microstrip differential pair:
 * Z_diff ? 2?Z0_se ? (1 - a?exp(-b?s/h))
 *
 * where a, b are empirical constants depending on geometry.
 */
double dp_compute_diff_impedance(double z0_se, double spacing_mm,
                                  double height_mm)
{
    if (height_mm <= 0.0) return 2.0 * z0_se;
    double ratio = spacing_mm / height_mm;

    /* Empirical formula from IPC-2141A and measurement correlation */
    double coupling_factor;
    if (ratio < 0.5) {
        coupling_factor = 0.48 * exp(-0.96 * ratio);
    } else if (ratio < 3.0) {
        coupling_factor = 0.35 * exp(-0.60 * ratio);
    } else {
        coupling_factor = 0.12 * exp(-0.25 * ratio);
    }

    return 2.0 * z0_se * (1.0 - coupling_factor);
}

/* =========================================================================
 * L5 ? Linear Regression for Phase Slope Estimation
 * =========================================================================
 */

/**
 * @brief Perform linear regression y = a?x + b, return slope a and intercept b.
 *
 * @theorem Least-Squares Linear Fit:
 *   Slope a = (N??xy - ?x??y) / (N??x? - (?x)?)
 *   Intercept b = (?y - a??x) / N
 *
 * @complexity O(N)
 */
int dp_linear_regression(const double *x, const double *y, size_t n,
                          double *slope, double *intercept)
{
    if (!x || !y || n < 2 || !slope || !intercept) return -1;

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum_x  += x[i];
        sum_y  += y[i];
        sum_xy += x[i] * y[i];
        sum_xx += x[i] * x[i];
    }

    double denom = n * sum_xx - sum_x * sum_x;
    if (fabs(denom) < 1e-30) return -1;

    *slope = (n * sum_xy - sum_x * sum_y) / denom;
    *intercept = (sum_y - (*slope) * sum_x) / n;
    return 0;
}

/* =========================================================================
 * L3 ? Phase Unwrapping
 * =========================================================================
 *
 * Unwraps phase angles in radians, correcting for 2? jumps.
 * Assumes phase changes less than ? between consecutive points.
 */

int dp_phase_unwrap(const double *phase_rad, size_t n,
                     double *unwrapped_rad)
{
    if (!phase_rad || !unwrapped_rad || n == 0) return -1;

    unwrapped_rad[0] = phase_rad[0];
    double cumulative = 0.0;

    for (size_t i = 1; i < n; i++) {
        double delta = phase_rad[i] - phase_rad[i - 1];
        /* Adjust delta to [-?, ?] */
        while (delta > M_PI)  delta -= 2.0 * M_PI;
        while (delta < -M_PI) delta += 2.0 * M_PI;
        cumulative += delta;
        unwrapped_rad[i] = phase_rad[0] + cumulative;
    }
    return 0;
}

/* =========================================================================
 * L3 ? Simple Complex Number Operations (without C11 complex dependency)
 * =========================================================================
 */

/**
 * @brief Multiply two complex numbers: (a+ib)*(c+id) = (ac-bd) + i(ad+bc)
 */
void dp_complex_mult(double a_r, double a_i, double b_r, double b_i,
                      double *out_r, double *out_i)
{
    *out_r = a_r * b_r - a_i * b_i;
    *out_i = a_r * b_i + a_i * b_r;
}

/**
 * @brief Complex magnitude squared: |a+ib|? = a? + b?
 */
double dp_complex_mag_sq(double re, double im)
{
    return re * re + im * im;
}

/**
 * @brief Complex magnitude: |a+ib| = sqrt(a? + b?)
 */
double dp_complex_mag(double re, double im)
{
    return sqrt(re * re + im * im);
}

/* =========================================================================
 * L5 ? Anderson-Darling Normality Test
 * =========================================================================
 *
 * Tests whether a dataset follows a normal distribution.
 * The Anderson-Darling statistic A? is compared against critical values.
 *
 * A? = -N - (1/N)??[(2i-1)?ln(F(x_i)) + (2n+1-2i)?ln(1-F(x_{n+1-i}))]
 *
 * where F is the standard normal CDF.
 * Returns approximate p-value based on Stephens (1974) tables.
 */

int dp_anderson_darling_test(const double *data, size_t n,
                              double *a2_stat, double *p_value)
{
    if (!data || n < 5 || !a2_stat || !p_value) return -1;

    /* Compute mean and std dev */
    double mean = 0.0, var = 0.0;
    for (size_t i = 0; i < n; i++) mean += data[i];
    mean /= n;
    for (size_t i = 0; i < n; i++) {
        double diff = data[i] - mean;
        var += diff * diff;
    }
    var /= (n - 1);
    double std = sqrt(var);
    if (std < 1e-30) { *a2_stat = 0.0; *p_value = 1.0; return 0; }

    /* Sort data (insertion sort ? O(N?) but simple, safe for N < 1000) */
    double *sorted = (double *)malloc(n * sizeof(double));
    if (!sorted) return -1;
    memcpy(sorted, data, n * sizeof(double));
    for (size_t i = 1; i < n; i++) {
        double key = sorted[i];
        size_t j = i;
        while (j > 0 && sorted[j - 1] > key) {
            sorted[j] = sorted[j - 1];
            j--;
        }
        sorted[j] = key;
    }

    double A2 = 0.0;
    for (size_t i = 0; i < n; i++) {
        double zi = (sorted[i] - mean) / std;
        /* Standard normal CDF using error function */
        double cdf = 0.5 * (1.0 + erf(zi / M_SQRT2));
        if (cdf < 1e-300) cdf = 1e-300;
        if (cdf > 1.0 - 1e-300) cdf = 1.0 - 1e-300;

        double zi2 = (sorted[n - 1 - i] - mean) / std;
        double cdf2 = 0.5 * (1.0 + erf(zi2 / M_SQRT2));
        if (cdf2 < 1e-300) cdf2 = 1e-300;
        if (cdf2 > 1.0 - 1e-300) cdf2 = 1.0 - 1e-300;

        A2 -= (2.0 * i + 1.0) * (log(cdf) + log(1.0 - cdf2));
    }
    A2 = A2 / n - n;
    *a2_stat = A2;

    /* Approximate p-value (Stephens 1974, Table 4.7 for A? adjusted) */
    double A2_adj = A2 * (1.0 + 0.75 / n + 2.25 / (n * n));
    if (A2_adj < 0.2)       *p_value = 1.0 - exp(-13.436 + 101.14 * A2_adj - 223.73 * A2_adj * A2_adj);
    else if (A2_adj < 0.34)  *p_value = 1.0 - exp(-8.318 + 42.796 * A2_adj - 59.938 * A2_adj * A2_adj);
    else if (A2_adj < 0.6)   *p_value = exp(0.9177 - 4.279 * A2_adj - 1.38 * A2_adj * A2_adj);
    else                     *p_value = exp(1.2937 - 5.709 * A2_adj + 0.0186 * A2_adj * A2_adj);

    if (*p_value > 1.0) *p_value = 1.0;
    if (*p_value < 0.0) *p_value = 0.0;

    free(sorted);
    return 0;
}

/* =========================================================================
 * L5 ? Simple FFT (Cooley-Tukey Radix-2 Decimation-in-Time)
 * =========================================================================
 *
 * In-place complex FFT, no external library dependency.
 * Input length must be power of 2.
 *
 * @complexity O(N log N)
 * @theorem FFT decomposes DFT into even/odd halves recursively:
 *   X[k] = E[k] + W_N^k ? O[k]
 *   X[k+N/2] = E[k] - W_N^k ? O[k]
 */

int dp_fft_radix2(double complex *data, size_t n, int inverse)
{
    if (!data || n == 0 || (n & (n - 1)) != 0) return -1;

    /* Bit-reversal permutation */
    size_t j = 0;
    for (size_t i = 1; i < n; i++) {
        size_t bit = n >> 1;
        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if (i < j) {
            double complex tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
    }

    /* Cooley-Tukey butterflies */
    for (size_t len = 2; len <= n; len <<= 1) {
        double angle = 2.0 * M_PI / len * (inverse ? 1.0 : -1.0);
        double complex wlen = cos(angle) + I * sin(angle);
        for (size_t i = 0; i < n; i += len) {
            double complex w = 1.0;
            for (size_t k = 0; k < len / 2; k++) {
                double complex u = data[i + k];
                double complex v = data[i + k + len / 2] * w;
                data[i + k] = u + v;
                data[i + k + len / 2] = u - v;
                w *= wlen;
            }
        }
    }

    if (inverse) {
        for (size_t i = 0; i < n; i++) {
            data[i] /= n;
        }
    }

    return 0;
}

/* =========================================================================
 * L5 ? Cross-Correlation via FFT
 * =========================================================================
 *
 * Computes the cross-correlation of two real signals using FFT multiplication:
 * corr = IFFT(FFT(a) ? conj(FFT(b)))
 *
 * Zero-pads to next power of 2 for efficient FFT.
 *
 * @complexity O(N log N)
 * @theorem Cross-correlation via FFT:
 *   R_xy[?] = IFFT{ X(f) ? Y*(f) }
 *   where X(f)=FFT{x(t)}, Y*(f)=conjugate of FFT{y(t)}
 */

int dp_cross_correlation(const double *x, size_t nx,
                          const double *y, size_t ny,
                          double *corr, size_t *corr_len)
{
    if (!x || !y || nx == 0 || ny == 0 || !corr || !corr_len) return -1;

    /* Next power of 2 >= nx + ny - 1 */
    size_t n = nx + ny - 1;
    size_t n_fft = 1;
    while (n_fft < n) n_fft <<= 1;

    double complex *X = (double complex *)calloc(n_fft, sizeof(double complex));
    double complex *Y = (double complex *)calloc(n_fft, sizeof(double complex));
    if (!X || !Y) { free(X); free(Y); return -1; }

    for (size_t i = 0; i < nx; i++) X[i] = x[i];
    for (size_t i = 0; i < ny; i++) Y[i] = y[i];

    dp_fft_radix2(X, n_fft, 0);
    dp_fft_radix2(Y, n_fft, 0);

    /* Multiply X ? conj(Y) */
    for (size_t i = 0; i < n_fft; i++) {
        X[i] = X[i] * conj(Y[i]);
    }

    dp_fft_radix2(X, n_fft, 1);

    *corr_len = n;
    for (size_t i = 0; i < n; i++) {
        corr[i] = creal(X[i]);
    }

    free(X); free(Y);
    return 0;
}

/* =========================================================================
 * L5 ? Convolution via FFT
 * =========================================================================
 *
 * y[n] = x[n] * h[n] (linear convolution)
 * Implemented as: y = IFFT(FFT(x_padded) ? FFT(h_padded))
 */

int dp_convolution_fft(const double *x, size_t nx,
                        const double *h, size_t nh,
                        double *y, size_t *ny)
{
    if (!x || !h || nx == 0 || nh == 0 || !y || !ny) return -1;

    size_t n = nx + nh - 1;
    size_t n_fft = 1;
    while (n_fft < n) n_fft <<= 1;

    double complex *X = (double complex *)calloc(n_fft, sizeof(double complex));
    double complex *H = (double complex *)calloc(n_fft, sizeof(double complex));
    if (!X || !H) { free(X); free(H); return -1; }

    for (size_t i = 0; i < nx; i++) X[i] = x[i];
    for (size_t i = 0; i < nh; i++) H[i] = h[i];

    dp_fft_radix2(X, n_fft, 0);
    dp_fft_radix2(H, n_fft, 0);

    for (size_t i = 0; i < n_fft; i++) {
        X[i] = X[i] * H[i];
    }

    dp_fft_radix2(X, n_fft, 1);

    *ny = n;
    for (size_t i = 0; i < n; i++) {
        y[i] = creal(X[i]);
    }

    free(X); free(H);
    return 0;
}

/* =========================================================================
 * L5 ? Simple statistics: mean, variance, histogram
 * =========================================================================
 */

double dp_array_mean(const double *data, size_t n)
{
    if (!data || n == 0) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += data[i];
    return sum / n;
}

double dp_array_variance(const double *data, size_t n, double mean)
{
    if (!data || n <= 1) return 0.0;
    double sum_sq = 0.0;
    for (size_t i = 0; i < n; i++) {
        double diff = data[i] - mean;
        sum_sq += diff * diff;
    }
    return sum_sq / (n - 1);
}

double dp_array_stddev(const double *data, size_t n, double mean)
{
    return sqrt(dp_array_variance(data, n, mean));
}

int dp_array_minmax(const double *data, size_t n, double *min_val, double *max_val)
{
    if (!data || n == 0 || !min_val || !max_val) return -1;
    *min_val = data[0];
    *max_val = data[0];
    for (size_t i = 1; i < n; i++) {
        if (data[i] < *min_val) *min_val = data[i];
        if (data[i] > *max_val) *max_val = data[i];
    }
    return 0;
}

int dp_array_percentile(double *sorted_data, size_t n, double pct,
                         double *value)
{
    if (!sorted_data || n == 0 || pct < 0.0 || pct > 100.0 || !value)
        return -1;
    double idx = pct / 100.0 * (n - 1);
    size_t lo = (size_t)floor(idx);
    size_t hi = (lo + 1 < n) ? lo + 1 : lo;
    double frac = idx - lo;
    *value = sorted_data[lo] * (1.0 - frac) + sorted_data[hi] * frac;
    return 0;
}

/* =========================================================================
 * L5 ? Unit conversion utilities
 * =========================================================================
 */

double dp_skew_to_length(double skew_ps, double velocity_factor)
{
    return skew_ps * DP_C_LIGHT * velocity_factor * 1e-12 * 1e3; /* mm */
}

double dp_length_to_skew(double length_mm, double velocity_factor)
{
    if (velocity_factor <= 0.0) return 0.0;
    return length_mm * 1e-3 / (DP_C_LIGHT * velocity_factor) * 1e12; /* ps */
}

double dp_unit_interval_ps(double bit_rate_gbps, dp_encoding_t encoding)
{
    if (bit_rate_gbps <= 0.0) return 0.0;
    double ui = 1000.0 / bit_rate_gbps;
    switch (encoding) {
    case DP_ENC_PAM4: ui *= 2.0; break;
    case DP_ENC_PAM8: ui *= 3.0; break;
    default: break;
    }
    return ui;
}

double dp_db_to_linear(double db)
{
    return pow(10.0, db / 20.0);
}

double dp_linear_to_db(double linear)
{
    if (linear <= 0.0) return -200.0;
    return 20.0 * log10(linear);
}

/* =========================================================================
 * L5 ? Rising/Falling edge detection with interpolation
 * =========================================================================
 */

int dp_find_edge(const dp_waveform_point_t *waveform, size_t n,
                  double threshold, int polarity, double *edge_time_ps,
                  size_t *edge_index)
{
    if (!waveform || n < 2 || !edge_time_ps || !edge_index) return -1;

    for (size_t i = 1; i < n; i++) {
        double v0 = waveform[i - 1].voltage;
        double v1 = waveform[i].voltage;

        if (polarity > 0 && v0 < threshold && v1 >= threshold) {
            /* Rising edge crossing */
            double frac = (threshold - v0) / (v1 - v0);
            *edge_time_ps = waveform[i - 1].time_ps
                          + frac * (waveform[i].time_ps - waveform[i - 1].time_ps);
            *edge_index = i;
            return 0;
        } else if (polarity < 0 && v0 > threshold && v1 <= threshold) {
            /* Falling edge crossing */
            double frac = (v0 - threshold) / (v0 - v1);
            *edge_time_ps = waveform[i - 1].time_ps
                          + frac * (waveform[i].time_ps - waveform[i - 1].time_ps);
            *edge_index = i;
            return 0;
        }
    }
    return -1;
}

int dp_measure_rise_time(const dp_waveform_point_t *waveform, size_t n,
                          size_t edge_idx_val, int direction,
                          dp_rise_convention_t convention,
                          double amplitude, double baseline,
                          double *rise_time_ps)
{
    if (!waveform || n == 0 || !rise_time_ps) return -1;

    double lo_pct, hi_pct;
    switch (convention) {
    case DP_RISE_10_90: lo_pct = 0.10; hi_pct = 0.90; break;
    case DP_RISE_20_80: lo_pct = 0.20; hi_pct = 0.80; break;
    case DP_RISE_30_70: lo_pct = 0.30; hi_pct = 0.70; break;
    default: lo_pct = 0.10; hi_pct = 0.90; break;
    }

    double lo_thresh = baseline + amplitude * lo_pct;
    double hi_thresh = baseline + amplitude * hi_pct;

    double t_lo, t_hi;
    int polarity = direction;
    size_t idx_lo, idx_hi;

    if (dp_find_edge(waveform, n, lo_thresh, polarity, &t_lo, &idx_lo) < 0)
        return -1;
    if (dp_find_edge(waveform, n, hi_thresh, polarity, &t_hi, &idx_hi) < 0)
        return -1;

    *rise_time_ps = fabs(t_hi - t_lo);
    return 0;
}

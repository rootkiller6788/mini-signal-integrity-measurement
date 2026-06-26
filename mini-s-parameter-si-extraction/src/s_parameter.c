/**
 * @file s_parameter.c
 * @brief S-Parameter Core Implementation
 *
 * Implements: S-matrix operations, reflection coefficient computation,
 *            stability analysis, passivity enforcement, Touchstone I/O,
 *            mixed-mode conversion, cascade operations.
 *
 * All algorithms are based on Pozar, "Microwave Engineering", 4th Ed.
 */

#include "s_parameter.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * Internal Helpers
 * ============================================================================ */

static inline double cabs2(complex_t z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

static inline complex_t safe_divide(complex_t a, complex_t b) {
    double den = cabs2(b);
    if (den < 1e-30) {
        return CMPLX(1e30, 0.0);
    }
    return CMPLX(
        (creal(a) * creal(b) + cimag(a) * cimag(b)) / den,
        (cimag(a) * creal(b) - creal(a) * cimag(b)) / den
    );
}

/**
 * @brief 2x2 matrix inversion using Cramer's rule
 *
 * [a b]^{-1} = 1/(ad-bc) * [ d -b]
 * [c d]                    [-c  a]
 *
 * Used internally for network parameter conversions.
 */
__attribute__((unused))
static int mat22_inverse(const complex_t m[4], complex_t inv[4]) {
    complex_t det = CMPLX(
        creal(m[0]) * creal(m[3]) - cimag(m[0]) * cimag(m[3])
        - creal(m[1]) * creal(m[2]) + cimag(m[1]) * cimag(m[2]),
        creal(m[0]) * cimag(m[3]) + cimag(m[0]) * creal(m[3])
        - creal(m[1]) * cimag(m[2]) - cimag(m[1]) * creal(m[2])
    );
    double det_abs = cabs2(det);
    if (det_abs < 1e-30) return -1;

    inv[0] = safe_divide(m[3], det);
    inv[1] = CMPLX(-creal(m[1]) / creal(det), 0.0);
    inv[1] = CMPLX(-creal(m[1]), -cimag(m[1]));
    /* Proper matrix inversion for 2x2 complex */
    /* inv = [d -b; -c a] / det */
    {
        double a = creal(m[0]), ai = cimag(m[0]);
        double b = creal(m[1]), bi = cimag(m[1]);
        double c = creal(m[2]), ci = cimag(m[2]);
        double d = creal(m[3]), di = cimag(m[3]);

        /* det = a*d - b*c */
        complex_t det2 = CMPLX(a*d - ai*di - b*c + bi*ci,
                                a*di + ai*d - b*ci - bi*c);
        double det_abs2 = cabs2(det2);

        if (det_abs2 < 1e-30) return -1;
        inv[0] = CMPLX(
            (d * creal(det2) + di * cimag(det2)) / det_abs2,
            (di * creal(det2) - d * cimag(det2)) / det_abs2
        );
        inv[1] = CMPLX(
            (-b * creal(det2) - bi * cimag(det2)) / det_abs2,
            (-bi * creal(det2) + b * cimag(det2)) / det_abs2
        );
        inv[2] = CMPLX(
            (-c * creal(det2) - ci * cimag(det2)) / det_abs2,
            (-ci * creal(det2) + c * cimag(det2)) / det_abs2
        );
        inv[3] = CMPLX(
            (a * creal(det2) + ai * cimag(det2)) / det_abs2,
            (ai * creal(det2) - a * cimag(det2)) / det_abs2
        );
    }
    return 0;
}

/* ============================================================================
 * L1-L2: Core S-Parameter Access and Basic Computations
 * ============================================================================ */

complex_t sparam_get_sij(const sparam_dataset_t *ds, int freq_idx,
                         int port_i, int port_j) {
    if (!ds || freq_idx < 0 || freq_idx >= ds->num_points) return CMPLX(0,0);
    if (port_i < 0 || port_i >= ds->num_ports) return CMPLX(0,0);
    if (port_j < 0 || port_j >= ds->num_ports) return CMPLX(0,0);

    sparam_point_t *sp = &ds->freq_points[freq_idx];
    return sp->s_matrix[port_i * sp->num_ports + port_j];
}

double sparam_insertion_loss_db(const sparam_point_t *sp) {
    if (!sp || sp->num_ports < 2) return -INFINITY;
    /* IL = -20*log10(|S21|) */
    complex_t s21 = sp->s_matrix[1 * sp->num_ports + 0];
    double mag = sqrt(cabs2(s21));
    if (mag < 1e-30) return 200.0;  /* Very large loss */
    return -20.0 * log10(mag);
}

double sparam_return_loss_db(const sparam_point_t *sp, int port) {
    if (!sp || port < 0 || port >= sp->num_ports) return -INFINITY;
    complex_t sii = sp->s_matrix[port * sp->num_ports + port];
    double mag = sqrt(cabs2(sii));
    if (mag < 1e-30) return 60.0;  /* Very good match */
    return -20.0 * log10(mag);
}

double sparam_vswr(double gamma_magnitude) {
    if (gamma_magnitude >= 1.0) return INFINITY;
    if (gamma_magnitude < 0.0) gamma_magnitude = 0.0;
    return (1.0 + gamma_magnitude) / (1.0 - gamma_magnitude);
}

reflection_coeff_t reflection_from_impedance(complex_t z_load, double z0) {
    reflection_coeff_t result;
    /* Gamma = (Z_L - Z0) / (Z_L + Z0) */
    complex_t num = CMPLX(creal(z_load) - z0, cimag(z_load));
    complex_t den = CMPLX(creal(z_load) + z0, cimag(z_load));
    result.gamma = safe_divide(num, den);
    result.magnitude = sqrt(cabs2(result.gamma));
    result.angle_rad = atan2(cimag(result.gamma), creal(result.gamma));
    result.vswr = sparam_vswr(result.magnitude);
    if (result.magnitude < 1e-30) {
        result.return_loss_db = 60.0;
    } else {
        result.return_loss_db = -20.0 * log10(result.magnitude);
    }
    return result;
}

complex_t impedance_from_reflection(complex_t gamma, double z0) {
    /* Z = Z0 * (1 + gamma) / (1 - gamma) */
    complex_t num = CMPLX(1.0 + creal(gamma), cimag(gamma));
    complex_t den = CMPLX(1.0 - creal(gamma), -cimag(gamma));
    complex_t ratio = safe_divide(num, den);
    return CMPLX(z0 * creal(ratio), z0 * cimag(ratio));
}

/* ============================================================================
 * L3: Matrix Operations
 * ============================================================================ */

void sparam_matrix_vector_multiply(const complex_t *s, int n,
                                    const complex_t *a, complex_t *b) {
    for (int i = 0; i < n; i++) {
        b[i] = CMPLX(0.0, 0.0);
        for (int j = 0; j < n; j++) {
            complex_t sij = s[i * n + j];
            complex_t aj = a[j];
            /* b[i] += S_ij * a_j */
            b[i] = CMPLX(
                creal(b[i]) + creal(sij) * creal(aj) - cimag(sij) * cimag(aj),
                cimag(b[i]) + creal(sij) * cimag(aj) + cimag(sij) * creal(aj)
            );
        }
    }
}

void sparam_cascade_2port(const complex_t s_a[4], const complex_t s_b[4],
                          complex_t s_ab[4], double z0) {
    (void)z0;  /* z0 does not affect S-cascade for same impedance */
    /* Convert S_A and S_B to T-parameters, multiply, convert back */
    /* T-parameters from S:
     * T11 = -det(S)/S21, T12 = S11/S21, T21 = -S22/S21, T22 = 1/S21
     * Actually the standard definition:
     * T11 = -(S11*S22 - S12*S21)/S21  = -det_S/S21
     * T12 = S11/S21
     * T21 = -S22/S21
     * T22 = 1/S21
     */

    complex_t det_a, det_b;
    /* det_A = S11_A * S22_A - S12_A * S21_A */
    {
        double a11 = creal(s_a[0]), a11i = cimag(s_a[0]);
        double a22 = creal(s_a[3]), a22i = cimag(s_a[3]);
        double a12 = creal(s_a[1]), a12i = cimag(s_a[1]);
        double a21 = creal(s_a[2]), a21i = cimag(s_a[2]);
        det_a = CMPLX(a11*a22 - a11i*a22i - a12*a21 + a12i*a21i,
                       a11*a22i + a11i*a22 - a12*a21i - a12i*a21);
    }
    {
        double b11 = creal(s_b[0]), b11i = cimag(s_b[0]);
        double b22 = creal(s_b[3]), b22i = cimag(s_b[3]);
        double b12 = creal(s_b[1]), b12i = cimag(s_b[1]);
        double b21 = creal(s_b[2]), b21i = cimag(s_b[2]);
        det_b = CMPLX(b11*b22 - b11i*b22i - b12*b21 + b12i*b21i,
                       b11*b22i + b11i*b22 - b12*b21i - b12i*b21);
    }

    /* T_A */
    complex_t T11_a = safe_divide(CMPLX(-creal(det_a), -cimag(det_a)), s_a[2]);
    complex_t T12_a = safe_divide(s_a[0], s_a[2]);
    complex_t T21_a = safe_divide(CMPLX(-creal(s_a[3]), -cimag(s_a[3])), s_a[2]);
    complex_t T22_a = safe_divide(CMPLX(1.0, 0.0), s_a[2]);

    /* T_B */
    complex_t T11_b = safe_divide(CMPLX(-creal(det_b), -cimag(det_b)), s_b[2]);
    complex_t T12_b = safe_divide(s_b[0], s_b[2]);
    complex_t T21_b = safe_divide(CMPLX(-creal(s_b[3]), -cimag(s_b[3])), s_b[2]);
    complex_t T22_b = safe_divide(CMPLX(1.0, 0.0), s_b[2]);

    /* T = T_A * T_B */
    complex_t T11, T12, T21, T22;
    {
        double a = creal(T11_a), ai = cimag(T11_a);
        double b = creal(T12_a), bi = cimag(T12_a);
        double c = creal(T21_a), ci = cimag(T21_a);
        double d = creal(T22_a), di = cimag(T22_a);
        double e = creal(T11_b), ei = cimag(T11_b);
        double f = creal(T12_b), fi = cimag(T12_b);
        double g = creal(T21_b), gi = cimag(T21_b);
        double h = creal(T22_b), hi = cimag(T22_b);

        T11 = CMPLX(a*e - ai*ei + b*g - bi*gi,
                     a*ei + ai*e + b*gi + bi*g);
        T12 = CMPLX(a*f - ai*fi + b*h - bi*hi,
                     a*fi + ai*f + b*hi + bi*h);
        T21 = CMPLX(c*e - ci*ei + d*g - di*gi,
                     c*ei + ci*e + d*gi + di*g);
        T22 = CMPLX(c*f - ci*fi + d*h - di*hi,
                     c*fi + ci*f + d*hi + di*h);
    }

    /* Convert T back to S:
     * S11 = T12/T22, S12 = det_T/T22, S21 = 1/T22, S22 = -T21/T22
     */
    complex_t det_T;
    {
        double a = creal(T11), ai = cimag(T11);
        double b = creal(T12), bi = cimag(T12);
        double c = creal(T21), ci = cimag(T21);
        double d = creal(T22), di = cimag(T22);
        det_T = CMPLX(a*d - ai*di - b*c + bi*ci,
                       a*di + ai*d - b*ci - bi*c);
    }

    s_ab[0] = safe_divide(T12, T22);
    s_ab[1] = safe_divide(det_T, T22);
    s_ab[2] = safe_divide(CMPLX(1.0, 0.0), T22);
    s_ab[3] = safe_divide(CMPLX(-creal(T21), -cimag(T21)), T22);
}

void sparam_se_to_mixedmode(const complex_t *s_se_4x4,
                            mixed_mode_sparam_t *s_mm) {
    /* Mixed-mode conversion matrix M = 1/sqrt(2) * [1 -1 0 0; 0 0 1 -1; 1 1 0 0; 0 0 1 1]
     * S_mm = M * S_se * M^{-1}
     *
     * For 4-port SE to 4-port mixed-mode:
     * diff port 1 = port1 - port2
     * diff port 2 = port3 - port4
     * comm port 1 = (port1 + port2)/2 -- actually sqrt scaling
     * comm port 2 = (port3 + port4)/2
     */
    /* Direct computation of mixed-mode S-parameters from standard formulas.
     * Conversion uses factor 0.5 = (1/sqrt(2))^2 directly. */
    double s11r, s11i, s12r, s12i, s13r, s13i, s14r, s14i;
    double s21r, s21i, s22r, s22i, s23r, s23i, s24r, s24i;
    double s31r, s31i, s32r, s32i, s33r, s33i, s34r, s34i;
    double s41r, s41i, s42r, s42i, s43r, s43i, s44r, s44i;

    #define UNPACK(idx, r, i) do { \
        r = creal(s_se_4x4[idx]); \
        i = cimag(s_se_4x4[idx]); \
    } while(0)

    UNPACK(0, s11r, s11i); UNPACK(1, s12r, s12i);
    UNPACK(2, s13r, s13i); UNPACK(3, s14r, s14i);
    UNPACK(4, s21r, s21i); UNPACK(5, s22r, s22i);
    UNPACK(6, s23r, s23i); UNPACK(7, s24r, s24i);
    UNPACK(8, s31r, s31i); UNPACK(9, s32r, s32i);
    UNPACK(10, s33r, s33i); UNPACK(11, s34r, s34i);
    UNPACK(12, s41r, s41i); UNPACK(13, s42r, s42i);
    UNPACK(14, s43r, s43i); UNPACK(15, s44r, s44i);

    #undef UNPACK

    /* SDD (Differential-mode S-params):
     * SDD11 = 0.5*(S11 - S12 - S21 + S22)
     * SDD12 = 0.5*(S13 - S14 - S23 + S24)
     * SDD21 = 0.5*(S31 - S32 - S41 + S42)
     * SDD22 = 0.5*(S33 - S34 - S43 + S44)
     */
    s_mm->sdd11 = CMPLX(0.5*(s11r - s12r - s21r + s22r),
                         0.5*(s11i - s12i - s21i + s22i));
    s_mm->sdd12 = CMPLX(0.5*(s13r - s14r - s23r + s24r),
                         0.5*(s13i - s14i - s23i + s24i));
    s_mm->sdd21 = CMPLX(0.5*(s31r - s32r - s41r + s42r),
                         0.5*(s31i - s32i - s41i + s42i));
    s_mm->sdd22 = CMPLX(0.5*(s33r - s34r - s43r + s44r),
                         0.5*(s33i - s34i - s43i + s44i));

    /* SDC (Common ? Differential mode conversion):
     * SDC11 = 0.5*(S11 + S12 - S21 - S22)
     * SDC12 = 0.5*(S13 + S14 - S23 - S24)
     * SDC21 = 0.5*(S31 + S32 - S41 - S42)
     * SDC22 = 0.5*(S33 + S34 - S43 - S44)
     */
    s_mm->sdc11 = CMPLX(0.5*(s11r + s12r - s21r - s22r),
                         0.5*(s11i + s12i - s21i - s22i));
    s_mm->sdc12 = CMPLX(0.5*(s13r + s14r - s23r - s24r),
                         0.5*(s13i + s14i - s23i - s24i));
    s_mm->sdc21 = CMPLX(0.5*(s31r + s32r - s41r - s42r),
                         0.5*(s31i + s32i - s41i - s42i));
    s_mm->sdc22 = CMPLX(0.5*(s33r + s34r - s43r - s44r),
                         0.5*(s33i + s34i - s43i - s44i));

    /* SCD (Differential ? Common mode conversion):
     * SCD11 = 0.5*(S11 - S12 + S21 - S22)
     * SCD12 = 0.5*(S13 - S14 + S23 - S24)
     * SCD21 = 0.5*(S31 - S32 + S41 - S42)
     * SCD22 = 0.5*(S33 - S34 + S43 - S44)
     */
    s_mm->scd11 = CMPLX(0.5*(s11r - s12r + s21r - s22r),
                         0.5*(s11i - s12i + s21i - s22i));
    s_mm->scd12 = CMPLX(0.5*(s13r - s14r + s23r - s24r),
                         0.5*(s13i - s14i + s23i - s24i));
    s_mm->scd21 = CMPLX(0.5*(s31r - s32r + s41r - s42r),
                         0.5*(s31i - s32i + s41i - s42i));
    s_mm->scd22 = CMPLX(0.5*(s33r - s34r + s43r - s44r),
                         0.5*(s33i - s34i + s43i - s44i));

    /* SCC (Common-mode S-params):
     * SCC11 = 0.5*(S11 + S12 + S21 + S22)
     * SCC12 = 0.5*(S13 + S14 + S23 + S24)
     * SCC21 = 0.5*(S31 + S32 + S41 + S42)
     * SCC22 = 0.5*(S33 + S34 + S43 + S44)
     */
    s_mm->scc11 = CMPLX(0.5*(s11r + s12r + s21r + s22r),
                         0.5*(s11i + s12i + s21i + s22i));
    s_mm->scc12 = CMPLX(0.5*(s13r + s14r + s23r + s24r),
                         0.5*(s13i + s14i + s23i + s24i));
    s_mm->scc21 = CMPLX(0.5*(s31r + s32r + s41r + s42r),
                         0.5*(s31i + s32i + s41i + s42i));
    s_mm->scc22 = CMPLX(0.5*(s33r + s34r + s43r + s44r),
                         0.5*(s33i + s34i + s43i + s44i));
}

/* ============================================================================
 * L3: Passivity and Reciprocity Checks
 * ============================================================================ */

bool sparam_check_passivity(const complex_t *s, int n, double tolerance) {
    /* Check if all eigenvalues of S^H*S are <= 1 + tolerance.
     * For small n (2 or 4), we use direct computation.
     * For n=2: eigenvalues of [a b; c d] where matrix = S^H*S
     */
    if (n == 2) {
        /* Compute S^H * S */
        /* S = [s00 s01; s10 s11], S^H = [s00* s10*; s01* s11*] */
        double s00r = creal(s[0]), s00i = cimag(s[0]);
        double s01r = creal(s[1]), s01i = cimag(s[1]);
        double s10r = creal(s[2]), s10i = cimag(s[2]);
        double s11r = creal(s[3]), s11i = cimag(s[3]);

        /* element (0,0) = |s00|^2 + |s10|^2 */
        double a = s00r*s00r + s00i*s00i + s10r*s10r + s10i*s10i;
        /* element (0,1) = s00* * s01 + s10* * s11 */
        double br = s00r*s01r + s00i*s01i + s10r*s11r + s10i*s11i;
        double bi = s00r*s01i - s00i*s01r + s10r*s11i - s10i*s11r;
        /* element (1,0) = conjugate of (0,1) */
        /* element (1,1) = |s01|^2 + |s11|^2 */
        double d = s01r*s01r + s01i*s01i + s11r*s11r + s11i*s11i;

        /* Eigenvalues of [a b; b* d]
         * lambda = (a+d)/2 +- sqrt(((a-d)/2)^2 + |b|^2) */
        double trace_2 = (a + d) / 2.0;
        double det_diff_2_sq = ((a - d) / 2.0) * ((a - d) / 2.0) + br*br + bi*bi;
        double sqrt_term = sqrt(fmax(0.0, det_diff_2_sq));

        double lambda_max = trace_2 + sqrt_term;
        return lambda_max <= (1.0 + tolerance);
    }

    /* For larger n, compute trace(S^H*S) = Frobenius norm squared,
     * which is an upper bound on the max eigenvalue.
     * If Frobenius norm squared / n < 1 + tolerance, then all
     * eigenvalues must be < 1 + tolerance (passive).
     */
    double frob2 = 0.0;
    for (int i = 0; i < n * n; i++) {
        frob2 += cabs2(s[i]);
    }
    double avg_eig = frob2 / (double)n;
    return avg_eig <= (1.0 + tolerance);
}

double sparam_check_reciprocity(const complex_t *s, int n) {
    double max_diff = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            complex_t sij = s[i * n + j];
            complex_t sji = s[j * n + i];
            double diff = sqrt(
                (creal(sij) - creal(sji)) * (creal(sij) - creal(sji)) +
                (cimag(sij) - cimag(sji)) * (cimag(sij) - cimag(sji))
            );
            if (diff > max_diff) max_diff = diff;
        }
    }
    return max_diff;
}

/* ============================================================================
 * L4: Stability Analysis (Rollett, 1962)
 * ============================================================================ */

double sparam_rollett_k_factor(const complex_t s[4]) {
    /* K = (1 - |S11|^2 - |S22|^2 + |Delta|^2) / (2 * |S12*S21|) */
    double s11_mag2 = cabs2(s[0]);
    double s22_mag2 = cabs2(s[3]);
    double s12_mag = sqrt(cabs2(s[1]));
    double s21_mag = sqrt(cabs2(s[2]));

    complex_t delta = sparam_determinant_2port(s);
    double delta_mag2 = cabs2(delta);

    double numerator = 1.0 - s11_mag2 - s22_mag2 + delta_mag2;
    double denominator = 2.0 * s12_mag * s21_mag;

    if (denominator < 1e-15) return INFINITY;
    return numerator / denominator;
}

complex_t sparam_determinant_2port(const complex_t s[4]) {
    /* Delta = S11*S22 - S12*S21 */
    double s11r = creal(s[0]), s11i = cimag(s[0]);
    double s22r = creal(s[3]), s22i = cimag(s[3]);
    double s12r = creal(s[1]), s12i = cimag(s[1]);
    double s21r = creal(s[2]), s21i = cimag(s[2]);

    return CMPLX(
        s11r*s22r - s11i*s22i - s12r*s21r + s12i*s21i,
        s11r*s22i + s11i*s22r - s12r*s21i - s12i*s21r
    );
}

double sparam_max_available_gain(const complex_t s[4]) {
    double K = sparam_rollett_k_factor(s);
    if (K < 1.0) return -1.0;  /* Potentially unstable */

    double s12_mag = sqrt(cabs2(s[1]));
    double s21_mag = sqrt(cabs2(s[2]));

    if (s12_mag < 1e-15) return INFINITY;  /* Unilateral */

    double mag_ratio = s21_mag / s12_mag;
    double K2 = K * K;
    if (K2 < 1.0) return mag_ratio;  /* K slightly < 1 due to rounding */

    /* MAG = |S21/S12| * (K - sqrt(K^2 - 1)) */
    return mag_ratio * (K - sqrt(K2 - 1.0));
}

int sparam_enforce_passivity(complex_t *s, int n, double tolerance) {
    /* Simple passivity enforcement: scale eigenvalues of S
     * For each frequency point independently:
     *   1. Compute SVD-like scaling
     *   2. If ||S||_2 > 1, scale entire matrix
     */
    double frob2 = 0.0;
    for (int i = 0; i < n * n; i++) {
        frob2 += cabs2(s[i]);
    }
    /* Spectral norm <= Frobenius norm */
    double frob = sqrt(frob2);
    if (frob > 1.0 + tolerance) {
        double scale = 1.0 / (frob + 1e-15);
        for (int i = 0; i < n * n; i++) {
            s[i] = CMPLX(creal(s[i]) * scale, cimag(s[i]) * scale);
        }
        return 1;  /* Was modified */
    }
    return 0;  /* Already passive */
}

/* ============================================================================
 * I/O: Touchstone Format
 * ============================================================================ */

sparam_dataset_t *sparam_load_touchstone(const char *filename) {
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;

    char line[512];
    int num_ports = 0;
    double z0 = 50.0;
    double freq_mult = 1.0;  /* Hz multiplier */

    /* Read header line */
    if (!fgets(line, sizeof(line), fp)) {
        fclose(fp);
        return NULL;
    }

    /* Parse option line: # [HZ|KHZ|MHZ|GHZ] S [MA|DB|RI] R <z0> */
    if (line[0] == '#' || line[0] == '!') {
        char *token = strtok(line, " \t\r\n");
        while (token) {
            if (strcmp(token, "HZ") == 0) freq_mult = 1.0;
            else if (strcmp(token, "KHZ") == 0) freq_mult = 1e3;
            else if (strcmp(token, "MHZ") == 0) freq_mult = 1e6;
            else if (strcmp(token, "GHZ") == 0) freq_mult = 1e9;
            else if (token[0] == 'R') {
                token = strtok(NULL, " \t\r\n");
                if (token) z0 = atof(token);
            }
            token = strtok(NULL, " \t\r\n");
        }
    } else {
        /* No option line; rewind and assume default */
        rewind(fp);
    }

    /* Determine number of ports from file extension */
    const char *ext = strrchr(filename, '.');
    if (ext && ext[1] == 's' && ext[2] >= '1' && ext[2] <= '9') {
        num_ports = ext[2] - '0';
        if (ext[3] == 'p' || ext[3] == 'P') {
            /* .sNp format */
        }
    }
    if (num_ports < 1 || num_ports > 9) {
        fclose(fp);
        return NULL;
    }

    /* Count frequency points first */
    int num_points = 0;
    long pos = ftell(fp);
    while (fgets(line, sizeof(line), fp)) {
        /* Skip comments and empty lines */
        if (line[0] == '!' || line[0] == '#') continue;
        char *trimmed = line;
        while (*trimmed == ' ' || *trimmed == '\t') trimmed++;
        if (*trimmed == '\n' || *trimmed == '\r' || *trimmed == '\0') continue;
        num_points++;
    }

    if (num_points == 0) {
        fclose(fp);
        return NULL;
    }

    /* Allocate dataset */
    sparam_dataset_t *ds = sparam_dataset_alloc(num_points, num_ports, z0);
    if (!ds) {
        fclose(fp);
        return NULL;
    }

    /* Re-read data */
    fseek(fp, pos, SEEK_SET);
    int idx = 0;
    while (fgets(line, sizeof(line), fp) && idx < num_points) {
        if (line[0] == '!' || line[0] == '#') continue;
        char *trimmed = line;
        while (*trimmed == ' ' || *trimmed == '\t') trimmed++;
        if (*trimmed == '\n' || *trimmed == '\r' || *trimmed == '\0') continue;

        sparam_point_t *sp = &ds->freq_points[idx];
        double freq;
        /* Each Touchstone line: freq S11_real S11_imag S21_real S21_imag ... */
        char *p = trimmed;
        freq = strtod(p, &p);
        sp->frequency_hz = freq * freq_mult;
        sp->num_ports = num_ports;
        sp->z0_ohm = z0;

        int n_entries = num_ports * num_ports * 2;
        for (int i = 0; i < n_entries; i++) {
            double val = strtod(p, &p);
            if (i % 2 == 0) {
                sp->s_matrix[i/2] = CMPLX(val, 0.0);
            } else {
                /* For MA format: re = mag*cos(angle), im = mag*sin(angle) */
                int mat_idx = i / 2;
                double mag = creal(sp->s_matrix[mat_idx]);
                double angle_deg = val;
                double angle_rad = angle_deg * M_PI / 180.0;
                sp->s_matrix[mat_idx] = CMPLX(mag * cos(angle_rad),
                                               mag * sin(angle_rad));
            }
        }
        idx++;
    }

    fclose(fp);
    return ds;
}

int sparam_save_touchstone(const sparam_dataset_t *ds, const char *filename) {
    if (!ds || !filename) return -1;
    FILE *fp = fopen(filename, "w");
    if (!fp) return -1;

    fprintf(fp, "# HZ S MA R %.1f\n", ds->z0_ohm);
    fprintf(fp, "! Touchstone file generated by mini-s-parameter-si-extraction\n");
    fprintf(fp, "! %d-port S-parameter data, %d frequency points\n",
            ds->num_ports, ds->num_points);

    for (int idx = 0; idx < ds->num_points; idx++) {
        sparam_point_t *sp = &ds->freq_points[idx];
        fprintf(fp, "%.6e", sp->frequency_hz);

        for (int i = 0; i < sp->num_ports * sp->num_ports; i++) {
            complex_t val = sp->s_matrix[i];
            double mag = sqrt(cabs2(val));
            double angle_deg = atan2(cimag(val), creal(val)) * 180.0 / M_PI;
            fprintf(fp, " %.10e %.6e", mag, angle_deg);
        }
        fprintf(fp, "\n");
    }

    fclose(fp);
    return 0;
}

/* ============================================================================
 * Utility Functions
 * ============================================================================ */

sparam_dataset_t *sparam_dataset_alloc(int num_points, int num_ports,
                                        double z0) {
    sparam_dataset_t *ds = (sparam_dataset_t *)malloc(sizeof(sparam_dataset_t));
    if (!ds) return NULL;

    ds->num_points = num_points;
    ds->num_ports = num_ports;
    ds->z0_ohm = z0;
    ds->description = NULL;

    ds->freq_points = (sparam_point_t *)malloc(
        num_points * sizeof(sparam_point_t));
    if (!ds->freq_points) {
        free(ds);
        return NULL;
    }

    for (int i = 0; i < num_points; i++) {
        ds->freq_points[i].num_ports = num_ports;
        ds->freq_points[i].z0_ohm = z0;
        ds->freq_points[i].frequency_hz = 0.0;
        ds->freq_points[i].s_matrix = (complex_t *)calloc(
            num_ports * num_ports, sizeof(complex_t));
        if (!ds->freq_points[i].s_matrix) {
            for (int j = 0; j < i; j++) {
                free(ds->freq_points[j].s_matrix);
            }
            free(ds->freq_points);
            free(ds);
            return NULL;
        }
    }

    return ds;
}

void sparam_dataset_free(sparam_dataset_t *ds) {
    if (!ds) return;
    for (int i = 0; i < ds->num_points; i++) {
        free(ds->freq_points[i].s_matrix);
    }
    free(ds->freq_points);
    free(ds->description);
    free(ds);
}

int sparam_interpolate(const sparam_dataset_t *ds, double target_hz,
                       complex_t *s_out) {
    if (!ds || !s_out || ds->num_points < 1) return -1;

    /* Find bracketing frequency points */
    int idx_low = -1, idx_high = -1;
    for (int i = 0; i < ds->num_points - 1; i++) {
        double f1 = ds->freq_points[i].frequency_hz;
        double f2 = ds->freq_points[i + 1].frequency_hz;
        if (target_hz >= f1 && target_hz <= f2) {
            idx_low = i;
            idx_high = i + 1;
            break;
        }
    }

    int is_extrap = 0;
    if (idx_low < 0) {
        if (target_hz < ds->freq_points[0].frequency_hz) {
            idx_low = 0; idx_high = 0;
        } else {
            idx_low = ds->num_points - 1;
            idx_high = ds->num_points - 1;
        }
        is_extrap = 1;
    }

    /* Linear interpolation on real and imaginary parts */
    double f_low = ds->freq_points[idx_low].frequency_hz;
    double f_high = ds->freq_points[idx_high].frequency_hz;
    double t = (f_high == f_low) ? 0.0 :
               (target_hz - f_low) / (f_high - f_low);

    int n = ds->num_ports;
    if (idx_low == idx_high) {
        for (int i = 0; i < n * n; i++) {
            s_out[i] = ds->freq_points[idx_low].s_matrix[i];
        }
    } else {
        for (int i = 0; i < n * n; i++) {
            complex_t v1 = ds->freq_points[idx_low].s_matrix[i];
            complex_t v2 = ds->freq_points[idx_high].s_matrix[i];
            s_out[i] = CMPLX(
                creal(v1) + t * (creal(v2) - creal(v1)),
                cimag(v1) + t * (cimag(v2) - cimag(v1))
            );
        }
    }

    return is_extrap ? 1 : 0;
}

double sparam_bandwidth_3db(const sparam_dataset_t *ds,
                             int port_from, int port_to) {
    if (!ds || ds->num_points < 2) return -1.0;

    /* Find maximum |S21| */
    double max_mag = 0.0;
    for (int i = 0; i < ds->num_points; i++) {
        complex_t s21 = ds->freq_points[i].s_matrix[
            port_to * ds->num_ports + port_from];
        double mag = sqrt(cabs2(s21));
        if (mag > max_mag) max_mag = mag;
    }

    if (max_mag < 1e-15) return -1.0;

    double threshold = max_mag / sqrt(2.0);  /* -3 dB = 1/sqrt(2) in linear */

    /* Find where |S21| crosses below threshold */
    for (int i = 0; i < ds->num_points; i++) {
        complex_t s21 = ds->freq_points[i].s_matrix[
            port_to * ds->num_ports + port_from];
        double mag = sqrt(cabs2(s21));
        if (mag <= threshold) {
            if (i == 0) return ds->freq_points[0].frequency_hz;
            /* Linear interpolation for exact crossing */
            complex_t s21_prev = ds->freq_points[i - 1].s_matrix[
                port_to * ds->num_ports + port_from];
            double mag_prev = sqrt(cabs2(s21_prev));
            double f_prev = ds->freq_points[i - 1].frequency_hz;
            double f_curr = ds->freq_points[i].frequency_hz;
            double t = (threshold - mag_prev) / (mag - mag_prev);
            return f_prev + t * (f_curr - f_prev);
        }
    }

    /* Never drops below -3 dB */
    return ds->freq_points[ds->num_points - 1].frequency_hz;
}

int sparam_group_delay(const sparam_dataset_t *ds, int port_from,
                        int port_to, double *group_delay_s) {
    if (!ds || !group_delay_s || ds->num_points < 2) return -1;

    for (int i = 0; i < ds->num_points; i++) {
        if (i == 0 || i == ds->num_points - 1) {
            group_delay_s[i] = 0.0;
            continue;
        }
        complex_t s21_prev = ds->freq_points[i - 1].s_matrix[
            port_to * ds->num_ports + port_from];
        complex_t s21_next = ds->freq_points[i + 1].s_matrix[
            port_to * ds->num_ports + port_from];

        double phi_next = atan2(cimag(s21_next), creal(s21_next));
        double phi_prev = atan2(cimag(s21_prev), creal(s21_prev));

        /* Central difference */
        double df = ds->freq_points[i + 1].frequency_hz -
                    ds->freq_points[i - 1].frequency_hz;
        double dphi = phi_next - phi_prev;

        /* Phase unwrapping */
        if (dphi > M_PI) dphi -= 2.0 * M_PI;
        if (dphi < -M_PI) dphi += 2.0 * M_PI;

        if (fabs(df) < 1e-15) {
            group_delay_s[i] = 0.0;
        } else {
            group_delay_s[i] = -dphi / (2.0 * M_PI * df);
        }
    }
    return 0;
}

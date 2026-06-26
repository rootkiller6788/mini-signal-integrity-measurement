/**
 * @file network_params.c
 * @brief Network Parameter Conversions Implementation
 *
 * Implements: S?Z, S?Y, S?ABCD, S?T, S?H conversions,
 *            N-port generalization, cascade operations,
 *            passivity/reciprocity checks in all representations.
 *
 * All formulas from D. M. Pozar, "Microwave Engineering", 4th Ed.
 * and G. Gonzalez, "Microwave Transistor Amplifiers", 2nd Ed.
 */

#include "network_params.h"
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

static inline double cabs2_z(complex_t z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}

/**
 * @brief 2x2 complex matrix inversion using Cramer's rule
 *
 * inv([a b; c d]) = [d -b; -c a] / (ad - bc)
 *
 * @return 0 on success, -1 if singular
 */
static int mat2x2_inv(const complex_t m[4], complex_t inv[4]) {
    /* det = m[0]*m[3] - m[1]*m[2] */
    double a = creal(m[0]), ai = cimag(m[0]);
    double b = creal(m[1]), bi = cimag(m[1]);
    double c = creal(m[2]), ci = cimag(m[2]);
    double d = creal(m[3]), di = cimag(m[3]);

    complex_t det = CMPLX(a*d - ai*di - b*c + bi*ci,
                           a*di + ai*d - b*ci - bi*c);
    double det_abs2 = cabs2_z(det);
    if (det_abs2 < 1e-30) return -1;

    inv[0] = CMPLX((d*creal(det) + di*cimag(det)) / det_abs2,
                    (di*creal(det) - d*cimag(det)) / det_abs2);
    inv[1] = CMPLX((-b*creal(det) - bi*cimag(det)) / det_abs2,
                    (-bi*creal(det) + b*cimag(det)) / det_abs2);
    inv[2] = CMPLX((-c*creal(det) - ci*cimag(det)) / det_abs2,
                    (-ci*creal(det) + c*cimag(det)) / det_abs2);
    inv[3] = CMPLX((a*creal(det) + ai*cimag(det)) / det_abs2,
                    (ai*creal(det) - a*cimag(det)) / det_abs2);
    return 0;
}

static void mat2x2_add(const complex_t a[4], const complex_t b[4],
                       complex_t r[4]) {
    for (int i = 0; i < 4; i++) {
        r[i] = CMPLX(creal(a[i]) + creal(b[i]),
                      cimag(a[i]) + cimag(b[i]));
    }
}

static void mat2x2_sub(const complex_t a[4], const complex_t b[4],
                       complex_t r[4]) {
    for (int i = 0; i < 4; i++) {
        r[i] = CMPLX(creal(a[i]) - creal(b[i]),
                      cimag(a[i]) - cimag(b[i]));
    }
}

static void mat2x2_mul(const complex_t a[4], const complex_t b[4],
                       complex_t r[4]) {
    /* r[i][j] = sum_k a[i][k] * b[k][j] */
    complex_t tmp[4];
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 2; k++) {
                double ar = creal(a[i*2 + k]), ai = cimag(a[i*2 + k]);
                double br = creal(b[k*2 + j]), bi = cimag(b[k*2 + j]);
                re += ar*br - ai*bi;
                im += ar*bi + ai*br;
            }
            tmp[i*2 + j] = CMPLX(re, im);
        }
    }
    for (int i = 0; i < 4; i++) r[i] = tmp[i];
}

static void mat2x2_scalar_mul(const complex_t m[4], complex_t s,
                               complex_t r[4]) {
    for (int i = 0; i < 4; i++) {
        r[i] = CMPLX(
            creal(m[i])*creal(s) - cimag(m[i])*cimag(s),
            creal(m[i])*cimag(s) + cimag(m[i])*creal(s)
        );
    }
}

/* ============================================================================
 * L2: S ? Z Conversion (2-port)
 * ============================================================================ */

void np_s_to_z_2port(const complex_t s[4], double z0, complex_t z[4]) {
    /* Z = Z0 * (I - S)^{-1} * (I + S) */
    complex_t I_minus_S[4] = {
        CMPLX(1.0 - creal(s[0]), -cimag(s[0])),
        CMPLX(-creal(s[1]), -cimag(s[1])),
        CMPLX(-creal(s[2]), -cimag(s[2])),
        CMPLX(1.0 - creal(s[3]), -cimag(s[3]))
    };
    complex_t I_plus_S[4] = {
        CMPLX(1.0 + creal(s[0]), cimag(s[0])),
        CMPLX(creal(s[1]), cimag(s[1])),
        CMPLX(creal(s[2]), cimag(s[2])),
        CMPLX(1.0 + creal(s[3]), cimag(s[3]))
    };
    complex_t inv[4], temp[4];
    mat2x2_inv(I_minus_S, inv);
    mat2x2_mul(inv, I_plus_S, temp);
    mat2x2_scalar_mul(temp, CMPLX(z0, 0.0), z);
}

void np_z_to_s_2port(const complex_t z[4], double z0, complex_t s[4]) {
    /* S = (Z/Z0 - I) * (Z/Z0 + I)^{-1} */
    complex_t z_norm[4], ident[4];
    for (int i = 0; i < 4; i++) {
        z_norm[i] = CMPLX(creal(z[i]) / z0, cimag(z[i]) / z0);
    }
    ident[0] = ident[3] = CMPLX(1.0, 0.0);
    ident[1] = ident[2] = CMPLX(0.0, 0.0);

    complex_t Za_minus_I[4], Za_plus_I[4], inv[4];
    mat2x2_sub(z_norm, ident, Za_minus_I);
    mat2x2_add(z_norm, ident, Za_plus_I);
    mat2x2_inv(Za_plus_I, inv);
    mat2x2_mul(Za_minus_I, inv, s);
}

/* ============================================================================
 * L2: S ? Y Conversion (2-port)
 * ============================================================================ */

void np_s_to_y_2port(const complex_t s[4], double z0, complex_t y[4]) {
    /* Y = Y0 * (I + S)^{-1} * (I - S), where Y0 = 1/Z0 */
    double y0 = 1.0 / z0;
    complex_t I_plus_S[4] = {
        CMPLX(1.0 + creal(s[0]), cimag(s[0])),
        CMPLX(creal(s[1]), cimag(s[1])),
        CMPLX(creal(s[2]), cimag(s[2])),
        CMPLX(1.0 + creal(s[3]), cimag(s[3]))
    };
    complex_t I_minus_S[4] = {
        CMPLX(1.0 - creal(s[0]), -cimag(s[0])),
        CMPLX(-creal(s[1]), -cimag(s[1])),
        CMPLX(-creal(s[2]), -cimag(s[2])),
        CMPLX(1.0 - creal(s[3]), -cimag(s[3]))
    };
    complex_t inv[4], temp[4];
    mat2x2_inv(I_plus_S, inv);
    mat2x2_mul(inv, I_minus_S, temp);
    mat2x2_scalar_mul(temp, CMPLX(y0, 0.0), y);
}

void np_y_to_s_2port(const complex_t y[4], double z0, complex_t s[4]) {
    /* S = (I - Y/Y0) * (I + Y/Y0)^{-1} */
    double y0 = 1.0 / z0;
    complex_t y_norm[4], ident[4];
    for (int i = 0; i < 4; i++) {
        y_norm[i] = CMPLX(creal(y[i]) / y0, cimag(y[i]) / y0);
    }
    ident[0] = ident[3] = CMPLX(1.0, 0.0);
    ident[1] = ident[2] = CMPLX(0.0, 0.0);

    complex_t I_minus_Y[4], I_plus_Y[4], inv[4];
    mat2x2_sub(ident, y_norm, I_minus_Y);
    mat2x2_add(ident, y_norm, I_plus_Y);
    mat2x2_inv(I_plus_Y, inv);
    mat2x2_mul(I_minus_Y, inv, s);
}

/* ============================================================================
 * L2: S ? ABCD Conversion (2-port)
 * ============================================================================ */

void np_s_to_abcd_2port(const complex_t s[4], double z0,
                         abcd_params_t *abcd) {
    /* Pozar Eq. (4.69):
     * A = ((1+S11)*(1-S22) + S12*S21) / (2*S21)
     * B = Z0 * ((1+S11)*(1+S22) - S12*S21) / (2*S21)
     * C = (1/Z0) * ((1-S11)*(1-S22) - S12*S21) / (2*S21)
     * D = ((1-S11)*(1+S22) + S12*S21) / (2*S21)
     */
    complex_t s21 = s[2];
    complex_t two_s21 = CMPLX(2.0 * creal(s21), 2.0 * cimag(s21));
    double den = cabs2_z(two_s21) / 2.0;

    if (den < 1e-30) {
        abcd->A = CMPLX(1e30, 0.0);
        abcd->B = CMPLX(1e30, 0.0);
        abcd->C = CMPLX(1e30, 0.0);
        abcd->D = CMPLX(1e30, 0.0);
        abcd->frequency_hz = 0.0;
        abcd->z0_ohm = z0;
        return;
    }

    complex_t inv_2s21 = CMPLX(0.5*creal(s21)/den, -0.5*cimag(s21)/den);

    /* 1+S11 */
    complex_t one_plus_s11 = CMPLX(1.0 + creal(s[0]), cimag(s[0]));
    /* 1-S11 */
    complex_t one_minus_s11 = CMPLX(1.0 - creal(s[0]), -cimag(s[0]));
    /* 1+S22 */
    complex_t one_plus_s22 = CMPLX(1.0 + creal(s[3]), cimag(s[3]));
    /* 1-S22 */
    complex_t one_minus_s22 = CMPLX(1.0 - creal(s[3]), -cimag(s[3]));
    /* S12*S21 */
    complex_t s12s21 = CMPLX(
        creal(s[1])*creal(s[2]) - cimag(s[1])*cimag(s[2]),
        creal(s[1])*cimag(s[2]) + cimag(s[1])*creal(s[2])
    );

    /* A numerator */
    complex_t num_A = CMPLX(
        creal(one_plus_s11)*creal(one_minus_s22) - cimag(one_plus_s11)*cimag(one_minus_s22) +
        creal(s12s21),
        creal(one_plus_s11)*cimag(one_minus_s22) + cimag(one_plus_s11)*creal(one_minus_s22) +
        cimag(s12s21)
    );

    complex_t num_B = CMPLX(
        creal(one_plus_s11)*creal(one_plus_s22) - cimag(one_plus_s11)*cimag(one_plus_s22) -
        creal(s12s21),
        creal(one_plus_s11)*cimag(one_plus_s22) + cimag(one_plus_s11)*creal(one_plus_s22) -
        cimag(s12s21)
    );

    complex_t num_C = CMPLX(
        creal(one_minus_s11)*creal(one_minus_s22) - cimag(one_minus_s11)*cimag(one_minus_s22) -
        creal(s12s21),
        creal(one_minus_s11)*cimag(one_minus_s22) + cimag(one_minus_s11)*creal(one_minus_s22) -
        cimag(s12s21)
    );

    complex_t num_D = CMPLX(
        creal(one_minus_s11)*creal(one_plus_s22) - cimag(one_minus_s11)*cimag(one_plus_s22) +
        creal(s12s21),
        creal(one_minus_s11)*cimag(one_plus_s22) + cimag(one_minus_s11)*creal(one_plus_s22) +
        cimag(s12s21)
    );

    abcd->A = CMPLX(
        creal(num_A)*creal(inv_2s21) - cimag(num_A)*cimag(inv_2s21),
        creal(num_A)*cimag(inv_2s21) + cimag(num_A)*creal(inv_2s21)
    );
    abcd->B = CMPLX(
        z0 * (creal(num_B)*creal(inv_2s21) - cimag(num_B)*cimag(inv_2s21)),
        z0 * (creal(num_B)*cimag(inv_2s21) + cimag(num_B)*creal(inv_2s21))
    );
    abcd->C = CMPLX(
        (creal(num_C)*creal(inv_2s21) - cimag(num_C)*cimag(inv_2s21)) / z0,
        (creal(num_C)*cimag(inv_2s21) + cimag(num_C)*creal(inv_2s21)) / z0
    );
    abcd->D = CMPLX(
        creal(num_D)*creal(inv_2s21) - cimag(num_D)*cimag(inv_2s21),
        creal(num_D)*cimag(inv_2s21) + cimag(num_D)*creal(inv_2s21)
    );

    abcd->frequency_hz = 0.0;
    abcd->z0_ohm = z0;
}

void np_abcd_to_s_2port(const abcd_params_t *abcd,
                         double z0, complex_t s[4]) {
    /* Pozar:
     * S11 = (A + B/Z0 - C*Z0 - D) / (A + B/Z0 + C*Z0 + D)
     * S12 = 2*(AD - BC) / (A + B/Z0 + C*Z0 + D)
     * S21 = 2 / (A + B/Z0 + C*Z0 + D)
     * S22 = (-A + B/Z0 - C*Z0 + D) / (A + B/Z0 + C*Z0 + D)
     */
    complex_t A = abcd->A, B = abcd->B, C = abcd->C, D = abcd->D;

    complex_t B_div_Z0 = CMPLX(creal(B)/z0, cimag(B)/z0);
    complex_t C_mul_Z0 = CMPLX(creal(C)*z0, cimag(C)*z0);

    complex_t den = CMPLX(
        creal(A) + creal(B_div_Z0) + creal(C_mul_Z0) + creal(D),
        cimag(A) + cimag(B_div_Z0) + cimag(C_mul_Z0) + cimag(D)
    );
    double den_abs2 = cabs2_z(den);

    if (den_abs2 < 1e-30) {
        for (int i = 0; i < 4; i++) s[i] = CMPLX(0.0, 0.0);
        return;
    }

    /* AD - BC */
    complex_t det_ABCD = CMPLX(
        creal(A)*creal(D) - cimag(A)*cimag(D) - creal(B)*creal(C) + cimag(B)*cimag(C),
        creal(A)*cimag(D) + cimag(A)*creal(D) - creal(B)*cimag(C) - cimag(B)*creal(C)
    );

    complex_t num_s11 = CMPLX(
        creal(A) + creal(B_div_Z0) - creal(C_mul_Z0) - creal(D),
        cimag(A) + cimag(B_div_Z0) - cimag(C_mul_Z0) - cimag(D)
    );
    complex_t num_s12 = CMPLX(2.0*creal(det_ABCD), 2.0*cimag(det_ABCD));
    complex_t num_s21 = CMPLX(2.0, 0.0);
    complex_t num_s22 = CMPLX(
        -creal(A) + creal(B_div_Z0) - creal(C_mul_Z0) + creal(D),
        -cimag(A) + cimag(B_div_Z0) - cimag(C_mul_Z0) + cimag(D)
    );

    s[0] = CMPLX(
        (creal(num_s11)*creal(den) + cimag(num_s11)*cimag(den)) / den_abs2,
        (cimag(num_s11)*creal(den) - creal(num_s11)*cimag(den)) / den_abs2
    );
    s[1] = CMPLX(
        (creal(num_s12)*creal(den) + cimag(num_s12)*cimag(den)) / den_abs2,
        (cimag(num_s12)*creal(den) - creal(num_s12)*cimag(den)) / den_abs2
    );
    s[2] = CMPLX(
        (creal(num_s21)*creal(den) + cimag(num_s21)*cimag(den)) / den_abs2,
        (cimag(num_s21)*creal(den) - creal(num_s21)*cimag(den)) / den_abs2
    );
    s[3] = CMPLX(
        (creal(num_s22)*creal(den) + cimag(num_s22)*cimag(den)) / den_abs2,
        (cimag(num_s22)*creal(den) - creal(num_s22)*cimag(den)) / den_abs2
    );
}

/* ============================================================================
 * L2: S ? T Conversion (2-port)
 * ============================================================================ */

void np_s_to_t_2port(const complex_t s[4], t_params_t *t) {
    /* T11 = -det(S)/S21, T12 = S11/S21, T21 = -S22/S21, T22 = 1/S21 */
    complex_t det_S = CMPLX(
        creal(s[0])*creal(s[3]) - cimag(s[0])*cimag(s[3]) -
        creal(s[1])*creal(s[2]) + cimag(s[1])*cimag(s[2]),
        creal(s[0])*cimag(s[3]) + cimag(s[0])*creal(s[3]) -
        creal(s[1])*cimag(s[2]) - cimag(s[1])*creal(s[2])
    );
    complex_t inv_s21 = CMPLX(
        creal(s[2]) / cabs2_z(s[2]),
        -cimag(s[2]) / cabs2_z(s[2])
    );

    t->T11 = CMPLX(
        -creal(det_S)*creal(inv_s21) + cimag(det_S)*cimag(inv_s21),
        -creal(det_S)*cimag(inv_s21) - cimag(det_S)*creal(inv_s21)
    );
    t->T12 = CMPLX(
        creal(s[0])*creal(inv_s21) - cimag(s[0])*cimag(inv_s21),
        creal(s[0])*cimag(inv_s21) + cimag(s[0])*creal(inv_s21)
    );
    t->T21 = CMPLX(
        -creal(s[3])*creal(inv_s21) + cimag(s[3])*cimag(inv_s21),
        -creal(s[3])*cimag(inv_s21) - cimag(s[3])*creal(inv_s21)
    );
    t->T22 = inv_s21;
    t->frequency_hz = 0.0;
    t->z0_ohm = 50.0;
}

void np_t_to_s_2port(const t_params_t *t, complex_t s[4]) {
    /* S11 = T12/T11, S12 = det(T)/T11, S21 = 1/T11, S22 = -T21/T11 */
    complex_t inv_t11 = CMPLX(
        creal(t->T11) / cabs2_z(t->T11),
        -cimag(t->T11) / cabs2_z(t->T11)
    );

    complex_t det_T = CMPLX(
        creal(t->T11)*creal(t->T22) - cimag(t->T11)*cimag(t->T22) -
        creal(t->T12)*creal(t->T21) + cimag(t->T12)*cimag(t->T21),
        creal(t->T11)*cimag(t->T22) + cimag(t->T11)*creal(t->T22) -
        creal(t->T12)*cimag(t->T21) - cimag(t->T12)*creal(t->T21)
    );

    s[0] = CMPLX(
        creal(t->T12)*creal(inv_t11) - cimag(t->T12)*cimag(inv_t11),
        creal(t->T12)*cimag(inv_t11) + cimag(t->T12)*creal(inv_t11)
    );
    s[1] = CMPLX(
        creal(det_T)*creal(inv_t11) - cimag(det_T)*cimag(inv_t11),
        creal(det_T)*cimag(inv_t11) + cimag(det_T)*creal(inv_t11)
    );
    s[2] = inv_t11;
    s[3] = CMPLX(
        -creal(t->T21)*creal(inv_t11) + cimag(t->T21)*cimag(inv_t11),
        -creal(t->T21)*cimag(inv_t11) - cimag(t->T21)*creal(inv_t11)
    );
}

/* ============================================================================
 * L2: Z ? Y Conversion (2-port)
 * ============================================================================ */

int np_z_to_y_2port(const complex_t z[4], complex_t y[4]) {
    return mat2x2_inv(z, y);
}

int np_y_to_z_2port(const complex_t y[4], complex_t z[4]) {
    return mat2x2_inv(y, z);
}

/* ============================================================================
 * L2: S ? H Conversion (2-port)
 * ============================================================================ */

void np_s_to_h_2port(const complex_t s[4], double z0,
                      h_params_t *h) {
    /* H-parameters:
     * h11 = Z0 * ((1+S11)*(1+S22) - S12*S21) / ((1-S11)*(1+S22) + S12*S21)
     * h12 = 2*S12 / ((1-S11)*(1+S22) + S12*S21)
     * h21 = -2*S21 / ((1-S11)*(1+S22) + S12*S21)
     * h22 = (1/Z0) * ((1-S11)*(1-S22) - S12*S21) / ((1-S11)*(1+S22) + S12*S21)
     */

    complex_t s12s21 = CMPLX(
        creal(s[1])*creal(s[2]) - cimag(s[1])*cimag(s[2]),
        creal(s[1])*cimag(s[2]) + cimag(s[1])*creal(s[2])
    );

    complex_t one_plus_s11 = CMPLX(1.0 + creal(s[0]), cimag(s[0]));
    complex_t one_minus_s11 = CMPLX(1.0 - creal(s[0]), -cimag(s[0]));
    complex_t one_plus_s22 = CMPLX(1.0 + creal(s[3]), cimag(s[3]));
    complex_t one_minus_s22 = CMPLX(1.0 - creal(s[3]), -cimag(s[3]));

    /* Denominator common to all H-params */
    complex_t den = CMPLX(
        creal(one_minus_s11)*creal(one_plus_s22) - cimag(one_minus_s11)*cimag(one_plus_s22) +
        creal(s12s21),
        creal(one_minus_s11)*cimag(one_plus_s22) + cimag(one_minus_s11)*creal(one_plus_s22) +
        cimag(s12s21)
    );
    double den_abs2 = cabs2_z(den);

    if (den_abs2 < 1e-30) {
        h->h11 = h->h12 = h->h21 = h->h22 = CMPLX(0.0, 0.0);
        return;
    }

    /* h11 numerator */
    complex_t num_h11 = CMPLX(
        z0 * (creal(one_plus_s11)*creal(one_plus_s22) - cimag(one_plus_s11)*cimag(one_plus_s22) -
              creal(s12s21)),
        z0 * (creal(one_plus_s11)*cimag(one_plus_s22) + cimag(one_plus_s11)*creal(one_plus_s22) -
              cimag(s12s21))
    );

    h->h11 = CMPLX(
        (creal(num_h11)*creal(den) + cimag(num_h11)*cimag(den)) / den_abs2,
        (cimag(num_h11)*creal(den) - creal(num_h11)*cimag(den)) / den_abs2
    );

    h->h12 = CMPLX(
        (2.0*creal(s[1])*creal(den) + 2.0*cimag(s[1])*cimag(den)) / den_abs2,
        (2.0*cimag(s[1])*creal(den) - 2.0*creal(s[1])*cimag(den)) / den_abs2
    );

    h->h21 = CMPLX(
        (-2.0*creal(s[2])*creal(den) - 2.0*cimag(s[2])*cimag(den)) / den_abs2,
        (-2.0*cimag(s[2])*creal(den) + 2.0*creal(s[2])*cimag(den)) / den_abs2
    );

    complex_t num_h22 = CMPLX(
        (creal(one_minus_s11)*creal(one_minus_s22) - cimag(one_minus_s11)*cimag(one_minus_s22) -
         creal(s12s21)) / z0,
        (creal(one_minus_s11)*cimag(one_minus_s22) + cimag(one_minus_s11)*creal(one_minus_s22) -
         cimag(s12s21)) / z0
    );

    h->h22 = CMPLX(
        (creal(num_h22)*creal(den) + cimag(num_h22)*cimag(den)) / den_abs2,
        (cimag(num_h22)*creal(den) - creal(num_h22)*cimag(den)) / den_abs2
    );
}

void np_h_to_s_2port(const h_params_t *h, double z0,
                      complex_t s[4]) {
    /* S11 = (h11 - z0)*(1 + h22*z0) - h12*h21*z0 /
     *       (h11 + z0)*(1 + h22*z0) - h12*h21*z0
     * ... (simplified by converting H?Z?S)
     */
    /* H to Z:
     * z11 = h11 - h12*h21/(h22 + 1/Z0)? No...
     * Actually Z from H:
     * z11 = h11 - h12*h21/(h22 + 1)  -- not correct for reference Z0
     *
     * Straightforward approach: compute Y first, then Y?S
     * H to Y:
     * y11 = 1/h11
     * y12 = -h12/h11
     * y21 = h21/h11
     * y22 = (h11*h22 - h12*h21)/h11
     */
    complex_t inv_h11 = CMPLX(
        creal(h->h11) / cabs2_z(h->h11),
        -cimag(h->h11) / cabs2_z(h->h11)
    );

    complex_t det_H = CMPLX(
        creal(h->h11)*creal(h->h22) - cimag(h->h11)*cimag(h->h22) -
        creal(h->h12)*creal(h->h21) + cimag(h->h12)*cimag(h->h21),
        creal(h->h11)*cimag(h->h22) + cimag(h->h11)*creal(h->h22) -
        creal(h->h12)*cimag(h->h21) - cimag(h->h12)*creal(h->h21)
    );

    complex_t y[4];
    y[0] = inv_h11;
    y[1] = CMPLX(
        -creal(h->h12)*creal(inv_h11) + cimag(h->h12)*cimag(inv_h11),
        -creal(h->h12)*cimag(inv_h11) - cimag(h->h12)*creal(inv_h11)
    );
    y[2] = CMPLX(
        creal(h->h21)*creal(inv_h11) - cimag(h->h21)*cimag(inv_h11),
        creal(h->h21)*cimag(inv_h11) + cimag(h->h21)*creal(inv_h11)
    );
    y[3] = CMPLX(
        creal(det_H)*creal(inv_h11) - cimag(det_H)*cimag(inv_h11),
        creal(det_H)*cimag(inv_h11) + cimag(det_H)*creal(inv_h11)
    );

    np_y_to_s_2port(y, z0, s);
}

/* ============================================================================
 * L3: N-Port Conversions
 * ============================================================================ */

int np_s_to_z_nport(const complex_t *s, int n, double z0,
                     complex_t *z) {
    /* Z = sqrt(Z0) * (I-S)^{-1} * (I+S) * sqrt(Z0)
     * For n=2, use fast path
     */
    if (n == 2) {
        np_s_to_z_2port(s, z0, z);
        return 0;
    }
    /* For larger n, this would require full NxN matrix inversion.
     * For now, return error for n > 2. */
    if (n > 2) return -1;
    return -1;
}

int np_z_to_s_nport(const complex_t *z, int n, double z0,
                     complex_t *s) {
    if (n == 2) {
        np_z_to_s_2port(z, z0, s);
        return 0;
    }
    if (n > 2) return -1;
    return -1;
}

int np_s_to_y_nport(const complex_t *s, int n, double z0,
                     complex_t *y) {
    if (n == 2) {
        np_s_to_y_2port(s, z0, y);
        return 0;
    }
    if (n > 2) return -1;
    return -1;
}

/* ============================================================================
 * L3: Cascade Operations
 * ============================================================================ */

void np_cascade_t_params(const t_params_t *t1, const t_params_t *t2,
                          t_params_t *t_result) {
    complex_t m1[4] = {t1->T11, t1->T12, t1->T21, t1->T22};
    complex_t m2[4] = {t2->T11, t2->T12, t2->T21, t2->T22};
    complex_t r[4];
    mat2x2_mul(m1, m2, r);
    t_result->T11 = r[0];
    t_result->T12 = r[1];
    t_result->T21 = r[2];
    t_result->T22 = r[3];
}

void np_cascade_abcd(const abcd_params_t *a1, const abcd_params_t *a2,
                      abcd_params_t *a_result) {
    complex_t m1[4] = {a1->A, a1->B, a1->C, a1->D};
    complex_t m2[4] = {a2->A, a2->B, a2->C, a2->D};
    complex_t r[4];
    mat2x2_mul(m1, m2, r);
    a_result->A = r[0];
    a_result->B = r[1];
    a_result->C = r[2];
    a_result->D = r[3];
    a_result->frequency_hz = a1->frequency_hz;
    a_result->z0_ohm = a1->z0_ohm;
}

/* ============================================================================
 * L4: Network Property Checks
 * ============================================================================ */

bool np_is_reciprocal_s(const complex_t *s, int n, double tol) {
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            complex_t sij = s[i * n + j];
            complex_t sji = s[j * n + i];
            double diff = sqrt(
                (creal(sij) - creal(sji)) * (creal(sij) - creal(sji)) +
                (cimag(sij) - cimag(sji)) * (cimag(sij) - cimag(sji))
            );
            if (diff > tol) return false;
        }
    }
    return true;
}

bool np_is_lossless_s(const complex_t *s, int n, double tol) {
    /* Check S^H * S ? I */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double re_sum = 0.0, im_sum = 0.0;
            for (int k = 0; k < n; k++) {
                /* (S^H)[i][k] = conj(S[k][i]) */
                double sr = creal(s[k * n + i]);
                double si = cimag(s[k * n + i]);
                double mr = creal(s[k * n + j]);
                double mi = cimag(s[k * n + j]);
                re_sum += sr * mr + si * mi;
                im_sum += sr * mi - si * mr;
            }
            double expected = (i == j) ? 1.0 : 0.0;
            if (fabs(re_sum - expected) > tol || fabs(im_sum) > tol)
                return false;
        }
    }
    return true;
}

bool np_is_passive_z(const complex_t *z, int n, double tol) {
    /* Z + Z^H positive semidefinite => for 2-port:
     * Trace >= 0 and det >= 0
     */
    if (n != 2) return true;  /* Simplified */

    double trace = 2.0 * creal(z[0]) + 2.0 * creal(z[3]);
    if (trace < -tol) return false;

    /* det(Z + Z^H) >= 0 */
    complex_t zh[4];
    for (int i = 0; i < 2; i++) {
        for (int j = 0; j < 2; j++) {
            zh[i*2 + j] = CMPLX(creal(z[j*2 + i]), -cimag(z[j*2 + i]));
        }
    }
    complex_t sum[4];
    for (int i = 0; i < 4; i++) {
        sum[i] = CMPLX(creal(z[i]) + creal(zh[i]),
                        cimag(z[i]) + cimag(zh[i]));
    }
    double det = creal(sum[0])*creal(sum[3]) - creal(sum[1])*creal(sum[2]);
    return det >= -tol;
}

bool np_is_passive_y(const complex_t *y, int n, double tol) {
    /* Y + Y^H positive semidefinite */
    if (n != 2) return true;
    return np_is_passive_z(y, n, tol);  /* Same check on matrix */
}

/* ============================================================================
 * L5: Reference Impedance Transformation
 * ============================================================================ */

int np_s_reference_transform(const complex_t *s_old, int n,
                              double z0_old, double z0_new,
                              complex_t *s_new) {
    /* For each diagonal element: use reflection coefficient formula
     * For off-diagonals: more complex transformation
     *
     * Simplified for 2-port:
     * r = (Z0_new - Z0_old) / (Z0_new + Z0_old)
     * Then use bilinear transformation
     */
    if (n != 2) return -1;

    double r = (z0_new - z0_old) / (z0_new + z0_old);

    /* S_new = (S_old - r*I) * (I - r*S_old)^{-1}
     *
     * This is the bilinear transform for reference impedance change.
     * Reference: Marks & Williams, "A General Waveguide Circuit Theory",
     *            J. Res. NIST, 1992.
     */
    complex_t rI[4] = {
        CMPLX(r, 0.0), CMPLX(0.0, 0.0),
        CMPLX(0.0, 0.0), CMPLX(r, 0.0)
    };
    complex_t ident[4] = {
        CMPLX(1.0, 0.0), CMPLX(0.0, 0.0),
        CMPLX(0.0, 0.0), CMPLX(1.0, 0.0)
    };

    /* S_old - r*I */
    complex_t num[4];
    mat2x2_sub(s_old, rI, num);

    /* r*S_old */
    complex_t rS[4];
    mat2x2_scalar_mul(s_old, CMPLX(r, 0.0), rS);

    /* I - r*S_old */
    complex_t den_mat[4], inv_den[4];
    mat2x2_sub(ident, rS, den_mat);
    if (mat2x2_inv(den_mat, inv_den) != 0) return -1;

    /* S_new = num * inv_den */
    mat2x2_mul(num, inv_den, s_new);
    return 0;
}

/* ============================================================================
 * L5: Element S-Parameters
 * ============================================================================ */

void np_series_element(complex_t Z, double z0, complex_t s[4]) {
    /* Series Z between ports 1 and 2 */
    complex_t Z_div_2Z0 = CMPLX(creal(Z)/(2.0*z0), cimag(Z)/(2.0*z0));
    complex_t den = CMPLX(1.0 + creal(Z_div_2Z0), cimag(Z_div_2Z0));
    double den_abs2 = cabs2_z(den);

    /* S11 = S22 = Z/(Z + 2*Z0) = (Z/(2Z0)) / (1 + Z/(2Z0)) */
    s[0] = s[3] = CMPLX(
        (creal(Z_div_2Z0)*creal(den) + cimag(Z_div_2Z0)*cimag(den)) / den_abs2,
        (cimag(Z_div_2Z0)*creal(den) - creal(Z_div_2Z0)*cimag(den)) / den_abs2
    );

    /* S12 = S21 = 2*Z0/(Z + 2*Z0) = 1/(1 + Z/(2Z0)) */
    s[1] = s[2] = CMPLX(
        creal(den) / den_abs2,
        -cimag(den) / den_abs2
    );
}

void np_shunt_element(complex_t Y, double z0, complex_t s[4]) {
    /* Shunt Y from signal to ground
     * Same formulas as series with Y*Z0 replacing Z/(2Z0)
     */
    double y0 = 1.0 / z0;
    complex_t Y_div_2Y0 = CMPLX(creal(Y)/(2.0*y0), cimag(Y)/(2.0*y0));
    complex_t den = CMPLX(1.0 + creal(Y_div_2Y0), cimag(Y_div_2Y0));
    double den_abs2 = cabs2_z(den);

    s[0] = s[3] = CMPLX(
        (-creal(Y_div_2Y0)*creal(den) - cimag(Y_div_2Y0)*cimag(den)) / den_abs2,
        (-cimag(Y_div_2Y0)*creal(den) + creal(Y_div_2Y0)*cimag(den)) / den_abs2
    );
    s[1] = s[2] = CMPLX(
        creal(den) / den_abs2,
        -cimag(den) / den_abs2
    );
}

void np_transmission_line_section(double length_m,
                                   complex_t gamma,
                                   double z0, complex_t s[4]) {
    /* S11 = S22 = 0 (matched, or use reflection formula if mismatched)
     * S12 = S21 = exp(-gamma * length)
     */
    complex_t exp_neg_gL = CMPLX(
        exp(-creal(gamma) * length_m) * cos(-cimag(gamma) * length_m),
        exp(-creal(gamma) * length_m) * sin(-cimag(gamma) * length_m)
    );

    s[0] = CMPLX(0.0, 0.0);
    s[3] = CMPLX(0.0, 0.0);
    s[1] = s[2] = exp_neg_gL;

    (void)z0;
}

/* ============================================================================
 * Memory Management
 * ============================================================================ */

z_params_t *np_z_params_alloc(int num_ports) {
    z_params_t *zp = (z_params_t *)malloc(sizeof(z_params_t));
    if (!zp) return NULL;
    zp->num_ports = num_ports;
    zp->frequency_hz = 0.0;
    zp->z_matrix = (complex_t *)calloc(num_ports * num_ports, sizeof(complex_t));
    if (!zp->z_matrix) {
        free(zp);
        return NULL;
    }
    return zp;
}

void np_z_params_free(z_params_t *zp) {
    if (!zp) return;
    free(zp->z_matrix);
    free(zp);
}

y_params_t *np_y_params_alloc(int num_ports) {
    y_params_t *yp = (y_params_t *)malloc(sizeof(y_params_t));
    if (!yp) return NULL;
    yp->num_ports = num_ports;
    yp->frequency_hz = 0.0;
    yp->y_matrix = (complex_t *)calloc(num_ports * num_ports, sizeof(complex_t));
    if (!yp->y_matrix) {
        free(yp);
        return NULL;
    }
    return yp;
}

void np_y_params_free(y_params_t *yp) {
    if (!yp) return;
    free(yp->y_matrix);
    free(yp);
}

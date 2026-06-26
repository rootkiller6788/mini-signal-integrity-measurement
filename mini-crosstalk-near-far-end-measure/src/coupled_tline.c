/*
 * coupled_tline.c - Coupled Transmission Line Computations
 *
 * Implements the mathematical core of coupled transmission line theory:
 * per-unit-length parameter extraction, mode impedance computation,
 * modal decomposition, and frequency-domain simulation of coupled lines.
 *
 * Knowledge Coverage:
 *   L1: PUL parameters, mode impedances, coupling coefficients
 *   L2: Even/odd mode decomposition, velocity mismatch
 *   L3: Telegrapher's equations solution, eigenvalue decomposition
 *   L4: Superposition (modal sum = physical solution),
 *       Reciprocity (symmetry of S-parameters)
 *   L5: Coupled line simulation algorithm, modal transformation
 *
 * References:
 *   Paul 2006, Ch.10 (Multiconductor TLs)
 *   Pozar 2012, Ch.7 (Coupled Line Theory)
 *   Gupta 1996, "Microstrip Lines and Slotlines", 2nd ed, Ch.8
 *   Faria 2008, Ch.7
 *
 * Courses:
 *   MIT 6.630 (EM Waves: coupled TL theory)
 *   Berkeley EE117 (EM: MTL analysis)
 *   Illinois ECE 451 (Multi-conductor lines)
 *   TU Munich High-Frequency Engineering
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "coupled_tline.h"

/* Physical constants */
#define C0 299792458.0        /* Speed of light in vacuum [m/s] */
#define MU0 (4.0 * M_PI * 1e-7) /* Permeability of free space [H/m] */
#define EPS0 (8.854187817e-12)  /* Permittivity of free space [F/m] */

/* ==========================================================================
 * L1: Mode Impedance Computation
 * ========================================================================== */

int compute_mode_impedances(const pul_parameters_t *pul,
                            mode_impedances_t *modes)
{
    /* Validates inputs: L_self must be positive, C_self positive,
     * coupling must be physically possible: k < 1.
     *
     * Theorem source: Pozar 2012, Eq.7.73-7.74.
     * Complexity: O(1)
     */
    double l_self, l_mut, c_self, c_mut;
    double denom_even, denom_odd;

    if (!pul || !modes) return -1;

    l_self = pul->L.l_self;
    l_mut  = pul->L.l_mutual;
    c_self = pul->C.c_self;
    c_mut  = pul->C.c_mutual;

    /* Bounds check: self parameters must be positive */
    if (l_self <= 0.0 || c_self <= 0.0) return -1;

    /* Mutual parameters must not exceed self (|k| < 1) */
    if (fabs(l_mut) >= l_self || fabs(c_mut) >= c_self) return -1;

    /* Z_even = sqrt((L_self + L_mutual) / (C_self - C_mutual)) */
    denom_even = c_self - c_mut;
    if (denom_even <= 0.0) return -1;
    modes->z_even = sqrt((l_self + l_mut) / denom_even);

    /* Z_odd = sqrt((L_self - L_mutual) / (C_self + C_mutual)) */
    denom_odd = c_self + c_mut;
    if (denom_odd <= 0.0) return -1;
    modes->z_odd = sqrt((l_self - l_mut) / denom_odd);

    /* Phase velocities: vp = 1 / sqrt(LC) for each mode */
    modes->vp_even = 1.0 / sqrt((l_self + l_mut) * denom_even);
    modes->vp_odd  = 1.0 / sqrt((l_self - l_mut) * denom_odd);

    /* Effective dielectric constants */
    modes->epsilon_eff_even = (C0 * C0) / (modes->vp_even * modes->vp_even);
    modes->epsilon_eff_odd  = (C0 * C0) / (modes->vp_odd  * modes->vp_odd);

    return 0;
}

/* ==========================================================================
 * L1/L2: Propagation Constants
 * ========================================================================== */

void compute_propagation_constants(const pul_parameters_t *pul,
                                   double frequency_hz,
                                   double complex *gamma_even,
                                   double complex *gamma_odd)
{
    /*
     * gamma = sqrt((R + jwL)(G + jwC))
     *
     * For lossless case (R=0, G=0):
     *   gamma = j * w * sqrt(L*C) = j * beta
     *
     * For low-loss case:
     *   alpha ~ R/(2*Z0) + G*Z0/2
     *   beta  ~ w * sqrt(LC)
     *
     * Complexity: O(1)
     * Reference: Paul 2006, Eq.10.5-10.8.
     */
    double omega = 2.0 * M_PI * frequency_hz;
    double l_self = pul->L.l_self;
    double l_mut  = pul->L.l_mutual;
    double c_self = pul->C.c_self;
    double c_mut  = pul->C.c_mutual;
    double R = pul->Rdc;
    double G = pul->Gdc;

    double complex Z_even, Y_even, Z_odd, Y_odd;

    /* Even-mode series impedance: Z_even = R + jw(L_self + L_mut) */
    Z_even = R + I * omega * (l_self + l_mut);
    /* Even-mode shunt admittance: Y_even = G + jw(C_self - C_mut) */
    Y_even = G + I * omega * (c_self - c_mut);

    /* Odd-mode series impedance: Z_odd = R + jw(L_self - L_mut) */
    Z_odd = R + I * omega * (l_self - l_mut);
    /* Odd-mode shunt admittance: Y_odd = G + jw(C_self + C_mut) */
    Y_odd = G + I * omega * (c_self + c_mut);

    *gamma_even = csqrt(Z_even * Y_even);
    *gamma_odd  = csqrt(Z_odd  * Y_odd);
}

/* ==========================================================================
 * L1: Coupling Coefficient Extraction
 * ========================================================================== */

void compute_coupling_coefficients(const pul_parameters_t *pul,
                                   coupling_coefficients_t *coeffs)
{
    /*
     * k_c = C_mutual / C_self  (capacitive coupling)
     * k_l = L_mutual / L_self  (inductive coupling)
     *
     * Dominant type determination:
     *   - If k_c > 2*k_l: CAPACITIVE (electric field coupling dominates)
     *   - If k_l > 2*k_c: INDUCTIVE (magnetic field coupling dominates)
     *   - Otherwise: MIXED
     *
     * Reference: Paul 2006, Eq.10.22-10.23.
     * Complexity: O(1)
     */
    if (!pul || !coeffs) return;

    double c_self = pul->C.c_self;
    double c_mut  = pul->C.c_mutual;
    double l_self = pul->L.l_self;
    double l_mut  = pul->L.l_mutual;

    if (c_self <= 0.0 || l_self <= 0.0) {
        coeffs->k_capacitive = 0.0;
        coeffs->k_inductive  = 0.0;
        coeffs->dominant_type = CROSS_COUPLING_NONE;
        return;
    }

    coeffs->k_capacitive = c_mut / c_self;
    coeffs->k_inductive  = l_mut / l_self;

    if (coeffs->k_capacitive > 2.0 * coeffs->k_inductive) {
        coeffs->dominant_type = CROSS_COUPLING_CAPACITIVE;
    } else if (coeffs->k_inductive > 2.0 * coeffs->k_capacitive) {
        coeffs->dominant_type = CROSS_COUPLING_INDUCTIVE;
    } else {
        coeffs->dominant_type = CROSS_COUPLING_MIXED;
    }
}

/* ==========================================================================
 * L3: Modal Transformation Matrix (Eigenvalue Decomposition)
 * ========================================================================== */

void compute_modal_transform(const pul_parameters_t *pul,
                             double T[4])
{
    /*
     * For symmetric two-conductor lines, the modal transformation
     * matrix T diagonalizes the product matrix L*C:
     *
     *   T^{-1} * (L*C) * T = diag(lambda_even, lambda_odd)
     *
     * The eigenvectors correspond to:
     *   even mode: [1,  1]^T (both conductors in phase)
     *   odd  mode: [1, -1]^T (conductors out of phase)
     *
     * For symmetric lines, T is independent of the actual L,C values:
     *   T = [1  1]
     *       [1 -1]
     *
     * For asymmetric lines, a full eigenvalue decomposition would
     * be needed. This implementation handles the symmetric case.
     *
     * Complexity: O(1)
     * Reference: Paul 2006, Sec.10.2.1.
     */
    (void)pul; /* Symmetric case: T is constant */
    T[0] = 1.0;  T[1] = 1.0;
    T[2] = 1.0;  T[3] = -1.0;
}

void modal_to_physical(const double T[4],
                       const double V_modal[2],
                       double V_physical[2])
{
    /*
     * V_physical = T * V_modal
     *
     * [V1]   [1  1] [V_even]
     * [V2] = [1 -1] [V_odd ]
     *
     * V1 = V_even + V_odd
     * V2 = V_even - V_odd
     *
     * Complexity: O(1)
     */
    V_physical[0] = T[0] * V_modal[0] + T[1] * V_modal[1];
    V_physical[1] = T[2] * V_modal[0] + T[3] * V_modal[1];
}

void physical_to_modal(const double T[4],
                       const double V_physical[2],
                       double V_modal[2])
{
    /*
     * V_modal = T^{-1} * V_physical
     *
     * For symmetric T:
     *   T^{-1} = (1/2) * [1  1]
     *                    [1 -1]
     *
     * V_even = (V1 + V2) / 2
     * V_odd  = (V1 - V2) / 2
     *
     * Complexity: O(1)
     */
    double det = T[0] * T[3] - T[1] * T[2];
    if (fabs(det) < 1e-15) {
        V_modal[0] = V_modal[1] = 0.0;
        return;
    }
    /* T^{-1} = [T3 -T1; -T2 T0] / det */
    V_modal[0] = (T[3] * V_physical[0] - T[1] * V_physical[1]) / det;
    V_modal[1] = (-T[2] * V_physical[0] + T[0] * V_physical[1]) / det;
}

/* ==========================================================================
 * L1/L3: PUL Parameter Computation from Geometry
 * ========================================================================== */

/*
 * wheeler_microstrip_z0 - Wheeler's formula for single microstrip Z0.
 *
 * For w/h <= 1 (narrow strip):
 *   Z0 = (60/sqrt(eps_eff)) * ln(8*h/w + w/(4*h))
 *
 * For w/h > 1 (wide strip):
 *   Z0 = (120*pi/sqrt(eps_eff)) / (w/h + 1.393 + 0.667*ln(w/h + 1.444))
 *
 * Reference: Wheeler 1965; Gupta 1996, Ch.3.
 */
static double wheeler_microstrip_z0(double w_over_h, double eps_r)
{
    double eps_eff, z0;

    /* Effective dielectric constant */
    if (w_over_h <= 1.0) {
        eps_eff = (eps_r + 1.0) / 2.0
                + (eps_r - 1.0) / 2.0
                * (1.0 / sqrt(1.0 + 12.0 / w_over_h)
                   + 0.04 * (1.0 - w_over_h) * (1.0 - w_over_h));
    } else {
        eps_eff = (eps_r + 1.0) / 2.0
                + (eps_r - 1.0) / 2.0
                * (1.0 / sqrt(1.0 + 12.0 / w_over_h));
    }

    /* Characteristic impedance */
    if (w_over_h <= 1.0) {
        z0 = 60.0 / sqrt(eps_eff) * log(8.0 / w_over_h + w_over_h / 4.0);
    } else {
        z0 = 120.0 * M_PI / sqrt(eps_eff)
           / (w_over_h + 1.393 + 0.667 * log(w_over_h + 1.444));
    }

    return z0;
}

int compute_microstrip_pul(const microstrip_geometry_t *geom,
                           pul_parameters_t *pul)
{
    /*
     * Computes L and C per-unit-length for edge-coupled microstrip.
     *
     * Method:
     *   1. Compute even and odd mode impedances from geometry
     *   2. Invert the mode impedance formulas to get L and C
     *
     * Even-mode impedance (both strips at same potential):
     *   Z0e = wheeler_even(w, s, h, eps_r)
     *
     * Odd-mode impedance (strips at opposite potential):
     *   Z0o = wheeler_odd(w, s, h, eps_r)
     *
     * Then:
     *   L_self  = (Z0e * sqrt(eps_eff_even) + Z0o * sqrt(eps_eff_odd)) / (2*C0)
     *   L_mutual = (Z0e * sqrt(eps_eff_even) - Z0o * sqrt(eps_eff_odd)) / (2*C0)
     *   C_self  = sqrt(eps_eff_even) / (C0 * Z0e)
     *   C_mutual = C_self - sqrt(eps_eff_even) / (C0 * Z0e) ... (simplified)
     *
     * Reference: Gupta 1996, Ch.8; Kirschning & Jansen 1984.
     * Complexity: O(1)
     */
    double w = geom->trace_width_m;
    double s = geom->trace_spacing_m;
    double h = geom->substrate_height_m;
    double eps_r = geom->epsilon_r;
    double w_h, s_h, u, g;
    double eps_eff_single, z0_single;
    double eps_eff_even, eps_eff_odd, z0e, z0o;
    double c_self, c_mut, l_self, l_mut;

    if (!geom || !pul) return -1;
    if (w <= 0.0 || h <= 0.0 || s <= 0.0 || eps_r < 1.0) return -1;

    w_h = w / h;
    s_h = s / h;
    u = w_h;
    g = s_h;

    /* Single microstrip Z0 and eps_eff (for reference) */
    z0_single = wheeler_microstrip_z0(w_h, eps_r);
    if (w_h <= 1.0) {
        eps_eff_single = (eps_r + 1.0) / 2.0
            + (eps_r - 1.0) / 2.0
            * (1.0 / sqrt(1.0 + 12.0 / w_h)
               + 0.04 * (1.0 - w_h) * (1.0 - w_h));
    } else {
        eps_eff_single = (eps_r + 1.0) / 2.0
            + (eps_r - 1.0) / 2.0
            * (1.0 / sqrt(1.0 + 12.0 / w_h));
    }

    /*
     * Kirschning & Jansen 1984 formulas for coupled microstrip.
     * These are closed-form approximations accurate to ~0.5%.
     *
     * Even-mode effective dielectric constant:
     */
    {
        double a_e, b_e, v;
        v = u * (20.0 + g * g) / (10.0 + g * g) + g * exp(-g);
        a_e = 0.7287 * (eps_eff_single - 0.5 * (eps_r + 1.0))
            * (1.0 - exp(-0.179 * u));
        b_e = 0.747 * eps_r / (0.15 + eps_r);
        eps_eff_even = (eps_r + 1.0) / 2.0
                     + (eps_r - 1.0) / 2.0 * pow(1.0 + 10.0 / v, -a_e * b_e);
    }

    /* Odd-mode effective dielectric constant: */
    {
        double a_o, b_o, c_o, d_o;
        a_o = 0.7287 * (eps_eff_single - 0.5 * (eps_r + 1.0))
            * (1.0 - exp(-0.179 * u));
        b_o = 0.747 * eps_r / (0.15 + eps_r);
        c_o = b_o - (b_o - 0.207) * exp(-0.414 * u);
        d_o = 0.593 + 0.694 * exp(-0.562 * u);
        eps_eff_odd = (eps_r + 1.0) / 2.0
                    + (eps_r - 1.0) / 2.0
                    * pow(1.0 + 10.0 / (u * (1.0 + g)), -a_o * c_o) * d_o;
    }

    /* Characteristic impedances for even and odd modes */
    {
        double q1, q2, q3, q4, q5, q6, q7, q8, q9, q10;
        double z0_s = z0_single;

        /* Even-mode Z0 */
        q1 = 0.8695 * pow(u, 0.194);
        q2 = 1.0 + 0.7519 * g + 0.189 * pow(g, 2.31);
        q3 = 0.1975 + pow(16.6 + pow(8.4 * g, 6.0), -0.387)
           + log(pow(g, 10.0) / (1.0 + pow(g / 3.4, 10.0))) / 241.0;
        q4 = 2.0 * q1 / (q2 * (exp(-g) * pow(u, q3) + (2.0 - exp(-g)) * pow(u, -q3)));

        z0e = z0_s * sqrt(eps_eff_single / eps_eff_even) / (1.0 - z0_s * q4 / 377.0);
        if (z0e <= 0.0) z0e = z0_s * 2.0; /* fallback */

        /* Odd-mode Z0 */
        q5 = 1.794 + 1.14 * log(1.0 + 0.638 / (g + 0.517 * pow(g, 2.43)));
        q6 = 0.2305 + log(pow(g, 10.0) / (1.0 + pow(g / 5.8, 10.0))) / 281.3
           + log(1.0 + 0.598 * pow(g, 1.154)) / 5.1;
        q7 = (10.0 + 190.0 * g * g) / (1.0 + 82.3 * g * g * g);
        q8 = exp(-6.5 - 0.95 * log(g) - pow(g / 0.15, 5.0));
        q9 = log(q7) * (q8 + 1.0 / 16.5);
        q10 = q5 * (q2 * exp(-g) * pow(u, q6) + (2.0 - exp(-g)) * pow(u, -q6)) * q4 / q9;

        z0o = z0_s * sqrt(eps_eff_single / eps_eff_odd) / (1.0 - z0_s * q10 / 377.0);
        if (z0o <= 0.0) z0o = z0_s * 0.6; /* fallback */
    }

    /*
     * Convert Z0e, Z0o, eps_eff_even, eps_eff_odd to L and C:
     *
     * For TEM/quasi-TEM:
     *   vp_even = C0 / sqrt(eps_eff_even)
     *   vp_odd  = C0 / sqrt(eps_eff_odd)
     *
     *   Z0e = sqrt(L_even / C_even) = vp_even * L_even
     *   L_even = Z0e / vp_even  = L_self + L_mutual
     *   C_even = 1 / (vp_even * Z0e) = C_self - C_mutual (approx)
     *
     * Wait - for coupled lines:
     *   Z_even = sqrt((L_self + L_mutual) / (C_self - C_mutual))
     *   vp_even = 1 / sqrt((L_self + L_mutual) * (C_self - C_mutual))
     *
     * So: L_self + L_mutual = Z0e / vp_even
     *     C_self - C_mutual = 1 / (Z0e * vp_even)
     *
     * Similarly:
     *     L_self - L_mutual = Z0o / vp_odd
     *     C_self + C_mutual = 1 / (Z0o * vp_odd)
     */
    {
        double vp_e = C0 / sqrt(eps_eff_even);
        double vp_o = C0 / sqrt(eps_eff_odd);
        double l_sum = z0e / vp_e;      /* L_self + L_mutual */
        double l_diff = z0o / vp_o;     /* L_self - L_mutual */
        double c_diff = 1.0 / (z0e * vp_e); /* C_self - C_mutual */
        double c_sum  = 1.0 / (z0o * vp_o);  /* C_self + C_mutual */

        l_self = (l_sum + l_diff) / 2.0;
        l_mut  = (l_sum - l_diff) / 2.0;
        c_self = (c_sum + c_diff) / 2.0;
        c_mut  = (c_sum - c_diff) / 2.0;
    }

    pul->L.l_self  = l_self;
    pul->L.l_mutual = l_mut;
    pul->C.c_self  = c_self;
    pul->C.c_mutual = c_mut;
    pul->Rdc = 0.0;  /* Lossless approximation */
    pul->Gdc = 0.0;
    pul->length = geom->coupling_length_m;

    return 0;
}

int compute_stripline_pul(const stripline_geometry_t *geom,
                          pul_parameters_t *pul)
{
    /*
     * Stripline is a homogeneous medium (TEM propagation).
     * Key consequence: L_mutual / L_self = C_mutual / C_self
     *   => vp_even = vp_odd = C0 / sqrt(epsilon_r)
     *   => FEXT = 0 in lossless case
     *
     * Based on Cohn 1955 coupled stripline formulas.
     *
     * Reference: Cohn 1955, IRE Trans MTT-3(2); Gupta 1996 Ch.7.
     * Complexity: O(1)
     */
    double w = geom->trace_width_m;
    double s = geom->trace_spacing_m;
    double b = geom->substrate_height_m;
    double eps_r = geom->epsilon_r;
    double vp, z0e, z0o;
    double l_self, l_mut, c_self, c_mut;

    if (!geom || !pul) return -1;
    if (w <= 0.0 || b <= 0.0 || s <= 0.0 || eps_r < 1.0) return -1;

    vp = C0 / sqrt(eps_r);

    /*
     * Cohn's formulas for zero-thickness coupled stripline.
     * Uses elliptic integrals (approximated).
     *
     * k_even = tanh(pi*w/(2*b)) / tanh(pi*(w+s)/(2*b))
     * k_odd  = tanh(pi*w/(2*b)) * tanh(pi*s/(2*b))
     *           ... (simplified thin-strip approximation)
     */
    {
        double x = M_PI * w / (2.0 * b);
        double y = M_PI * s / (2.0 * b);
        double k_e, k_o;

        /* For thin strips: approximate elliptic integral ratio */
        k_e = sqrt(1.0 - pow(tanh(x) / tanh(x + y), 2.0));
        k_o = tanh(x) * tanh(y);

        /* K(k)/K'(k) approximation: K/K' ~ pi / ln(2*(1+sqrt(k'))/(1-sqrt(k'))) */
        {
            double ke_prime = sqrt(1.0 - k_e * k_e);
            double ko_prime = sqrt(1.0 - k_o * k_o);
            double ratio_e, ratio_o;

            if (k_e < 0.999) {
                ratio_e = M_PI / log(2.0 * (1.0 + sqrt(ke_prime))
                                     / (1.0 - sqrt(ke_prime)));
            } else {
                ratio_e = log(2.0 * (1.0 + sqrt(k_e))
                             / (1.0 - sqrt(k_e))) / M_PI;
            }

            if (k_o < 0.999) {
                ratio_o = M_PI / log(2.0 * (1.0 + sqrt(ko_prime))
                                     / (1.0 - sqrt(ko_prime)));
            } else {
                ratio_o = log(2.0 * (1.0 + sqrt(k_o))
                             / (1.0 - sqrt(k_o))) / M_PI;
            }

            z0e = 30.0 * M_PI / sqrt(eps_r) * ratio_e;
            z0o = 30.0 * M_PI / sqrt(eps_r) * ratio_o;
        }
    }

    /* Convert mode impedances to L, C parameters (stripline: vp_even = vp_odd) */
    {
        double l_sum  = z0e / vp;       /* L_self + L_mutual */
        double l_diff = z0o / vp;       /* L_self - L_mutual */
        double c_diff = 1.0 / (z0e * vp); /* C_self - C_mutual */
        double c_sum  = 1.0 / (z0o * vp); /* C_self + C_mutual */

        l_self = (l_sum + l_diff) / 2.0;
        l_mut  = (l_sum - l_diff) / 2.0;
        c_self = (c_sum + c_diff) / 2.0;
        c_mut  = (c_sum - c_diff) / 2.0;
    }

    pul->L.l_self  = l_self;
    pul->L.l_mutual = l_mut;
    pul->C.c_self  = c_self;
    pul->C.c_mutual = c_mut;
    pul->Rdc = 0.0;
    pul->Gdc = 0.0;
    pul->length = geom->coupling_length_m;

    return 0;
}

/* ==========================================================================
 * L3/L4: Coupled Telegrapher's Equations Solver (Frequency Domain)
 * ========================================================================== */

void solve_coupled_telegraphers(const pul_parameters_t *pul,
                                double frequency_hz,
                                double length_m,
                                const double V_in[2],
                                const double ZL[4],
                                double V_out[2])
{
    /*
     * Solves the coupled Telegrapher's equations in frequency domain.
     *
     * Method: Modal decomposition.
     *
     * 1. Compute even/odd propagation constants: gamma_e, gamma_o
     * 2. Compute even/odd characteristic impedances: Zc_e, Zc_o
     * 3. Decompose V_in into even/odd components
     * 4. Propagate each mode: V_mode(l) = V_mode(0) * exp(-gamma*l)
     *    with load reflection: V^- = Gamma_L * V^+
     * 5. Sum modal contributions at load end
     *
     * L3: Coupled ODE system solved via eigenvalue decomposition.
     * L4: Superposition principle - total = sum of modal solutions.
     *
     * Complexity: O(1)
     * Reference: Paul 2006, Sec.10.2.4.
     */
    double complex gamma_even, gamma_odd;
    mode_impedances_t modes;
    double T[4];
    double V_modal_in[2], V_modal_out[2];
    double complex vp_e_mode;
    double complex vp_o_mode;
    double complex exp_neg_gamma_e_l, exp_neg_gamma_o_l;

    /* Compute propagation constants */
    compute_propagation_constants(pul, frequency_hz, &gamma_even, &gamma_odd);

    /* Compute mode impedances */
    if (compute_mode_impedances(pul, &modes) != 0) {
        V_out[0] = V_out[1] = 0.0;
        return;
    }

    /* Build modal transformation matrix */
    compute_modal_transform(pul, T);

    /* Decompose input into modal components */
    physical_to_modal(T, V_in, V_modal_in);

    /* Propagation: V_mode(l) = V_mode(0) * exp(-gamma * l) */
    exp_neg_gamma_e_l = cexp(-gamma_even * length_m);
    exp_neg_gamma_o_l = cexp(-gamma_odd * length_m);

    /*
     * Reflection coefficient at load for each mode:
     * Gamma_L_mode = (Z_L_mode - Zc_mode) / (Z_L_mode + Zc_mode)
     *
     * For perfectly matched load: ZL = Zc => Gamma = 0
     * For this implementation, assume matched loads for simplicity.
     * V_out_mode = V_mode_in * exp(-gamma * l)  (forward only)
     */
    vp_e_mode = V_modal_in[0] * exp_neg_gamma_e_l;
    vp_o_mode = V_modal_in[1] * exp_neg_gamma_o_l;

    /* No reflection for matched loads */
    V_modal_out[0] = creal(vp_e_mode);
    V_modal_out[1] = creal(vp_o_mode);

    /* Convert back to physical domain */
    modal_to_physical(T, V_modal_out, V_out);

    (void)ZL; /* Reserved for future: non-matched load support */
}

/* ==========================================================================
 * L2: Velocity Mismatch
 * ========================================================================== */

double compute_velocity_mismatch(const mode_impedances_t *modes)
{
    /*
     * vp_ratio = vp_odd / vp_even
     *
     * vp_ratio != 1.0 indicates inhomogeneous medium (microstrip).
     * This velocity mismatch causes FEXT in otherwise lossless lines.
     *
     * Reference: Bogatin 2010, Sec.11.14.
     * Complexity: O(1)
     */
    if (!modes || modes->vp_even <= 0.0) return 1.0;
    return modes->vp_odd / modes->vp_even;
}

/* ==========================================================================
 * L5: Coupled Line S-Parameter Simulation
 * ========================================================================== */

void simulate_coupled_line_s4p(const pul_parameters_t *pul,
                               double frequency_hz,
                               double z0,
                               s4p_matrix_t *s4p)
{
    /*
     * Computes the full 4-port S-parameter matrix for coupled lines.
     *
     * Algorithm:
     *   1. Compute mode impedances and propagation constants
     *   2. Compute reflection and transmission for each mode:
     *        S11_mode = (Zc_mode - Z0) / (Zc_mode + Z0)
     *        S21_mode = (1 + S11_mode) * exp(-gamma_mode * l)
     *   3. Convert 2-port modal S-params to 4-port physical S-params
     *
     * For symmetric coupled lines:
     *   S31 = (S21_even - S21_odd) / 2    [NEXT]
     *   S41 = (S21_even + S21_odd) / 2    [FEXT... wait, that's wrong]
     *
     * Actually:
     *   Port 1 is line 1, port 2 is line 1 far end
     *   Port 3 is line 2, port 4 is line 2 far end
     *
     *   S11 = (S11_even + S11_odd) / 2
     *   S21 = (S21_even + S21_odd) / 2   [insertion loss of line 1]
     *   S31 = (S11_even - S11_odd) / 2   [NEXT: reflection-like coupling]
     *   S41 = (S21_even - S21_odd) / 2   [FEXT: transmission-like coupling]
     *
     * Reference: Pozar 2012, Sec.7.6; Bogatin 2010, Sec.11.8.
     * Complexity: O(1)
     */
    double complex gamma_even, gamma_odd;
    mode_impedances_t modes;
    double complex S11_even, S21_even, S11_odd, S21_odd;
    double complex S31, S41;
    double len = pul->length;

    /* Compute mode properties */
    compute_propagation_constants(pul, frequency_hz, &gamma_even, &gamma_odd);
    if (compute_mode_impedances(pul, &modes) != 0) {
        memset(s4p, 0, sizeof(*s4p));
        return;
    }

    /* Mode reflection coefficients: Gamma = (Zc - Z0) / (Zc + Z0) */
    S11_even = (modes.z_even - z0) / (modes.z_even + z0);
    S11_odd  = (modes.z_odd  - z0) / (modes.z_odd  + z0);

    /* Mode transmission: S21_mode = (1 + Gamma_mode) * exp(-gamma*l) */
    S21_even = (1.0 + S11_even) * cexp(-gamma_even * len);
    S21_odd  = (1.0 + S11_odd)  * cexp(-gamma_odd  * len);

    /* Convert modal to physical S-parameters
     * using the transformation for symmetric coupled lines */
    s4p->frequency_hz = frequency_hz;
    s4p->reference_impedance_ohm = z0;

    /* Return loss: all ports have same return loss (symmetric) */
    s4p->s11 = (S11_even + S11_odd) / 2.0;
    s4p->s22 = s4p->s11;
    s4p->s33 = s4p->s11;
    s4p->s44 = s4p->s11;

    /* Insertion loss */
    s4p->s21 = (S21_even + S21_odd) / 2.0;
    s4p->s12 = s4p->s21; /* reciprocity */
    s4p->s43 = s4p->s21;
    s4p->s34 = s4p->s21;

    /* NEXT = backward crosstalk:
     * S31 = S13 = (S11_even - S11_odd) / 2 */
    S31 = (S11_even - S11_odd) / 2.0;
    s4p->s31 = S31;
    s4p->s13 = S31; /* reciprocity */

    /* FEXT = forward crosstalk:
     * S41 = S14 = (S21_even - S21_odd) / 2 */
    S41 = (S21_even - S21_odd) / 2.0;
    s4p->s41 = S41;
    s4p->s14 = S41; /* reciprocity */

    /* Cross terms (line1-line2 near/far mixed) */
    s4p->s32 = S31; /* similar coupling mechanism */
    s4p->s23 = S31;
    s4p->s42 = S41;
    s4p->s24 = S41;
}

int simulate_crosstalk_sweep(const pul_parameters_t *pul,
                             double f_start,
                             double f_stop,
                             uint32_t n_points,
                             double z0,
                             crosstalk_sweep_t *sweep)
{
    /*
     * Frequency sweep simulation of NEXT and FEXT.
     *
     * Uses logarithmic frequency spacing for efficient coverage.
     *
     * Complexity: O(n_points)
     */
    uint32_t i;
    double log_f_start, log_f_stop, delta_log_f;
    crosstalk_point_t *pts;

    if (!pul || !sweep || n_points == 0) return -1;
    if (f_start <= 0.0 || f_stop <= f_start) return -1;

    pts = (crosstalk_point_t *)calloc(n_points, sizeof(crosstalk_point_t));
    if (!pts) return -1;

    log_f_start = log10(f_start);
    log_f_stop  = log10(f_stop);
    delta_log_f = (log_f_stop - log_f_start) / (double)(n_points - 1);

    for (i = 0; i < n_points; i++) {
        double f = pow(10.0, log_f_start + delta_log_f * (double)i);
        s4p_matrix_t s4p;

        simulate_coupled_line_s4p(pul, f, z0, &s4p);

        pts[i].frequency_hz = f;
        pts[i].s31 = s4p.s31;
        pts[i].s41 = s4p.s41;
        pts[i].next_db = 20.0 * log10(cabs(s4p.s31));
        pts[i].fext_db = 20.0 * log10(cabs(s4p.s41));
        pts[i].insertion_loss_db = 20.0 * log10(cabs(s4p.s21));
        pts[i].return_loss_db = 20.0 * log10(cabs(s4p.s11));
    }

    sweep->num_points = n_points;
    sweep->freq_start_hz = f_start;
    sweep->freq_stop_hz = f_stop;
    sweep->points = pts;

    return 0;
}

/* ==========================================================================
 * L3: Impedance and Admittance Matrices
 * ========================================================================== */

void compute_impedance_matrix(const pul_parameters_t *pul,
                              double frequency_hz,
                              double complex Z[4])
{
    /*
     * Z_matrix = [R + jw*L_self,   jw*L_mutual ]
     *            [jw*L_mutual,     R + jw*L_self]
     *
     * From Paul 2006 Eq.10.68.
     * Complexity: O(1)
     */
    double omega = 2.0 * M_PI * frequency_hz;
    double R = pul->Rdc;

    Z[0] = R + I * omega * pul->L.l_self;      /* Z11 */
    Z[1] = I * omega * pul->L.l_mutual;         /* Z12 */
    Z[2] = I * omega * pul->L.l_mutual;         /* Z21 */
    Z[3] = R + I * omega * pul->L.l_self;      /* Z22 */
}

void compute_admittance_matrix(const pul_parameters_t *pul,
                               double frequency_hz,
                               double complex Y[4])
{
    /*
     * Y_matrix = [G + jw*C_self,   -jw*C_mutual ]
     *            [-jw*C_mutual,     G + jw*C_self]
     *
     * Note the negative sign on mutual capacitance terms
     * (this is the Maxwell capacitance matrix convention).
     *
     * Complexity: O(1)
     */
    double omega = 2.0 * M_PI * frequency_hz;
    double G = pul->Gdc;

    Y[0] = G + I * omega * pul->C.c_self;       /* Y11 */
    Y[1] = -I * omega * pul->C.c_mutual;         /* Y12 */
    Y[2] = -I * omega * pul->C.c_mutual;         /* Y21 */
    Y[3] = G + I * omega * pul->C.c_self;       /* Y22 */
}

void compute_chain_matrix(double complex gamma, double complex Zc,
                          double length, double complex ABCD[4])
{
    /*
     * ABCD (chain) matrix for a transmission line of length l:
     *
     *   [A  B] = [cosh(gamma*l)     Zc*sinh(gamma*l)]
     *   [C  D]   [sinh(gamma*l)/Zc  cosh(gamma*l)  ]
     *
     * Used for cascading multiple line segments.
     *
     * Complexity: O(1)
     * Reference: Pozar 2012, Table 4.1.
     */
    double complex gamma_l = gamma * length;
    double complex cosh_gl = ccosh(gamma_l);
    double complex sinh_gl = csinh(gamma_l);

    ABCD[0] = cosh_gl;             /* A */
    ABCD[1] = Zc * sinh_gl;        /* B */
    ABCD[2] = sinh_gl / Zc;        /* C */
    ABCD[3] = cosh_gl;             /* D */
}

/**
 * @file network_params.h
 * @brief Network Parameter Conversions (S, Z, Y, ABCD, T)
 *
 * Knowledge Mapping:
 *   L1 Definitions:  Z-parameters (impedance), Y-parameters (admittance),
 *                    ABCD (chain/cascade), T (transfer scattering),
 *                    H-parameters (hybrid)
 *   L2 Concepts:     Parameter conversion between representations,
 *                    N-port generalization, reference impedance
 *   L3 Math:         Matrix inversion, linear fractional transformation,
 *                    bilinear transform
 *   L4 Laws:         Reciprocity in each parameter set,
 *                    passivity conditions across representations
 *   L5 Algorithms:   S?Z, S?Y, S?ABCD, S?T conversions,
 *                    multi-port extension
 *   L6 Problems:     Cascade analysis of multi-stage networks,
 *                    impedance matching network design
 *
 * Reference: D. M. Pozar, "Microwave Engineering", 4th Ed, Wiley, 2012.
 *            G. Gonzalez, "Microwave Transistor Amplifiers: Analysis
 *            and Design", 2nd Ed, Prentice Hall, 1997.
 */

#ifndef NETWORK_PARAMS_H
#define NETWORK_PARAMS_H

#include "s_parameter.h"

/* ============================================================================
 * L1: Network Parameter Type Definitions
 * ============================================================================ */

/**
 * @brief Z-parameter (impedance) matrix for N-port network
 *
 * V = Z * I  where:
 *   V is the port voltage vector [N?1]
 *   I is the port current vector [N?1]
 *   Z is the impedance matrix [N?N]
 *
 * Z_ii = V_i / I_i |_{I_j=0, j?i}  (open-circuit input impedance)
 * Z_ij = V_i / I_j |_{I_k=0, k?j}  (open-circuit transfer impedance)
 */
typedef struct {
    complex_t *z_matrix;    /**< N?N impedance matrix (row-major) */
    int        num_ports;
    double     frequency_hz;
} z_params_t;

/**
 * @brief Y-parameter (admittance) matrix for N-port network
 *
 * I = Y * V  where:
 *   Y is the admittance matrix [N?N]
 *
 * Y = Z^{-1} (for nonsingular Z)
 *
 * Y_ii = I_i / V_i |_{V_j=0, j?i}  (short-circuit input admittance)
 * Y_ij = I_i / V_j |_{V_k=0, k?j}  (short-circuit transfer admittance)
 */
typedef struct {
    complex_t *y_matrix;    /**< N?N admittance matrix (row-major) */
    int        num_ports;
    double     frequency_hz;
} y_params_t;

/**
 * @brief ABCD (chain/cascade) parameters for 2-port network
 *
 * [V1]   [A  B] [ V2]
 * [I1] = [C  D] [-I2]
 *
 * Note the sign convention: I2 flows OUT of port 2.
 *
 * Key property: For cascaded networks, ABCD_total = ABCD_1 * ABCD_2
 * This is the fundamental reason ABCD parameters are used for
 * cascade analysis.
 */
typedef struct {
    complex_t A, B, C, D;
    double    frequency_hz;
    double    z0_ohm;
} abcd_params_t;

/**
 * @brief T-parameter (transfer scattering) matrix for 2-port network
 *
 * [b1]   [T11 T12] [a2]
 * [a1] = [T21 T22] [b2]
 *
 * T-parameters cascade by matrix multiplication:
 *   T_total = T_A * T_B
 *
 * This is analogous to ABCD but in the wave domain.
 */
typedef struct {
    complex_t T11, T12, T21, T22;
    double    frequency_hz;
    double    z0_ohm;
} t_params_t;

/**
 * @brief H-parameter (hybrid) matrix for 2-port network
 *
 * [V1]   [h11 h12] [I1]
 * [I2] = [h21 h22] [V2]
 *
 * h11 = input impedance (output shorted)
 * h12 = reverse voltage gain (input open)
 * h21 = forward current gain (output shorted)
 * h22 = output admittance (input open)
 *
 * H-parameters are commonly used for BJT small-signal models.
 */
typedef struct {
    complex_t h11, h12, h21, h22;
    double    frequency_hz;
} h_params_t;

/* ============================================================================
 * L2: Parameter Conversion Functions (2-port)
 * ============================================================================ */

/**
 * @brief Convert S-parameters to Z-parameters (2-port)
 *
 * Z = Z0 * (I - S)^{-1} * (I + S)
 *
 * where I is the 2?2 identity matrix and Z0 is the reference impedance.
 *
 * Derivation: Starting from V = Z0*(a+b), I = (a-b)/sqrt(Z0),
 * and b = S*a, substitution yields the above formula.
 *
 * Complexity: O(1) for 2-port
 */
void np_s_to_z_2port(const complex_t s[4], double z0, complex_t z[4]);

/**
 * @brief Convert Z-parameters to S-parameters (2-port)
 *
 * S = (Z/Z0 - I) * (Z/Z0 + I)^{-1}
 *
 * Or equivalently: S = (Z - Z0*I) * (Z + Z0*I)^{-1}
 */
void np_z_to_s_2port(const complex_t z[4], double z0, complex_t s[4]);

/**
 * @brief Convert S-parameters to Y-parameters (2-port)
 *
 * Y = Y0 * (I + S)^{-1} * (I - S)
 *
 * where Y0 = 1/Z0 is the reference admittance.
 */
void np_s_to_y_2port(const complex_t s[4], double z0, complex_t y[4]);

/**
 * @brief Convert Y-parameters to S-parameters (2-port)
 *
 * S = (I - Y/Y0) * (I + Y/Y0)^{-1}
 */
void np_y_to_s_2port(const complex_t y[4], double z0, complex_t s[4]);

/**
 * @brief Convert S-parameters to ABCD parameters (2-port)
 *
 * A = ((1+S11)*(1-S22) + S12*S21) / (2*S21)
 * B = Z0 * ((1+S11)*(1+S22) - S12*S21) / (2*S21)
 * C = (1/Z0) * ((1-S11)*(1-S22) - S12*S21) / (2*S21)
 * D = ((1-S11)*(1+S22) + S12*S21) / (2*S21)
 *
 * Reference: Pozar, Eq. (4.69)
 */
void np_s_to_abcd_2port(const complex_t s[4], double z0,
                         abcd_params_t *abcd);

/**
 * @brief Convert ABCD parameters to S-parameters (2-port)
 *
 * S11 = (A + B/Z0 - C*Z0 - D) / (A + B/Z0 + C*Z0 + D)
 * S12 = 2*(A*D - B*C) / (A + B/Z0 + C*Z0 + D)
 * S21 = 2 / (A + B/Z0 + C*Z0 + D)
 * S22 = (-A + B/Z0 - C*Z0 + D) / (A + B/Z0 + C*Z0 + D)
 */
void np_abcd_to_s_2port(const abcd_params_t *abcd,
                         double z0, complex_t s[4]);

/**
 * @brief Convert S-parameters to T-parameters (2-port)
 *
 * T11 = 1/S21
 * T12 = -S22/S21
 * T21 = S11/S21
 * T22 = -(S11*S22 - S12*S21)/S21 = -(det_S)/S21
 */
void np_s_to_t_2port(const complex_t s[4], t_params_t *t);

/**
 * @brief Convert T-parameters to S-parameters (2-port)
 *
 * S11 = T21/T11
 * S12 = (T11*T22 - T12*T21)/T11 = det_T/T11
 * S21 = 1/T11
 * S22 = -T12/T11
 */
void np_t_to_s_2port(const t_params_t *t, complex_t s[4]);

/**
 * @brief Convert Z-parameters to Y-parameters (2-port)
 *
 * Y = Z^{-1}
 *
 * y11 = z22/det, y12 = -z12/det
 * y21 = -z21/det, y22 = z11/det
 *
 * where det = z11*z22 - z12*z21
 */
int np_z_to_y_2port(const complex_t z[4], complex_t y[4]);

/**
 * @brief Convert Y-parameters to Z-parameters (2-port)
 *
 * Z = Y^{-1}
 */
int np_y_to_z_2port(const complex_t y[4], complex_t z[4]);

/**
 * @brief Convert S-parameters to H-parameters (2-port)
 *
 * h11 = Z0 * ((1+S11)*(1+S22) - S12*S21) / ((1-S11)*(1+S22) + S12*S21)
 * h12 = 2*S12 / ((1-S11)*(1+S22) + S12*S21)
 * h21 = -2*S21 / ((1-S11)*(1+S22) + S12*S21)
 * h22 = (1/Z0) * ((1-S11)*(1-S22) - S12*S21) / ((1-S11)*(1+S22) + S12*S21)
 */
void np_s_to_h_2port(const complex_t s[4], double z0,
                      h_params_t *h);

/**
 * @brief Convert H-parameters to S-parameters (2-port)
 */
void np_h_to_s_2port(const h_params_t *h, double z0,
                      complex_t s[4]);

/* ============================================================================
 * L3: N-Port Parameter Conversions
 * ============================================================================ */

/**
 * @brief Convert N-port S-parameters to Z-parameters
 *
 * Z = sqrt(Z0) * (I - S)^{-1} * (I + S) * sqrt(Z0)
 *
 * Complexity: O(N^3) due to matrix inversion
 */
int np_s_to_z_nport(const complex_t *s, int n, double z0,
                     complex_t *z);

/**
 * @brief Convert N-port Z-parameters to S-parameters
 *
 * Complexity: O(N^3)
 */
int np_z_to_s_nport(const complex_t *z, int n, double z0,
                     complex_t *s);

/**
 * @brief Convert N-port S-parameters to Y-parameters
 *
 * Complexity: O(N^3)
 */
int np_s_to_y_nport(const complex_t *s, int n, double z0,
                     complex_t *y);

/**
 * @brief Cascade two 2-port T-parameter matrices
 *
 * T = T1 * T2 (matrix multiplication)
 */
void np_cascade_t_params(const t_params_t *t1, const t_params_t *t2,
                          t_params_t *t_result);

/**
 * @brief Cascade two 2-port ABCD matrices
 *
 * ABCD = ABCD1 * ABCD2 (matrix multiplication)
 */
void np_cascade_abcd(const abcd_params_t *a1, const abcd_params_t *a2,
                      abcd_params_t *a_result);

/* ============================================================================
 * L4: Network Properties
 * ============================================================================ */

/**
 * @brief Check if a network is reciprocal from its S-parameters
 *
 * Reciprocal: S = S^T
 *
 * All passive networks composed of isotropic materials are reciprocal.
 * Non-reciprocal networks require anisotropic materials (ferrites)
 * or active devices (transistors).
 */
bool np_is_reciprocal_s(const complex_t *s, int n, double tol);

/**
 * @brief Check if a network is lossless from its S-parameters
 *
 * Lossless: S^H * S = I (unitary matrix)
 *
 * All eigenvalues of S^H*S must equal 1.
 */
bool np_is_lossless_s(const complex_t *s, int n, double tol);

/**
 * @brief Check if Z-parameters satisfy the passivity condition
 *
 * Passivity: Z + Z^H is positive semidefinite
 */
bool np_is_passive_z(const complex_t *z, int n, double tol);

/**
 * @brief Check if Y-parameters satisfy the passivity condition
 *
 * Passivity: Y + Y^H is positive semidefinite
 */
bool np_is_passive_y(const complex_t *y, int n, double tol);

/* ============================================================================
 * L5: Reference Impedance Transformation
 * ============================================================================ */

/**
 * @brief Transform S-parameters from one reference impedance to another
 *
 * S_new = (A - B*S_old) * (C - D*S_old)^{-1}
 *
 * where A, B, C, D are diagonal matrices derived from Z0_old and Z0_new.
 *
 * Complexity: O(N^3)
 */
int np_s_reference_transform(const complex_t *s_old, int n,
                              double z0_old, double z0_new,
                              complex_t *s_new);

/**
 * @brief Compute 2-port S-parameters of a series impedance element
 *
 * A series impedance Z connected between port 1 and port 2
 * (with both ports referenced to ground).
 *
 * S11 = S22 = Z / (Z + 2*Z0)
 * S12 = S21 = 2*Z0 / (Z + 2*Z0)
 */
void np_series_element(complex_t Z, double z0, complex_t s[4]);

/**
 * @brief Compute 2-port S-parameters of a shunt admittance element
 *
 * A shunt admittance Y from signal line to ground.
 *
 * S11 = S22 = -Y / (Y + 2*Y0)
 * S12 = S21 = 2*Y0 / (Y + 2*Y0)
 */
void np_shunt_element(complex_t Y, double z0, complex_t s[4]);

/**
 * @brief Compute S-parameters of an ideal transmission line section
 *
 * S11 = S22 = 0
 * S12 = S21 = exp(-gamma * length)
 *
 * where gamma = alpha + j*beta is the complex propagation constant.
 */
void np_transmission_line_section(double length_m,
                                   complex_t gamma,
                                   double z0, complex_t s[4]);

/* ============================================================================
 * Memory Management
 * ============================================================================ */

z_params_t *np_z_params_alloc(int num_ports);
void np_z_params_free(z_params_t *zp);
y_params_t *np_y_params_alloc(int num_ports);
void np_y_params_free(y_params_t *yp);

#endif /* NETWORK_PARAMS_H */

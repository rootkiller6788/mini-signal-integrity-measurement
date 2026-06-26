/*
 * coupled_tline.h - Coupled Transmission Line Models
 *
 * L1: Per-unit-length parameters, mode impedances, propagation constants
 * L2: Even/odd mode decomposition, modal transformation matrices
 * L3: Telegrapher's equations for coupled lines, eigenvalue decomposition
 * L5: Modal analysis algorithm, coupled line simulation
 *
 * References:
 *   Paul 2006, Ch.10 (Multiconductor Transmission Lines)
 *   Pozar 2012, Sec.7.6 (Coupled Line Theory)
 *   Faria 2008, "Electromagnetic Foundations of Electrical Engineering", Ch.7
 *
 * Courses:
 *   MIT 6.630 (EM Waves in coupled structures)
 *   Berkeley EE117 (EM: coupled transmission lines)
 *   TU Munich High-Frequency Engineering (modal analysis)
 *   ETH 227-0455 (EM theory for multiconductor TLs)
 */

#ifndef COUPLED_TLINE_H
#define COUPLED_TLINE_H

#include "crosstalk_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Mode Impedance Computation
 * ========================================================================== */

/*
 * compute_mode_impedances - Compute even/odd mode impedances from PUL params.
 *
 * L1 Definition. From Pozar 2012 Eq.7.73-7.74.
 *
 *   Z_even = sqrt((L_self + L_mutual) / (C_self - C_mutual))   [ohm]
 *   Z_odd  = sqrt((L_self - L_mutual) / (C_self + C_mutual))   [ohm]
 *
 * Parameters:
 *   pul   - per-unit-length parameters (input)
 *   modes - computed mode impedances (output)
 *
 * Returns: 0 on success, -1 if parameters are invalid
 */
int compute_mode_impedances(const pul_parameters_t *pul,
                            mode_impedances_t *modes);

/*
 * compute_propagation_constants - Calculate propagation constants for
 * even and odd modes.
 *
 * L1 Definition. Uses PUL R, L, G, C to compute:
 *   gamma = alpha + j*beta = sqrt((R + j*w*L)*(G + j*w*C))
 *
 * Parameters:
 *   pul          - per-unit-length parameters
 *   frequency_hz - frequency [Hz]
 *   gamma_even   - output: even-mode complex propagation constant
 *   gamma_odd    - output: odd-mode complex propagation constant
 */
void compute_propagation_constants(const pul_parameters_t *pul,
                                   double frequency_hz,
                                   double complex *gamma_even,
                                   double complex *gamma_odd);

/* ==========================================================================
 * L1/L2: Coupling Coefficient Extraction
 * ========================================================================== */

/*
 * extract_coupling_coefficients - Extract k_c and k_l from PUL parameters.
 *
 * L1 Definition. From Paul 2006 Eq.10.22-10.23.
 *
 *   k_c = C_mutual / C_self
 *   k_l = L_mutual / L_self
 *
 * Also determines dominant coupling type:
 *   - k_c significantly larger than k_l -> CAPACITIVE
 *   - k_l significantly larger than k_c -> INDUCTIVE
 *   - both comparable -> MIXED
 */
void compute_coupling_coefficients(const pul_parameters_t *pul,
                                   coupling_coefficients_t *coeffs);

/* ==========================================================================
 * L2/L3: Modal Transformation
 * ========================================================================== */

/*
 * compute_modal_transform - Compute transformation matrix between
 *   physical and modal (even/odd) domains.
 *
 * L3: Mathematical structure - eigenvalue decomposition of LC product matrix.
 *
 * The transformation matrix T satisfies:
 *   T^{-1} * L*C * T = diagonal(eigenvalues)
 *
 * For symmetric coupled lines:
 *   T = [1  1]  (even, odd eigenvectors)
 *       [1 -1]
 *
 * Parameters:
 *   pul - per-unit-length parameters
 *   T   - output: 2x2 transformation matrix (row-major, [T00,T01,T10,T11])
 */
void compute_modal_transform(const pul_parameters_t *pul,
                             double T[4]);

/*
 * modal_to_physical - Convert modal domain voltages to physical domain.
 *
 *   V_physical = T * V_modal
 *
 *   V_physical[0] = V_line1, V_physical[1] = V_line2
 *   V_modal[0] = V_even,    V_modal[1] = V_odd
 */
void modal_to_physical(const double T[4],
                       const double V_modal[2],
                       double V_physical[2]);

/*
 * physical_to_modal - Convert physical domain voltages to modal domain.
 *
 *   V_modal = T^{-1} * V_physical
 */
void physical_to_modal(const double T[4],
                       const double V_physical[2],
                       double V_modal[2]);

/* ==========================================================================
 * L1: PUL Parameter Computation from Geometry
 * ========================================================================== */

/*
 * compute_microstrip_pul - Compute per-unit-length L and C matrices
 *   for edge-coupled microstrip lines.
 *
 * L1 definition of PUL parameters from physical geometry.
 *
 * Based on Wheeler's method with corrections.
 * Reference: Gupta et al., "Microstrip Lines and Slotlines", 2nd ed, Ch.8.
 *
 * Parameters:
 *   geom - microstrip geometry (input)
 *   pul  - computed per-unit-length parameters (output)
 *
 * Returns: 0 on success, -1 if geometry invalid
 */
int compute_microstrip_pul(const microstrip_geometry_t *geom,
                           pul_parameters_t *pul);

/*
 * compute_stripline_pul - Compute PUL for edge-coupled stripline.
 *
 * Stripline is homogeneous (TEM), so:
 *   vp_even = vp_odd = c / sqrt(epsilon_r)   -> no FEXT in lossless case
 *   C_mutual * Z0 = L_mutual / Z0             -> k_c = k_l
 *
 * Reference: Cohn 1955, "Shielded Coupled-Strip Transmission Line"
 */
int compute_stripline_pul(const stripline_geometry_t *geom,
                          pul_parameters_t *pul);

/* ==========================================================================
 * L3/L4: Coupled Telegrapher's Equations
 * ========================================================================== */

/*
 * solve_coupled_telegraphers - Solve coupled transmission line equations
 *   in frequency domain using modal decomposition.
 *
 * L3: Mathematical structure - system of coupled ODEs.
 * L4: Superposition principle - total solution = sum of modal solutions.
 *
 * Equations:
 *   dV/dz = -(R + j*w*L) * I
 *   dI/dz = -(G + j*w*C) * V
 *
 * where V, I are 2-element vectors, L, C are 2x2 matrices.
 *
 * Solution via eigenvalue decomposition:
 *   1. Diagonalize Z*Y or Y*Z
 *   2. Solve decoupled modal equations
 *   3. Transform back to physical domain
 *
 * Parameters:
 *   pul          - PUL parameters
 *   frequency_hz - frequency [Hz]
 *   length_m     - line length [m]
 *   V_in         - input voltage vector at z=0 [2]
 *   ZL           - load impedance matrix at z=length [4, row-major]
 *   V_out        - output voltage vector at z=length [2]
 */
void solve_coupled_telegraphers(const pul_parameters_t *pul,
                                double frequency_hz,
                                double length_m,
                                const double V_in[2],
                                const double ZL[4],
                                double V_out[2]);

/* ==========================================================================
 * L2: Phase Velocity Mismatch
 * ========================================================================== */

/*
 * compute_velocity_mismatch - Compute ratio of odd/even phase velocities.
 *
 * L2 concept: In inhomogeneous media (microstrip), odd and even mode
 * phase velocities differ. This velocity mismatch causes forward crosstalk
 * (FEXT) to be non-zero even in lossless lines.
 *
 *   vp_ratio = vp_odd / vp_even
 *
 * For homogeneous media (stripline): vp_ratio = 1.0 (no FEXT without loss)
 * For microstrip: vp_ratio typically 0.95-1.05
 */
double compute_velocity_mismatch(const mode_impedances_t *modes);

/* ==========================================================================
 * L5: Coupled Line Simulation (Frequency-Domain)
 * ========================================================================== */

/*
 * simulate_coupled_line_s4p - Compute full 4-port S-parameter matrix
 *   for a pair of coupled transmission lines.
 *
 * L5 algorithm: Uses modal decomposition + chain parameter cascading.
 *
 * Steps:
 *   1. Compute PUL parameters from geometry
 *   2. Compute even/odd mode impedances and propagation constants
 *   3. Compute S-parameters for each mode independently
 *   4. Convert modal S-parameters to physical (4-port) S-parameters
 *   5. Extract NEXT (S31) and FEXT (S41)
 *
 * Parameters:
 *   pul          - PUL parameters
 *   frequency_hz - frequency [Hz]
 *   z0           - reference impedance [ohm]
 *   s4p          - output: 4-port S-matrix
 */
void simulate_coupled_line_s4p(const pul_parameters_t *pul,
                               double frequency_hz,
                               double z0,
                               s4p_matrix_t *s4p);

/*
 * simulate_crosstalk_sweep - Sweep frequency and compute NEXT/FEXT.
 *
 * L5 algorithm: Repeated S-parameter computation over frequency sweep.
 *
 * Parameters:
 *   pul      - PUL parameters
 *   f_start  - start frequency [Hz]
 *   f_stop   - stop frequency [Hz]
 *   n_points - number of frequency points
 *   z0       - reference impedance [ohm]
 *   sweep    - output: crosstalk sweep (caller must free sweep.points)
 *
 * Returns: 0 on success, -1 on allocation failure
 */
int simulate_crosstalk_sweep(const pul_parameters_t *pul,
                             double f_start,
                             double f_stop,
                             uint32_t n_points,
                             double z0,
                             crosstalk_sweep_t *sweep);

/* ==========================================================================
 * L3: Impedance Matrix Formulation
 * ========================================================================== */

/*
 * compute_impedance_matrix - Compute the 2x2 impedance matrix for
 *   coupled lines at given frequency.
 *
 * L3: Mathematical structure. From Paul 2006 Eq.10.68.
 *
 *   Z_matrix = [Z11 Z12] = [R+jwL_self   jwL_mutual]
 *              [Z21 Z22]   [jwL_mutual    R+jwL_self]
 */
void compute_impedance_matrix(const pul_parameters_t *pul,
                              double frequency_hz,
                              double complex Z[4]);

/*
 * compute_admittance_matrix - Compute the 2x2 admittance matrix.
 *
 *   Y_matrix = [Y11 Y12] = [G+jwC_self   -jwC_mutual]
 *              [Y21 Y22]   [-jwC_mutual    G+jwC_self]
 */
void compute_admittance_matrix(const pul_parameters_t *pul,
                               double frequency_hz,
                               double complex Y[4]);

/*
 * compute_chain_matrix - Compute ABCD (chain) matrix for coupled lines.
 *
 * L3: ABCD parameters. Cascading: A_total = A1 * A2.
 *
 * ABCD matrix relates:
 *   [V(0)]   [A B] [V(l)]
 *   [I(0)] = [C D] [I(l)]
 *
 * For transmission line of length l:
 *   A = D = cosh(gamma*l)
 *   B = Zc * sinh(gamma*l)
 *   C = (1/Zc) * sinh(gamma*l)
 */
void compute_chain_matrix(double complex gamma, double complex Zc,
                          double length, double complex ABCD[4]);

#ifdef __cplusplus
}
#endif

#endif /* COUPLED_TLINE_H */

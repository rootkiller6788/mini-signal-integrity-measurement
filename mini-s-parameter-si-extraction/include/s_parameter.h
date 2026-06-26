/**
 * @file s_parameter.h
 * @brief S-Parameter (Scattering Parameter) Core Definitions and Operations
 *
 * Knowledge Mapping:
 *   L1 Definitions: S-parameter matrix, reflection coefficient Γ, VSWR,
 *                   insertion loss, return loss, characteristic impedance Z₀
 *   L2 Concepts:    N-port network analysis, mixed-mode S-parameters,
 *                   single-ended to mixed-mode conversion
 *   L3 Math:        Complex matrix algebra, eigenvalue decomposition
 *   L4 Laws:        Reciprocity theorem, passivity conditions, causality
 *
 * Reference: Kurokawa, "Power Waves and the Scattering Matrix", IEEE MTT, 1965
 *            Pozar, "Microwave Engineering", 4th Ed, Wiley, 2012
 *
 * 九校课程映射:
 *   MIT 6.630 EM Waves — S-matrix formulation
 *   Stanford EE247 — Optical/S-parameter analysis
 *   Berkeley EE117 — EM and network parameters
 *   Illinois ECE 451 — Microwave network analysis
 *   Michigan EECS 411 — Microwave circuits S-parameters
 *   Georgia Tech ECE 6350 — EM S-parameter theory
 *   TU Munich — High-Frequency Engineering
 *   ETH 227-0455 — EM wave and network theory
 *   清华 — 电磁场与微波技术
 */

#ifndef S_PARAMETER_H
#define S_PARAMETER_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>
#include <stdbool.h>

/* CMPLX macro fallback for compilers that don't provide it */
#ifndef CMPLX
#define CMPLX(r, i) ((double complex)((double)(r) + (double)(i) * _Complex_I))
#endif

/* ============================================================================
 * L1: Core Type Definitions
 * ============================================================================ */

/**
 * @brief Complex number using C99 double complex
 *
 * Represents a phasor quantity a + jb used throughout S-parameter
 * computations. IEEE 754 double precision for both real and imag parts.
 */
typedef double complex complex_t;

/**
 * @brief S-parameter frequency point
 *
 * Each frequency point contains an N×N S-parameter matrix.
 * For a 2-port network:
 *   S11 = s[0*ports + 0] — input reflection coefficient
 *   S21 = s[1*ports + 0] — forward transmission coefficient
 *   S12 = s[0*ports + 1] — reverse transmission coefficient
 *   S22 = s[1*ports + 1] — output reflection coefficient
 *
 * Theorem (Reciprocity): For passive, isotropic networks, S_ij = S_ji.
 * Theorem (Losslessness): For lossless networks, S^H · S = I.
 */
typedef struct {
    double      frequency_hz;
    int         num_ports;
    complex_t  *s_matrix;      /* N×N row-major */
    double      z0_ohm;
} sparam_point_t;

/**
 * @brief Full S-parameter dataset
 *
 * Contains multiple frequency points forming a complete S-parameter
 * characterization of a device under test (DUT).
 */
typedef struct {
    sparam_point_t *freq_points;
    int             num_points;
    int             num_ports;
    double          z0_ohm;
    char           *description;
} sparam_dataset_t;

/**
 * @brief Reflection coefficient Γ
 *
 * Γ = (Z_L - Z_0) / (Z_L + Z_0)
 *
 * |Γ| ≤ 1 for passive loads.
 * Γ = 0 for matched load (Z_L = Z_0)
 * Γ = -1 for short circuit, Γ = +1 for open circuit
 */
typedef struct {
    complex_t gamma;
    double    magnitude;
    double    angle_rad;
    double    vswr;
    double    return_loss_db;
} reflection_coeff_t;

/**
 * @brief Mixed-Mode S-Parameter Convention
 *
 * Reference: Bockelman & Eisenstadt, "Combined Differential and Common-Mode
 *            Scattering Parameters", IEEE MTT, 1995.
 */
typedef enum {
    MMODE_SDD = 0,
    MMODE_SDC = 1,
    MMODE_SCD = 2,
    MMODE_SCC = 3
} mixed_mode_type_t;

/**
 * @brief Mixed-mode S-parameter matrix for a differential pair
 */
typedef struct {
    double      frequency_hz;
    complex_t   sdd11, sdd12, sdd21, sdd22;
    complex_t   sdc11, sdc12, sdc21, sdc22;
    complex_t   scd11, scd12, scd21, scd22;
    complex_t   scc11, scc12, scc21, scc22;
} mixed_mode_sparam_t;

/* ============================================================================
 * L2: Core S-Parameter Operations
 * ============================================================================ */

/** Get S_ij element at given frequency index */
complex_t sparam_get_sij(const sparam_dataset_t *ds, int freq_idx,
                         int port_i, int port_j);

/** Insertion loss IL = -20·log₁₀(|S21|) in dB */
double sparam_insertion_loss_db(const sparam_point_t *sp);

/** Return loss RL = -20·log₁₀(|Sii|) in dB at given port */
double sparam_return_loss_db(const sparam_point_t *sp, int port);

/** VSWR = (1 + |Γ|) / (1 - |Γ|) */
double sparam_vswr(double gamma_magnitude);

/** Γ = (Z - Z₀) / (Z + Z₀), returns all derived quantities */
reflection_coeff_t reflection_from_impedance(complex_t z_load, double z0);

/** Z = Z₀ · (1 + Γ) / (1 - Γ) */
complex_t impedance_from_reflection(complex_t gamma, double z0);

/* ============================================================================
 * L3: Mathematical Operations
 * ============================================================================ */

/** b = S · a (matrix-vector multiply) */
void sparam_matrix_vector_multiply(const complex_t *s, int n,
                                    const complex_t *a, complex_t *b);

/** Cascade two 2-port networks: S_AB = cascade(S_A, S_B) */
void sparam_cascade_2port(const complex_t s_a[4], const complex_t s_b[4],
                          complex_t s_ab[4], double z0);

/** Convert 4-port single-ended to mixed-mode S-parameters */
void sparam_se_to_mixedmode(const complex_t *s_se_4x4,
                            mixed_mode_sparam_t *s_mm);

/** Passivity check: all eigenvalues of S^H·S ≤ 1 */
bool sparam_check_passivity(const complex_t *s, int n, double tolerance);

/** Reciprocity check: max |S_ij - S_ji| */
double sparam_check_reciprocity(const complex_t *s, int n);

/** Maximum Available Gain for 2-port (Rollett) */
double sparam_max_available_gain(const complex_t s[4]);

/* ============================================================================
 * L4: Fundamental Theorems
 * ============================================================================ */

/**
 * Rollett Stability Factor K
 * K = (1 - |S11|² - |S22|² + |Δ|²) / (2·|S12·S21|)
 * Unconditionally stable iff K > 1 and |Δ| < 1
 */
double sparam_rollett_k_factor(const complex_t s[4]);

/** Δ = S11·S22 - S12·S21 */
complex_t sparam_determinant_2port(const complex_t s[4]);

/** Enforce passivity via eigenvalue perturbation (Hamiltonian method) */
int sparam_enforce_passivity(complex_t *s, int n, double tolerance);

/* ============================================================================
 * I/O and Utility Functions
 * ============================================================================ */

sparam_dataset_t *sparam_dataset_alloc(int num_points, int num_ports,
                                        double z0);
void sparam_dataset_free(sparam_dataset_t *ds);
sparam_dataset_t *sparam_load_touchstone(const char *filename);
int sparam_save_touchstone(const sparam_dataset_t *ds, const char *filename);
int sparam_interpolate(const sparam_dataset_t *ds, double target_hz,
                       complex_t *s_out);
double sparam_bandwidth_3db(const sparam_dataset_t *ds,
                             int port_from, int port_to);
int sparam_group_delay(const sparam_dataset_t *ds, int port_from,
                        int port_to, double *group_delay_s);

#endif /* S_PARAMETER_H */

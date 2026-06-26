/*
 * s_parameter_utils.h - S-Parameter Utilities for Crosstalk Analysis
 *
 * L1: S-parameter file formats (.s2p, .s4p)
 * L2: S-parameter to T-parameter conversion, de-embedding
 * L3: Matrix operations on S-parameters
 * L5: VNA calibration, de-embedding algorithms
 *
 * References:
 *   Pozar Ch.4 (Microwave network analysis with S-parameters)
 *   Keysight App Note 1364-1 (De-embedding techniques)
 *   IEEE P370 (S-parameter quality check standard)
 *
 * Courses:
 *   MIT 6.630 (S-parameter analysis)
 *   TU Munich High-Frequency Engineering (VNA metrology)
 *   ETH 227-0455 (Microwave network theory)
 */

#ifndef S_PARAMETER_UTILS_H
#define S_PARAMETER_UTILS_H

#include "crosstalk_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: S4P File I/O
 * ========================================================================== */

/*
 * read_s4p_touchstone - Read a Touchstone .s4p file.
 *
 * L1 definition: Touchstone file format is the industry standard for
 * S-parameter data exchange (Keysight EEsof).
 *
 * Format:
 *   ! Touchstone file ...
 *   # Hz S MA R 50
 *   freq  |S11| <S11  |S21| <S21  ...  |S44| <S44
 *
 * Parameters:
 *   filename  - path to .s4p file
 *   s4p_array - output: array of S4P matrices (calloc'd, caller frees)
 *   n_freqs   - output: number of frequency points
 *
 * Returns: 0 on success, -1 on file error, -2 on format error
 */
int read_s4p_touchstone(const char *filename,
                        s4p_matrix_t **s4p_array,
                        uint32_t *n_freqs);

/*
 * write_s4p_touchstone - Write S4P data to Touchstone .s4p file.
 *
 * Parameters:
 *   filename  - output path
 *   s4p_array - S4P data
 *   n_freqs   - number of frequency points
 *
 * Returns: 0 on success, -1 on write error
 */
int write_s4p_touchstone(const char *filename,
                         const s4p_matrix_t *s4p_array,
                         uint32_t n_freqs);

/*
 * read_s2p_touchstone - Read a 2-port Touchstone .s2p file.
 *
 * Used for reading single-ended or differential S-parameter data
 * that can be combined into 4-port for crosstalk analysis.
 */
int read_s2p_touchstone(const char *filename,
                        double **frequencies,
                        double complex **s11,
                        double complex **s21,
                        double complex **s12,
                        double complex **s22,
                        uint32_t *n_freqs);

/* ==========================================================================
 * L2/L3: S-Parameter Conversions
 * ========================================================================== */

/*
 * s_to_t_parameters - Convert 2-port S-parameters to T-parameters
 *   (transfer scattering parameters).
 *
 * L3: Mathematical structure. T-parameters allow cascading:
 *   T_total = T_1 * T_2
 *
 * Conversion (Pozar 2012, Table 4.2):
 *   T11 = 1/S21          T12 = -S22/S21
 *   T21 = S11/S21        T22 = S12 - S11*S22/S21
 *   (or: T21 = S11/S21, T22 = -(S11*S22 - S12*S21)/S21)
 *
 * Parameters:
 *   s11, s21, s12, s22 - 2-port S-parameters (input)
 *   t11, t21, t12, t22 - 2-port T-parameters (output)
 *
 * Returns: 0 on success, -1 if S21 is zero (singular)
 */
int s_to_t_parameters(double complex s11, double complex s21,
                      double complex s12, double complex s22,
                      double complex *t11, double complex *t21,
                      double complex *t12, double complex *t22);

/*
 * t_to_s_parameters - Convert T-parameters back to S-parameters.
 *
 * Inverse of the above. From Pozar 2012, Table 4.2.
 */
int t_to_s_parameters(double complex t11, double complex t21,
                      double complex t12, double complex t22,
                      double complex *s11, double complex *s21,
                      double complex *s12, double complex *s22);

/*
 * cascade_t_parameters - Cascade two 2-port networks in T-parameter form.
 *
 *   T_total = T_A * T_B
 *
 * Used for de-embedding: remove fixture effects by multiplying
 * by inverse T-parameters.
 */
void cascade_t_parameters(const double complex TA[4],
                          const double complex TB[4],
                          double complex T_total[4]);

/* ==========================================================================
 * L5: De-embedding Algorithms
 * ========================================================================== */

/*
 * deembed_thru_reflect_line - TRL calibration / de-embedding.
 *
 * L5 algorithm: Thru-Reflect-Line is the most accurate VNA calibration
 * method for non-coaxial environments (on-wafer, PCB).
 *
 * Reference: Engen & Hoer 1979, "Thru-Reflect-Line: An Improved
 * Technique for Calibrating the Dual Six-Port Automatic Network Analyzer"
 *
 * Types:
 *   0 = THRU (zero-length connection)
 *   1 = REFLECT (high-reflection, typically open or short)
 *   2 = LINE (transmission line of known length)
 *
 * This implementation provides the LINE standard characterization.
 *
 * Parameters:
 *   gamma       - propagation constant of LINE standard
 *   length_m    - length of LINE standard [m]
 *   z0          - characteristic impedance [ohm]
 *   frequency_hz - frequency [Hz]
 *   s_line      - output: 2-port S-parameters of LINE standard
 */
void trl_line_standard(double complex gamma, double length_m,
                       double z0, double frequency_hz,
                       double complex s_line[4]);

/*
 * deembed_2port - De-embed a 2-port DUT S-parameters by removing
 *   known fixture S-parameters on both sides.
 *
 * L5 algorithm: Fixture de-embedding via T-parameter method.
 *
 *   S_DUT = deembed(S_measured, S_fixture_left, S_fixture_right)
 *
 * Steps:
 *   1. Convert all to T-parameters
 *   2. T_DUT = inv(T_left) * T_measured * inv(T_right)
 *   3. Convert T_DUT back to S-parameters
 *
 * Parameters:
 *   s_measured    - measured S-params with fixtures [4] (S11,S21,S12,S22)
 *   s_left_fixture- left fixture S-params [4]
 *   s_right_fixture- right fixture S-params [4]
 *   s_dut         - output: de-embedded DUT S-params [4]
 *
 * Returns: 0 on success, -1 if any conversion fails
 */
int deembed_2port(const double complex s_measured[4],
                  const double complex s_left_fixture[4],
                  const double complex s_right_fixture[4],
                  double complex s_dut[4]);

/*
 * deembed_crosstalk - De-embed NEXT and FEXT from fixture effects.
 *
 * L6 canonical problem: Removing PCB trace and connector effects from
 * crosstalk measurements to isolate DUT crosstalk.
 *
 * Parameters:
 *   s4p_measured       - measured 4-port S-parameters with fixtures
 *   s4p_fixture_left   - left-side fixture 4-port S-parameters
 *   s4p_fixture_right  - right-side fixture 4-port S-parameters
 *   result             - output: de-embedded crosstalk
 *
 * Returns: 0 on success
 */
int deembed_crosstalk(const s4p_matrix_t *s4p_measured,
                      const s4p_matrix_t *s4p_fixture_left,
                      const s4p_matrix_t *s4p_fixture_right,
                      deembedded_crosstalk_t *result);

/* ==========================================================================
 * L3/L4: S-Parameter Quality Checks
 * ========================================================================== */

/*
 * check_passivity - Check if S-parameter matrix is passive.
 *
 * L4: A passive network cannot generate power. For an N-port:
 *   I - S^H * S must be positive semi-definite
 *
 * For 2-port: |S11|^2 + |S21|^2 <= 1  and  |S22|^2 + |S12|^2 <= 1
 *
 * Parameters:
 *   s4p       - S-parameter matrix
 *   tolerance - numerical tolerance
 *
 * Returns: 1 if passive, 0 if not
 */
int check_passivity(const s4p_matrix_t *s4p, double tolerance);

/*
 * check_reciprocity - Check S-parameter reciprocity.
 *
 * L4: For reciprocal networks: S_ij = S_ji for all i,j.
 *
 * Passivity + reciprocity = lossless network.
 *
 * Parameters:
 *   s4p       - S-parameter matrix
 *   tolerance - maximum allowed asymmetry
 *
 * Returns: 1 if reciprocal within tolerance, 0 otherwise
 */
int check_reciprocity(const s4p_matrix_t *s4p, double tolerance);

/*
 * check_causality - Basic causality check for S-parameters.
 *
 * L4: Kramers-Kronig relations require that real and imaginary parts
 * of S-parameters are Hilbert transform pairs. This function performs
 * a basic check: phase must decrease monotonically with frequency
 * for a passive device.
 *
 * Parameters:
 *   s4p_array - S-parameter sweep (must be increasing frequency)
 *   n_freqs   - number of frequency points
 *
 * Returns: 1 if likely causal, 0 if suspicious
 */
int check_causality(const s4p_matrix_t *s4p_array, uint32_t n_freqs);

/* ==========================================================================
 * L5: Mixed-Mode S-Parameters for Differential Crosstalk
 * ========================================================================== */

/*
 * single_ended_to_mixed_mode - Convert 4-port single-ended S-parameters
 *   to mixed-mode S-parameters.
 *
 * L5 algorithm: Standard conversion for differential signaling analysis.
 *
 * Mixed-mode S-matrix:
 *   [SDD11 SDD12 | SDC11 SDC12]
 *   [SDD21 SDD22 | SDC21 SDC22]
 *   [------------+-------------]
 *   [SCD11 SCD12 | SCC11 SCC12]
 *   [SCD21 SCD22 | SCC21 SCC22]
 *
 * where:
 *   SDD = differential-mode S-params
 *   SCC = common-mode S-params
 *   SDC = differential-to-common mode conversion
 *   SCD = common-to-differential mode conversion
 *
 * Differential crosstalk = SDD21 (differential NEXT) or SDD12 (FEXT).
 *
 * Parameters:
 *   s4p        - 4-port single-ended S-matrix (input)
 *   mixed_mode - output: mixed-mode S-matrix [16 elements, row-major]
 */
void single_ended_to_mixed_mode(const s4p_matrix_t *s4p,
                                double complex mixed_mode[16]);

/*
 * compute_differential_crosstalk - Compute differential NEXT and FEXT
 *   from mixed-mode S-parameters.
 *
 * Parameters:
 *   mixed_mode - mixed-mode S-matrix [16]
 *   next_db    - output: differential NEXT [dB]
 *   fext_db    - output: differential FEXT [dB]
 */
void compute_differential_crosstalk(const double complex mixed_mode[16],
                                    double *next_db,
                                    double *fext_db);

/* ==========================================================================
 * L2: Interpolation and Resampling
 * ========================================================================== */

/*
 * interpolate_s4p_log - Interpolate S-parameter data on log-frequency
 *   scale to new frequency points.
 *
 * L5 algorithm: Used to align measurements taken with different
 * VNA frequency sweeps.
 *
 * Uses piecewise cubic Hermite interpolation in real/imag parts.
 *
 * Parameters:
 *   s4p_in    - input S-parameter data
 *   n_in      - number of input points
 *   freq_out  - desired output frequencies [Hz]
 *   n_out     - number of output points
 *   s4p_out   - output S-parameter data (caller allocates n_out)
 *
 * Returns: 0 on success
 */
int interpolate_s4p_log(const s4p_matrix_t *s4p_in,
                        uint32_t n_in,
                        const double *freq_out,
                        uint32_t n_out,
                        s4p_matrix_t *s4p_out);

#ifdef __cplusplus
}
#endif

#endif /* S_PARAMETER_UTILS_H */

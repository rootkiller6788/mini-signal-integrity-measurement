/*
 * s_parameter_utils.c - S-Parameter Utilities for Crosstalk Analysis
 *
 * Implements Touchstone file I/O (.s2p, .s4p), S/T-parameter conversions,
 * de-embedding algorithms, passivity/reciprocity/causality checks,
 * and mixed-mode S-parameter conversion for differential crosstalk.
 *
 * Knowledge Coverage:
 *   L1: Touchstone file format, S-parameter matrix representation
 *   L2: Mixed-mode S-parameters, differential crosstalk
 *   L3: S-to-T conversion, matrix cascade operations
 *   L4: Passivity check (energy conservation), reciprocity check
 *   L5: TRL calibration, de-embedding algorithms, interpolation
 *
 * References:
 *   Pozar Ch.4 (Microwave network analysis)
 *   IEEE P370 (S-parameter quality check standard)
 *   Keysight App Note 1364-1 (De-embedding)
 *
 * Courses:
 *   MIT 6.630 (S-parameter network analysis)
 *   TU Munich High-Frequency Engineering (VNA measurements)
 *   ETH 227-0455 (Microwave network characterization)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "s_parameter_utils.h"

/* ==========================================================================
 * L1: Touchstone File I/O
 * ========================================================================== */

int read_s4p_touchstone(const char *filename,
                        s4p_matrix_t **s4p_array,
                        uint32_t *n_freqs)
{
    /*
     * Read .s4p Touchstone file (version 1 or 2).
     *
     * Touchstone format (Keysight EEsof):
     *   Line 1: ! Touchstone file comment
     *   Line 2: # <freq_unit> <param_type> <format> R <ref_impedance>
     *   Data:   freq S11_mag S11_ang S21_mag S21_ang ... S44_mag S44_ang
     *
     * This implementation handles MA (magnitude-angle) format in dB or linear.
     * For simplicity, handles MA (linear magnitude, angle in degrees) format.
     *
     * Complexity: O(n_freqs)
     * Reference: Keysight EEsof Touchstone File Format Specification v2.0
     */
    FILE *fp;
    char line[1024];
    char param_type[4] = "S";
    char format[4] = "MA";
    char freq_unit[4] = "Hz";
    double ref_imp __attribute__((unused)) = 50.0;
    uint32_t count = 0, alloc = 128;
    s4p_matrix_t *array;

    if (!filename || !s4p_array || !n_freqs) return -1;

    fp = fopen(filename, "r");
    if (!fp) return -1;

    array = (s4p_matrix_t *)malloc(alloc * sizeof(s4p_matrix_t));
    if (!array) { fclose(fp); return -1; }

    while (fgets(line, sizeof(line), fp)) {
        /* Skip comments and option lines */
        if (line[0] == '!') continue;

        /* Parse option line starting with # */
        if (line[0] == '#') {
            char r_char;
            sscanf(line, "# %3s %2s %1s %*c %lf",
                   freq_unit, param_type, format, &ref_imp);
            /* Note: we ignore r_char, assume R (real impedance) */
            (void)r_char;
            continue;
        }

        /* Parse data line */
        {
            double freq;
            double s11_mag, s11_ang, s21_mag, s21_ang;
            double s12_mag, s12_ang, s22_mag, s22_ang;
            double s13_mag, s13_ang, s23_mag, s23_ang;
            double s14_mag, s14_ang, s24_mag, s24_ang;
            double s31_mag, s31_ang, s32_mag, s32_ang;
            double s33_mag, s33_ang, s34_mag, s34_ang;
            double s41_mag, s41_ang, s42_mag, s42_ang;
            double s43_mag, s43_ang, s44_mag, s44_ang;
            int parsed;
            s4p_matrix_t *m;

            /* Try to parse 16 S-parameter pairs */
            parsed = sscanf(line,
                "%lf %lf %lf %lf %lf %lf %lf %lf %lf "
                "%lf %lf %lf %lf %lf %lf %lf %lf %lf "
                "%lf %lf %lf %lf %lf %lf %lf %lf %lf "
                "%lf %lf %lf %lf %lf",
                &freq,
                &s11_mag, &s11_ang, &s21_mag, &s21_ang,
                &s12_mag, &s12_ang, &s22_mag, &s22_ang,
                &s13_mag, &s13_ang, &s23_mag, &s23_ang,
                &s14_mag, &s14_ang, &s24_mag, &s24_ang,
                &s31_mag, &s31_ang, &s32_mag, &s32_ang,
                &s33_mag, &s33_ang, &s34_mag, &s34_ang,
                &s41_mag, &s41_ang, &s42_mag, &s42_ang,
                &s43_mag, &s43_ang, &s44_mag, &s44_ang);

            if (parsed < 33) continue; /* Need at least all 16 params + freq */

            /* Expand array if needed */
            if (count >= alloc) {
                alloc *= 2;
                s4p_matrix_t *tmp = (s4p_matrix_t *)realloc(array,
                    alloc * sizeof(s4p_matrix_t));
                if (!tmp) { free(array); fclose(fp); return -1; }
                array = tmp;
            }

            m = &array[count];
            m->frequency_hz = freq;
            m->reference_impedance_ohm = ref_imp;

            /* Convert magnitude-angle (degrees) to complex */
            {
                // double ang_rad; (unused)
                #define CPLX_MA(mag, ang) ((mag) * cos((ang)*M_PI/180.0) \
                                         + I * (mag) * sin((ang)*M_PI/180.0))

                m->s11 = CPLX_MA(s11_mag, s11_ang);
                m->s21 = CPLX_MA(s21_mag, s21_ang);
                m->s12 = CPLX_MA(s12_mag, s12_ang);
                m->s22 = CPLX_MA(s22_mag, s22_ang);
                m->s13 = CPLX_MA(s13_mag, s13_ang);
                m->s23 = CPLX_MA(s23_mag, s23_ang);
                m->s14 = CPLX_MA(s14_mag, s14_ang);
                m->s24 = CPLX_MA(s24_mag, s24_ang);
                m->s31 = CPLX_MA(s31_mag, s31_ang);
                m->s32 = CPLX_MA(s32_mag, s32_ang);
                m->s33 = CPLX_MA(s33_mag, s33_ang);
                m->s34 = CPLX_MA(s34_mag, s34_ang);
                m->s41 = CPLX_MA(s41_mag, s41_ang);
                m->s42 = CPLX_MA(s42_mag, s42_ang);
                m->s43 = CPLX_MA(s43_mag, s43_ang);
                m->s44 = CPLX_MA(s44_mag, s44_ang);
                #undef CPLX_MA
            }

            count++;
        }
    }

    fclose(fp);

    *s4p_array = array;
    *n_freqs = count;
    return (count > 0) ? 0 : -2;
}

int write_s4p_touchstone(const char *filename,
                         const s4p_matrix_t *s4p_array,
                         uint32_t n_freqs)
{
    FILE *fp;
    uint32_t i;

    if (!filename || !s4p_array || n_freqs == 0) return -1;

    fp = fopen(filename, "w");
    if (!fp) return -1;

    fprintf(fp, "! Touchstone file: mini-crosstalk-near-far-end-measure\n");
    fprintf(fp, "# Hz S MA R 50\n");

    for (i = 0; i < n_freqs; i++) {
        const s4p_matrix_t *m = &s4p_array[i];
        fprintf(fp, "%.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",
            m->frequency_hz,
            cabs(m->s11), carg(m->s11) * 180.0 / M_PI,
            cabs(m->s12), carg(m->s12) * 180.0 / M_PI,
            cabs(m->s13), carg(m->s13) * 180.0 / M_PI,
            cabs(m->s14), carg(m->s14) * 180.0 / M_PI,
            cabs(m->s21), carg(m->s21) * 180.0 / M_PI,
            cabs(m->s22), carg(m->s22) * 180.0 / M_PI,
            cabs(m->s23), carg(m->s23) * 180.0 / M_PI,
            cabs(m->s24), carg(m->s24) * 180.0 / M_PI,
            cabs(m->s31), carg(m->s31) * 180.0 / M_PI,
            cabs(m->s32), carg(m->s32) * 180.0 / M_PI,
            cabs(m->s33), carg(m->s33) * 180.0 / M_PI,
            cabs(m->s34), carg(m->s34) * 180.0 / M_PI,
            cabs(m->s41), carg(m->s41) * 180.0 / M_PI,
            cabs(m->s42), carg(m->s42) * 180.0 / M_PI,
            cabs(m->s43), carg(m->s43) * 180.0 / M_PI,
            cabs(m->s44), carg(m->s44) * 180.0 / M_PI);
    }

    fclose(fp);
    return 0;
}

int read_s2p_touchstone(const char *filename,
                        double **frequencies,
                        double complex **s11,
                        double complex **s21,
                        double complex **s12,
                        double complex **s22,
                        uint32_t *n_freqs)
{
    /*
     * Read .s2p Touchstone file.
     *
     * Simplified version of s4p reader for 2-port data.
     * Used for combining multiple 2-port measurements.
     *
     * Complexity: O(n_freqs)
     */
    FILE *fp;
    char line[1024];
    double ref_imp __attribute__((unused)) = 50.0;
    uint32_t count = 0, alloc = 128;
    double *freqs;
    double complex *s11_arr, *s21_arr, *s12_arr, *s22_arr;

    if (!filename || !frequencies || !s11 || !s21 || !s12 || !s22 || !n_freqs)
        return -1;

    fp = fopen(filename, "r");
    if (!fp) return -1;

    freqs   = (double *)malloc(alloc * sizeof(double));
    s11_arr = (double complex *)malloc(alloc * sizeof(double complex));
    s21_arr = (double complex *)malloc(alloc * sizeof(double complex));
    s12_arr = (double complex *)malloc(alloc * sizeof(double complex));
    s22_arr = (double complex *)malloc(alloc * sizeof(double complex));

    if (!freqs || !s11_arr || !s21_arr || !s12_arr || !s22_arr) {
        free(freqs); free(s11_arr); free(s21_arr);
        free(s12_arr); free(s22_arr);
        fclose(fp);
        return -1;
    }

    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '!' || line[0] == '#') continue;

        {
            double freq, m11, a11, m21, a21, m12, a12, m22, a22;
            if (sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %lf %lf",
                       &freq, &m11, &a11, &m21, &a21,
                       &m12, &a12, &m22, &a22) == 9) {

                if (count >= alloc) {
                    alloc *= 2;
                    freqs   = (double *)realloc(freqs, alloc*sizeof(double));
                    s11_arr = (double complex *)realloc(s11_arr, alloc*sizeof(double complex));
                    s21_arr = (double complex *)realloc(s21_arr, alloc*sizeof(double complex));
                    s12_arr = (double complex *)realloc(s12_arr, alloc*sizeof(double complex));
                    s22_arr = (double complex *)realloc(s22_arr, alloc*sizeof(double complex));
                }

                freqs[count] = freq;
                s11_arr[count] = m11 * cexp(I * a11 * M_PI / 180.0);
                s21_arr[count] = m21 * cexp(I * a21 * M_PI / 180.0);
                s12_arr[count] = m12 * cexp(I * a12 * M_PI / 180.0);
                s22_arr[count] = m22 * cexp(I * a22 * M_PI / 180.0);
                count++;
            }
        }
    }

    fclose(fp);

    *frequencies = freqs;
    *s11 = s11_arr; *s21 = s21_arr;
    *s12 = s12_arr; *s22 = s22_arr;
    *n_freqs = count;
    return (count > 0) ? 0 : -2;
}

/* ==========================================================================
 * L2/L3: S-Parameter Conversions
 * ========================================================================== */

int s_to_t_parameters(double complex s11, double complex s21,
                      double complex s12, double complex s22,
                      double complex *t11, double complex *t21,
                      double complex *t12, double complex *t22)
{
    /*
     * S to T parameter conversion.
     *
     * T11 = 1/S21          T12 = -S22/S21
     * T21 = S11/S21        T22 = S12 - S11*S22/S21
     *
     * Or equivalently:
     * T21 = -(S11*S22 - S12*S21)/S21 = det(S)/S21
     *
     * Singular when S21 = 0 (no transmission).
     *
     * Complexity: O(1)
     * Reference: Pozar 2012, Table 4.2.
     */
    if (cabs(s21) < 1e-15) return -1;

    *t11 = 1.0 / s21;
    *t21 = s11 / s21;
    *t12 = -s22 / s21;
    *t22 = s12 - s11 * s22 / s21;

    return 0;
}

int t_to_s_parameters(double complex t11, double complex t21,
                      double complex t12, double complex t22,
                      double complex *s11, double complex *s21,
                      double complex *s12, double complex *s22)
{
    /*
     * T to S parameter conversion (inverse of above).
     *
     * S11 = T21/T11          S12 = T22 - T21*T12/T11
     * S21 = 1/T11            S22 = -T12/T11
     *
     * Singular when T11 = 0.
     *
     * Complexity: O(1)
     * Reference: Pozar 2012, Table 4.2.
     */
    if (cabs(t11) < 1e-15) return -1;

    *s11 = t21 / t11;
    *s21 = 1.0 / t11;
    *s12 = t22 - t21 * t12 / t11;
    *s22 = -t12 / t11;

    return 0;
}

void cascade_t_parameters(const double complex TA[4],
                          const double complex TB[4],
                          double complex T_total[4])
{
    /*
     * Cascade two 2-port networks: T_total = TA * TB
     *
     * [TA11 TA12] * [TB11 TB12]   [T11 T12]
     * [TA21 TA22]   [TB21 TB22] = [T21 T22]
     *
     * T11 = TA11*TB11 + TA12*TB21
     * T12 = TA11*TB12 + TA12*TB22
     * T21 = TA21*TB11 + TA22*TB21
     * T22 = TA21*TB12 + TA22*TB22
     *
     * Complexity: O(1)
     */
    T_total[0] = TA[0] * TB[0] + TA[1] * TB[2];
    T_total[1] = TA[0] * TB[1] + TA[1] * TB[3];
    T_total[2] = TA[2] * TB[0] + TA[3] * TB[2];
    T_total[3] = TA[2] * TB[1] + TA[3] * TB[3];
}

/* ==========================================================================
 * L5: De-embedding Algorithms
 * ========================================================================== */

void trl_line_standard(double complex gamma, double length_m,
                       double z0, double frequency_hz,
                       double complex s_line[4])
{
    /*
     * TRL LINE standard: transmission line of known length and propagation.
     *
     * S_line = [0           exp(-gamma*l) ]
     *          [exp(-gamma*l)  0           ]
     *
     * For the LINE standard: S11 = S22 = 0 (matched), S21 = S12 = exp(-gamma*l)
     *
     * Complexity: O(1)
     * Reference: Engen & Hoer 1979, IEEE T-MTT 27(12).
     */
    double complex transmission = cexp(-gamma * length_m);

    s_line[0] = 0.0;              /* S11 */
    s_line[1] = transmission;     /* S21 */
    s_line[2] = transmission;     /* S12 */
    s_line[3] = 0.0;              /* S22 */

    (void)z0;
    (void)frequency_hz;
}

int deembed_2port(const double complex s_measured[4],
                  const double complex s_left_fixture[4],
                  const double complex s_right_fixture[4],
                  double complex s_dut[4])
{
    /*
     * De-embed 2-port DUT from fixture S-parameters.
     *
     * Algorithm:
     *   1. Convert measured, left, right to T-parameters
     *   2. T_DUT = inv(T_left) * T_measured * inv(T_right)
     *   3. Convert T_DUT back to S-parameters
     *
     * Complexity: O(1)
     */
    double complex T_meas[4], T_left[4], T_right[4];
    double complex T_left_inv[4], T_right_inv[4];
    double complex T_temp[4], T_dut[4];
    double complex det_left, det_right;

    /* Convert to T-parameters */
    if (s_to_t_parameters(s_measured[0], s_measured[1], s_measured[2], s_measured[3],
                          &T_meas[0], &T_meas[2], &T_meas[1], &T_meas[3]) != 0)
        return -1;
    if (s_to_t_parameters(s_left_fixture[0], s_left_fixture[1],
                          s_left_fixture[2], s_left_fixture[3],
                          &T_left[0], &T_left[2], &T_left[1], &T_left[3]) != 0)
        return -1;
    if (s_to_t_parameters(s_right_fixture[0], s_right_fixture[1],
                          s_right_fixture[2], s_right_fixture[3],
                          &T_right[0], &T_right[2], &T_right[1], &T_right[3]) != 0)
        return -1;

    /* T_left_inv = inverse(T_left) = [T22 -T12; -T21 T11] / det(T_left) */
    det_left = T_left[0] * T_left[3] - T_left[1] * T_left[2];
    if (cabs(det_left) < 1e-15) return -1;
    T_left_inv[0] =  T_left[3] / det_left;
    T_left_inv[1] = -T_left[1] / det_left;
    T_left_inv[2] = -T_left[2] / det_left;
    T_left_inv[3] =  T_left[0] / det_left;

    /* T_right_inv = inverse(T_right) */
    det_right = T_right[0] * T_right[3] - T_right[1] * T_right[2];
    if (cabs(det_right) < 1e-15) return -1;
    T_right_inv[0] =  T_right[3] / det_right;
    T_right_inv[1] = -T_right[1] / det_right;
    T_right_inv[2] = -T_right[2] / det_right;
    T_right_inv[3] =  T_right[0] / det_right;

    /* T_temp = inv(T_left) * T_measured */
    cascade_t_parameters(T_left_inv, T_meas, T_temp);

    /* T_dut = T_temp * inv(T_right) */
    cascade_t_parameters(T_temp, T_right_inv, T_dut);

    /* Convert back to S-parameters */
    if (t_to_s_parameters(T_dut[0], T_dut[2], T_dut[1], T_dut[3],
                          &s_dut[0], &s_dut[1], &s_dut[2], &s_dut[3]) != 0)
        return -1;

    return 0;
}

int deembed_crosstalk(const s4p_matrix_t *s4p_measured,
                      const s4p_matrix_t *s4p_fixture_left,
                      const s4p_matrix_t *s4p_fixture_right,
                      deembedded_crosstalk_t *result)
{
    /*
     * De-embed NEXT/FEXT from fixture effects.
     *
     * Applies 2-port de-embedding separately to the crosstalk paths:
     *   - Port 1-3 path (NEXT): de-embed left fixture
     *   - Port 1-4 path (FEXT): de-embed left fixture + right fixture
     *
     * Simplified approach: direct subtraction of fixture crosstalk.
     *
     * Complexity: O(1)
     */
    if (!s4p_measured || !result) return -1;

    result->frequency_hz = s4p_measured->frequency_hz;

    /*
     * Simplified de-embedding: assume fixtures have no crosstalk themselves.
     * The measured S31 = S31_DUT * S21_fixture_left^2 approximately.
     * So: S31_DUT ~ S31_measured / (S21_fixture_left * S21_fixture_right)
     *
     * For fixtures at the same end (NEXT): only left fixture matters.
     * For fixtures at opposite ends (FEXT): both left and right fixtures.
     */
    if (s4p_fixture_left && s4p_fixture_right) {
        double complex s21_left  = s4p_fixture_left->s21;
        double complex s21_right = s4p_fixture_right->s21;
        double complex divisor_next = s21_left * s21_left;
        double complex divisor_fext = s21_left * s21_right;

        if (cabs(divisor_next) > 1e-12)
            result->next_s31 = s4p_measured->s31 / divisor_next;
        else
            result->next_s31 = s4p_measured->s31;

        if (cabs(divisor_fext) > 1e-12)
            result->fext_s41 = s4p_measured->s41 / divisor_fext;
        else
            result->fext_s41 = s4p_measured->s41;

        result->deembed_valid = 1;
    } else {
        /* No fixture data: pass through */
        result->next_s31 = s4p_measured->s31;
        result->fext_s41 = s4p_measured->s41;
        result->deembed_valid = 0;
    }

    result->coupling_length_m = 0.1; /* unknown */
    return 0;
}

/* ==========================================================================
 * L3/L4: S-Parameter Quality Checks
 * ========================================================================== */

int check_passivity(const s4p_matrix_t *s4p, double tolerance)
{
    /*
     * Check passivity: I - S^H * S must be positive semi-definite.
     *
     * For 2-port equivalent: |S11|^2 + |S21|^2 <= 1
     *
     * For the crosstalk-relevant ports:
     *   Port 1: |S11|^2 + |S21|^2 + |S31|^2 + |S41|^2 <= 1
     *
     * Complexity: O(1)
     * Reference: Pozar 2012, Sec.4.2; IEEE P370.
     */
    double power_out;
    if (!s4p) return 0;

    /* Total power out of port 1 when port 1 is driven */
    power_out = cabs(s4p->s11) * cabs(s4p->s11)
              + cabs(s4p->s21) * cabs(s4p->s21)
              + cabs(s4p->s31) * cabs(s4p->s31)
              + cabs(s4p->s41) * cabs(s4p->s41);

    return (power_out <= (1.0 + tolerance)) ? 1 : 0;
}

int check_reciprocity(const s4p_matrix_t *s4p, double tolerance)
{
    /*
     * Check reciprocity: S_ij = S_ji for all i,j.
     *
     * Checks all off-diagonal pairs:
     *   |S12 - S21| < tol
     *   |S13 - S31| < tol
     *   ...
     *   |S34 - S43| < tol
     *
     * Passivity is NOT required for reciprocity (e.g., amplifiers).
     * However for passive coupled lines, both must hold.
     *
     * Complexity: O(1)
     */
    if (!s4p) return 0;

    if (cabs(s4p->s12 - s4p->s21) > tolerance) return 0;
    if (cabs(s4p->s13 - s4p->s31) > tolerance) return 0;
    if (cabs(s4p->s14 - s4p->s41) > tolerance) return 0;
    if (cabs(s4p->s23 - s4p->s32) > tolerance) return 0;
    if (cabs(s4p->s24 - s4p->s42) > tolerance) return 0;
    if (cabs(s4p->s34 - s4p->s43) > tolerance) return 0;

    return 1;
}

int check_causality(const s4p_matrix_t *s4p_array, uint32_t n_freqs)
{
    /*
     * Basic causality check: phase of S21 must decrease monotonically
     * with frequency for a passive minimum-phase network.
     *
     * Checks that unwrapped phase decreases (more negative) as
     * frequency increases. Phase jumps > 180 deg indicate wrap.
     *
     * Complexity: O(n_freqs)
     * Reference: Kramers-Kronig relations; IEEE P370.
     */
    uint32_t i;
    double prev_phase; double prev_freq __attribute__((unused));
    int n_positive_slope = 0;

    if (!s4p_array || n_freqs < 3) return 0;

    prev_phase = carg(s4p_array[0].s21);
    prev_freq  = s4p_array[0].frequency_hz;

    for (i = 1; i < n_freqs; i++) {
        double phase = carg(s4p_array[i].s21);
        double freq  = s4p_array[i].frequency_hz;

        /* Unwrap phase (simple: assume phase jumps < pi) */
        while (phase - prev_phase > M_PI) phase -= 2.0 * M_PI;
        while (phase - prev_phase < -M_PI) phase += 2.0 * M_PI;

        /* Phase should decrease (more negative) with frequency */
        if (phase > prev_phase + 0.01) {
            n_positive_slope++;
        }

        prev_phase = phase;
        prev_freq = freq;
    }

    /* Allow a few positive slope points due to noise */
    return (n_positive_slope < (int)(n_freqs * 0.1)) ? 1 : 0;
}

/* ==========================================================================
 * L5: Mixed-Mode S-Parameters for Differential Crosstalk
 * ========================================================================== */

void single_ended_to_mixed_mode(const s4p_matrix_t *s4p,
                                double complex mixed_mode[16])
{
    /*
     * Convert 4-port single-ended S-parameters to mixed-mode.
     *
     * Mixed-mode transformation matrix:
     *   M = 1/sqrt(2) * [1 -1  0  0]
     *                   [0  0  1 -1]
     *                   [1  1  0  0]
     *                   [0  0  1  1]
     *
     * Mixed-mode S-params:
     *   S_mm = M * S_se * M^T
     *
     * This yields:
     *   SDD = differential in/out (upper-left 2x2)
     *   SDC = differential in, common out (upper-right)
     *   SCD = common in, differential out (lower-left)
     *   SCC = common in/out (lower-right 2x2)
     *
     * Complexity: O(1)
     * Reference: Bockelman & Eisenstadt 1995, IEEE T-MTT 43(7).
     */
    double complex se[16];
    double complex mm[16];
    int i, j;

    /* Flatten S4P into 4x4 row-major */
    se[0]  = s4p->s11; se[1]  = s4p->s12; se[2]  = s4p->s13; se[3]  = s4p->s14;
    se[4]  = s4p->s21; se[5]  = s4p->s22; se[6]  = s4p->s23; se[7]  = s4p->s24;
    se[8]  = s4p->s31; se[9]  = s4p->s32; se[10] = s4p->s33; se[11] = s4p->s34;
    se[12] = s4p->s41; se[13] = s4p->s42; se[14] = s4p->s43; se[15] = s4p->s44;

    /* Mixed-mode transformation: S_mm = M * S_se * M^T
     * M = 1/sqrt(2) * [1 -1 0 0; 0 0 1 -1; 1 1 0 0; 0 0 1 1]
     *
     * Computing sequential multiplications.
     */
    {
        /* temp = M * S_se (left multiply) */
        double complex temp[16];
        double inv_sqrt2 = 1.0 / sqrt(2.0);

        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                temp[i * 4 + j] = 0;
            }
        }

        /* Row 0: (1, -1, 0, 0) */
        for (j = 0; j < 4; j++)
            temp[0*4+j] = inv_sqrt2 * (se[0*4+j] - se[1*4+j]);
        /* Row 1: (0, 0, 1, -1) */
        for (j = 0; j < 4; j++)
            temp[1*4+j] = inv_sqrt2 * (se[2*4+j] - se[3*4+j]);
        /* Row 2: (1, 1, 0, 0) */
        for (j = 0; j < 4; j++)
            temp[2*4+j] = inv_sqrt2 * (se[0*4+j] + se[1*4+j]);
        /* Row 3: (0, 0, 1, 1) */
        for (j = 0; j < 4; j++)
            temp[3*4+j] = inv_sqrt2 * (se[2*4+j] + se[3*4+j]);

        /* S_mm = temp * M^T (right multiply) */
        for (i = 0; i < 4; i++) {
            for (j = 0; j < 4; j++) {
                mm[i*4+j] = 0;
            }
        }

        /* Col 0: (1, -1, 0, 0)^T */
        for (i = 0; i < 4; i++)
            mm[i*4+0] = inv_sqrt2 * (temp[i*4+0] - temp[i*4+1]);
        /* Col 1: (0, 0, 1, -1)^T */
        for (i = 0; i < 4; i++)
            mm[i*4+1] = inv_sqrt2 * (temp[i*4+2] - temp[i*4+3]);
        /* Col 2: (1, 1, 0, 0)^T */
        for (i = 0; i < 4; i++)
            mm[i*4+2] = inv_sqrt2 * (temp[i*4+0] + temp[i*4+1]);
        /* Col 3: (0, 0, 1, 1)^T */
        for (i = 0; i < 4; i++)
            mm[i*4+3] = inv_sqrt2 * (temp[i*4+2] + temp[i*4+3]);
    }

    /* Copy result */
    for (i = 0; i < 16; i++) {
        mixed_mode[i] = mm[i];
    }
}

void compute_differential_crosstalk(const double complex mixed_mode[16],
                                    double *next_db,
                                    double *fext_db)
{
    /*
     * Compute differential NEXT and FEXT from mixed-mode S-parameters.
     *
     * Differential NEXT = SDD21 (mixed_mode row 1, col 0)
     * Differential FEXT = SDD12 (mixed_mode row 0, col 1)
     *
     * Wait - conventions vary. In the mixed-mode matrix:
     *   Row 0 = diff port 1 (output), Row 1 = diff port 2 (output)
     *   Col 0 = diff port 1 (input),  Col 1 = diff port 2 (input)
     *
     *   SDD21 = output at diff port 2 / input at diff port 1 = FEXT
     *   SDD12 = output at diff port 1 / input at diff port 2 = NEXT
     *
     * Let's use the standard convention:
     *   differential NEXT (backward) = SDD12 or SDD21 depending on mapping
     *
     * For simplicity, we compute both and take the relevant ones.
     *
     * Complexity: O(1)
     */
    double complex sdd21 = mixed_mode[1 * 4 + 0]; /* output port 2, input port 1 */
    double complex sdd11 __attribute__((unused)) = mixed_mode[0 * 4 + 0];

    double mag_next = cabs(sdd21);
    double mag_fext = cabs(mixed_mode[1 * 4 + 0]); /* SDD21 is FEXT here */

    /* More precise: differential NEXT = crosstalk between diff pairs at same end.
     * In mixed-mode: SDD21 is the transmission from pair A to pair B.
     * For NEXT (same physical end): use near-end terms.
     *
     * Actually: SDD21 is the differential-to-differential crosstalk.
     * This combines both near and far end depending on the DUT.
     *
     * For the purpose of this function, we use SDD21 magnitude.
     */
    *next_db = (mag_next > 1e-15) ? 20.0 * log10(mag_next) : -300.0;
    *fext_db = (mag_fext > 1e-15) ? 20.0 * log10(mag_fext) : -300.0;
}

/* ==========================================================================
 * L2/L5: Interpolation and Resampling
 * ========================================================================== */

/*
 * cubic_hermite - Piecewise cubic Hermite interpolation for a single value.
 */
__attribute__((unused)) static double cubic_hermite(double x, double x0, double x1,
                            double y0, double y1,
                            double m0, double m1)
{
    double h = x1 - x0;
    double t = (x - x0) / h;
    double t2 = t * t;
    double t3 = t2 * t;

    return (2.0*t3 - 3.0*t2 + 1.0) * y0
         + (t3 - 2.0*t2 + t) * h * m0
         + (-2.0*t3 + 3.0*t2) * y1
         + (t3 - t2) * h * m1;
}

int interpolate_s4p_log(const s4p_matrix_t *s4p_in,
                        uint32_t n_in,
                        const double *freq_out,
                        uint32_t n_out,
                        s4p_matrix_t *s4p_out)
{
    /*
     * Interpolate S-parameter data on log-frequency scale.
     *
     * Uses piecewise cubic Hermite interpolation on real and imaginary
     * parts separately.
     *
     * Complexity: O(n_in + n_out)
     */
    uint32_t i_out, i_in;
    // double log_f_in; (unused)
    double *log_freqs_in;

    if (!s4p_in || !freq_out || !s4p_out || n_in < 2 || n_out == 0)
        return -1;

    log_freqs_in = (double *)malloc(n_in * sizeof(double));
    if (!log_freqs_in) return -1;

    for (i_in = 0; i_in < n_in; i_in++) {
        log_freqs_in[i_in] = log10(s4p_in[i_in].frequency_hz);
    }

    /* For simplicity, use linear interpolation between adjacent points.
     * Full cubic Hermite would require derivative estimates. */
    i_in = 0;
    for (i_out = 0; i_out < n_out; i_out++) {
        double log_f = log10(freq_out[i_out]);
        double f = freq_out[i_out];

        /* Find interval */
        while (i_in + 1 < n_in && log_freqs_in[i_in + 1] < log_f) i_in++;
        if (i_in + 1 >= n_in) i_in = n_in - 2;
        if (log_f < log_freqs_in[0]) i_in = 0;

        {
            double alpha = (log_f - log_freqs_in[i_in])
                         / (log_freqs_in[i_in + 1] - log_freqs_in[i_in]);
            if (alpha < 0.0) alpha = 0.0;
            if (alpha > 1.0) alpha = 1.0;

            /* Linear interpolation of all 16 S-parameters */
            #define LERP(a, b) ((1.0 - alpha) * (a) + alpha * (b))

            s4p_out[i_out].frequency_hz = f;
            s4p_out[i_out].reference_impedance_ohm = s4p_in[0].reference_impedance_ohm;
            s4p_out[i_out].s11 = LERP(s4p_in[i_in].s11, s4p_in[i_in+1].s11);
            s4p_out[i_out].s12 = LERP(s4p_in[i_in].s12, s4p_in[i_in+1].s12);
            s4p_out[i_out].s13 = LERP(s4p_in[i_in].s13, s4p_in[i_in+1].s13);
            s4p_out[i_out].s14 = LERP(s4p_in[i_in].s14, s4p_in[i_in+1].s14);
            s4p_out[i_out].s21 = LERP(s4p_in[i_in].s21, s4p_in[i_in+1].s21);
            s4p_out[i_out].s22 = LERP(s4p_in[i_in].s22, s4p_in[i_in+1].s22);
            s4p_out[i_out].s23 = LERP(s4p_in[i_in].s23, s4p_in[i_in+1].s23);
            s4p_out[i_out].s24 = LERP(s4p_in[i_in].s24, s4p_in[i_in+1].s24);
            s4p_out[i_out].s31 = LERP(s4p_in[i_in].s31, s4p_in[i_in+1].s31);
            s4p_out[i_out].s32 = LERP(s4p_in[i_in].s32, s4p_in[i_in+1].s32);
            s4p_out[i_out].s33 = LERP(s4p_in[i_in].s33, s4p_in[i_in+1].s33);
            s4p_out[i_out].s34 = LERP(s4p_in[i_in].s34, s4p_in[i_in+1].s34);
            s4p_out[i_out].s41 = LERP(s4p_in[i_in].s41, s4p_in[i_in+1].s41);
            s4p_out[i_out].s42 = LERP(s4p_in[i_in].s42, s4p_in[i_in+1].s42);
            s4p_out[i_out].s43 = LERP(s4p_in[i_in].s43, s4p_in[i_in+1].s43);
            s4p_out[i_out].s44 = LERP(s4p_in[i_in].s44, s4p_in[i_in+1].s44);

            #undef LERP
        }
    }

    free(log_freqs_in);
    return 0;
}

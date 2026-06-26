/**
 * @file    tdr_differential.c
 * @brief   Differential TDR: odd/even mode, differential/common-mode
 *          impedance profiles, intra-pair skew, crosstalk, compliance testing.
 *
 * Knowledge Coverage:
 *   L2: Differential impedance, odd/even mode, coupling coefficient
 *   L4: Even/odd mode impedance relations from coupling
 *   L5: Differential profile extraction, skew measurement
 *   L7: USB/HDMI/PCIe compliance testing
 *
 * @author mini-electronic-info
 * @date   2026
 */

#include "tdr_differential.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define TDR_EPS 1e-12

/* ================================================================
 * L2 & L4: Differential impedance fundamentals
 * ================================================================ */

/**
 * tdr_diff_z_from_odd
 *
 * Z_diff = 2 × Z_odd
 *
 * When two lines are driven differentially (equal amplitude, opposite
 * phase), each line sees its odd-mode impedance Z_odd. The differential
 * impedance seen by the source is 2×Z_odd because the source is connected
 * across both lines.
 *
 * For loosely coupled pairs, Z_odd ≈ Z_0 (uncoupled), so Z_diff ≈ 2×Z_0.
 * For tightly coupled pairs, Z_odd < Z_0, so Z_diff < 2×Z_0.
 *
 * Reference: Bogatin §10.7.
 */
double tdr_diff_z_from_odd(double z_odd)
{
    if (z_odd <= 0.0) return 0.0;
    return 2.0 * z_odd;
}

/**
 * tdr_cm_z_from_even
 *
 * Z_cm = Z_even / 2
 *
 * In common mode, both lines carry the same signal. Each line sees
 * Z_even due to mutual coupling. From the common-mode source perspective,
 * the two lines are in parallel, so Z_cm = Z_even / 2.
 *
 * For tightly coupled pairs, Z_even > Z_0 (uncoupled), so Z_cm > Z_0/2.
 *
 * Reference: Bogatin §10.8.
 */
double tdr_cm_z_from_even(double z_even)
{
    if (z_even <= 0.0) return 0.0;
    return z_even / 2.0;
}

/**
 * tdr_coupling_coefficient
 *
 * k = (Z_even − Z_odd) / (Z_even + Z_odd)
 *
 * k = 0: no coupling (isolated lines), Z_even = Z_odd
 * k → 0.5: tight coupling (closely spaced differential pair)
 *
 * Typical values:
 *   - Loosely coupled microstrip: k ≈ 0.05–0.15
 *   - Tightly coupled stripline: k ≈ 0.2–0.4
 *
 * Reference: Hall, Hall, McCall §5.3.
 */
double tdr_coupling_coefficient(double z_even, double z_odd)
{
    double sum = z_even + z_odd;
    if (sum <= 0.0) return 0.0;
    return (z_even - z_odd) / sum;
}

/**
 * tdr_odd_mode_from_z0
 *
 * Z_odd = Z_0 × √((1 − k) / (1 + k))
 *
 * Derived from the coupled transmission line equations.
 * The odd-mode impedance is lower than the uncoupled impedance
 * because mutual inductance reduces the effective inductance
 * and mutual capacitance increases the effective capacitance
 * in odd-mode excitation.
 *
 * Reference: Pozar §7.6.
 */
double tdr_odd_mode_from_z0(double z0_uncoupled, double k)
{
    if (z0_uncoupled <= 0.0 || k < 0.0 || k >= 1.0) return 0.0;
    return z0_uncoupled * sqrt((1.0 - k) / (1.0 + k));
}

/**
 * tdr_even_mode_from_z0
 *
 * Z_even = Z_0 × √((1 + k) / (1 − k))
 *
 * The even-mode impedance is higher than uncoupled because
 * the mutual inductance adds to self-inductance and mutual
 * capacitance subtracts from self-capacitance in even-mode.
 *
 * Reference: Pozar §7.6.
 */
double tdr_even_mode_from_z0(double z0_uncoupled, double k)
{
    if (z0_uncoupled <= 0.0 || k < 0.0 || k >= 1.0) return 0.0;
    return z0_uncoupled * sqrt((1.0 + k) / (1.0 - k));
}

/* ================================================================
 * L5: Differential pair management
 * ================================================================ */

/**
 * tdr_diff_pair_init
 *
 * Allocates sample arrays for all six data arrays (line A, line B,
 * differential, common-mode, odd-mode, even-mode).
 */
int tdr_diff_pair_init(TDR_DiffPair *pair, const TDR_Params *params)
{
    size_t n;

    if (!pair || !params || params->num_samples == 0) return 0;

    memset(pair, 0, sizeof(TDR_DiffPair));
    n = params->num_samples;

    pair->params    = *params;
    pair->num_samples = n;
    pair->diff_z0_nominal = 100.0;  /* common for differential */
    pair->cm_z0_nominal   = 25.0;
    pair->coupling_coefficient = 0.1;

    pair->line_a       = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));
    pair->line_b       = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));
    pair->differential = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));
    pair->common_mode  = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));
    pair->odd_mode     = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));
    pair->even_mode    = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));

    if (!pair->line_a || !pair->line_b || !pair->differential ||
        !pair->common_mode || !pair->odd_mode || !pair->even_mode) {
        tdr_diff_pair_free(pair);
        return 0;
    }

    return 1;
}

/**
 * tdr_diff_pair_free
 */
void tdr_diff_pair_free(TDR_DiffPair *pair)
{
    if (!pair) return;
    free(pair->line_a);
    free(pair->line_b);
    free(pair->differential);
    free(pair->common_mode);
    free(pair->odd_mode);
    free(pair->even_mode);
    memset(pair, 0, sizeof(TDR_DiffPair));
}

/* ================================================================
 * L5: Differential profile computation
 * ================================================================ */

/**
 * tdr_diff_profile_compute
 *
 * Computes differential and common-mode TDR profiles from two
 * single-ended TDR waveforms.
 *
 * Differential:
 *   V_diff(t) = V_A(t) − V_B(t)
 *   Γ_diff(t) = V_diff(t) / V_step − 1
 *   Z_diff(d) = Z_0_diff_nom × (1+Γ)/(1−Γ)
 *
 * Common mode:
 *   V_cm(t) = (V_A(t) + V_B(t)) / 2
 *
 * The differential profile reveals impedance variations as seen
 * by a differential signal. Reflections occur when Z_diff deviates
 * from its nominal value.
 *
 * Reference: Tektronix 80E04 Manual §3.4.
 */
int tdr_diff_profile_compute(TDR_DiffPair *pair,
                              const double *waveform_a,
                              const double *waveform_b)
{
    size_t i;
    double v_step, z0_diff, vf;

    if (!pair || !waveform_a || !waveform_b || pair->num_samples == 0) {
        return -1;
    }

    v_step   = pair->params.step_amplitude_v;
    z0_diff  = pair->diff_z0_nominal;
    vf       = pair->params.velocity_factor;

    if (v_step <= 0.0 || z0_diff <= 0.0 || vf <= 0.0) {
        return -1;
    }

    for (i = 0; i < pair->num_samples; i++) {
        double time_ps = i * pair->params.sample_interval_ps;
        double distance_mm = time_ps * 0.5 * vf *
            (299792458.0 / 1e12);  /* c * vf * t/2 (mm) */

        /* Line A */
        pair->line_a[i].time_ps     = time_ps;
        pair->line_a[i].distance_mm = distance_mm;
        pair->line_a[i].voltage     = waveform_a[i];
        {
            double ga = waveform_a[i] / v_step - 1.0;
            if (ga > 0.999) ga = 0.999;
            if (ga < -0.999) ga = -0.999;
            pair->line_a[i].reflection_coefficient = ga;
            pair->line_a[i].impedance =
                pair->params.reference_impedance * (1.0 + ga) / (1.0 - ga);
        }

        /* Line B */
        pair->line_b[i].time_ps     = time_ps;
        pair->line_b[i].distance_mm = distance_mm;
        pair->line_b[i].voltage     = waveform_b[i];
        {
            double gb = waveform_b[i] / v_step - 1.0;
            if (gb > 0.999) gb = 0.999;
            if (gb < -0.999) gb = -0.999;
            pair->line_b[i].reflection_coefficient = gb;
            pair->line_b[i].impedance =
                pair->params.reference_impedance * (1.0 + gb) / (1.0 - gb);
        }

        /* Differential mode */
        double v_diff = waveform_a[i] - waveform_b[i];
        double gamma_diff = v_diff / v_step - 1.0;
        if (gamma_diff > 0.999) gamma_diff = 0.999;
        if (gamma_diff < -0.999) gamma_diff = -0.999;

        pair->differential[i].time_ps     = time_ps;
        pair->differential[i].distance_mm = distance_mm;
        pair->differential[i].voltage     = v_diff;
        pair->differential[i].reflection_coefficient = gamma_diff;
        pair->differential[i].impedance =
            z0_diff * (1.0 + gamma_diff) / (1.0 - gamma_diff);

        /* Common mode */
        pair->common_mode[i].time_ps     = time_ps;
        pair->common_mode[i].distance_mm = distance_mm;
        pair->common_mode[i].voltage     =
            (waveform_a[i] + waveform_b[i]) / 2.0;
    }

    return (int)pair->num_samples;
}

/**
 * tdr_diff_mode_extraction
 *
 * Extracts odd-mode and even-mode impedance profiles from the
 * single-ended line measurements and the coupling coefficient.
 *
 * From the definition of odd/even mode:
 *   Z_odd = Z_0 × √((1-k)/(1+k))
 *   Z_even = Z_0 × √((1+k)/(1-k))
 *
 * where Z_0 is the uncoupled single-line impedance, which we
 * estimate as the average of line A and line B impedances.
 */
int tdr_diff_mode_extraction(TDR_DiffPair *pair)
{
    size_t i;
    double k;

    if (!pair || pair->num_samples == 0) return -1;

    k = pair->coupling_coefficient;
    if (k < 0.0 || k >= 1.0) k = 0.1;

    for (i = 0; i < pair->num_samples; i++) {
        /* Average single-ended impedance as uncoupled Z0 estimate */
        double z0_avg = (pair->line_a[i].impedance +
                          pair->line_b[i].impedance) / 2.0;

        if (z0_avg > 0.0) {
            pair->odd_mode[i].time_ps     = pair->line_a[i].time_ps;
            pair->odd_mode[i].distance_mm = pair->line_a[i].distance_mm;
            pair->odd_mode[i].impedance   =
                z0_avg * sqrt((1.0 - k) / (1.0 + k));

            pair->even_mode[i].time_ps     = pair->line_a[i].time_ps;
            pair->even_mode[i].distance_mm = pair->line_a[i].distance_mm;
            pair->even_mode[i].impedance   =
                z0_avg * sqrt((1.0 + k) / (1.0 - k));
        } else {
            pair->odd_mode[i].impedance  = 0.0;
            pair->even_mode[i].impedance = 0.0;
        }
    }

    return (int)pair->num_samples;
}

/* ================================================================
 * L7: Production measurements
 * ================================================================ */

/**
 * tdr_diff_intra_pair_skew
 *
 * Measures intra-pair skew by finding the 50% crossing point
 * of the TDR step edge on each line.
 *
 * Algorithm: Find the sample index where each line's waveform
 * crosses the 50% threshold (V_step/2). The skew is the difference
 * in these crossing times.
 *
 * Intra-pair skew is critical for high-speed differential interfaces
 * (USB 3.0, PCIe Gen3+, HDMI 2.0) where tight skew budgets
 * (typically < 5 ps for PCIe Gen4) are required.
 *
 * Reference: Bogatin §11.9.
 */
int tdr_diff_intra_pair_skew(TDR_DiffPair *pair,
                              double *skew_ps,
                              double *skew_mm)
{
    size_t i;
    double v_step, threshold;
    double time_a = -1.0, time_b = -1.0;

    if (!pair || !skew_ps || !skew_mm) return -1;
    if (pair->num_samples < 3) return -1;

    v_step    = pair->params.step_amplitude_v;
    threshold = v_step / 2.0;

    /* Find 50% crossing for line A (rising edge) */
    for (i = 1; i < pair->num_samples; i++) {
        if (pair->line_a[i-1].voltage <= threshold &&
            pair->line_a[i].voltage   >= threshold) {
            /* Linear interpolation for precise crossing time */
            double v0 = pair->line_a[i-1].voltage;
            double v1 = pair->line_a[i].voltage;
            double t0 = pair->line_a[i-1].time_ps;
            double t1 = pair->line_a[i].time_ps;
            if (v1 > v0) {
                time_a = t0 + (t1 - t0) * (threshold - v0) / (v1 - v0);
            }
            break;
        }
    }

    /* Find 50% crossing for line B */
    for (i = 1; i < pair->num_samples; i++) {
        if (pair->line_b[i-1].voltage <= threshold &&
            pair->line_b[i].voltage   >= threshold) {
            double v0 = pair->line_b[i-1].voltage;
            double v1 = pair->line_b[i].voltage;
            double t0 = pair->line_b[i-1].time_ps;
            double t1 = pair->line_b[i].time_ps;
            if (v1 > v0) {
                time_b = t0 + (t1 - t0) * (threshold - v0) / (v1 - v0);
            }
            break;
        }
    }

    if (time_a < 0.0 || time_b < 0.0) {
        *skew_ps = 0.0;
        *skew_mm = 0.0;
        return -1;  /* couldn't find edges */
    }

    *skew_ps = time_a - time_b;

    /* Convert skew to effective distance */
    {
        double vf = pair->params.velocity_factor;
        double c_mm_ps = 0.299792458;
        *skew_mm = (*skew_ps) * vf * c_mm_ps / 2.0;
    }

    return 0;
}

/**
 * tdr_diff_mode_conversion
 *
 * SCD21 ≈ 20×log10(|V_cm| / |V_diff|)
 *
 * Mode conversion is the creation of common-mode energy from a
 * perfectly differential input, caused by asymmetry between the
 * two lines of the pair.
 *
 * SCD21 is the differential-to-common-mode conversion parameter.
 * Good designs achieve SCD21 < −25 dB up to the Nyquist frequency
 * of the data rate.
 *
 * Reference: IEEE 370-2020 §6.4.
 */
int tdr_diff_mode_conversion(TDR_DiffPair *pair,
                              double *scd21_db,
                              size_t max_points)
{
    size_t i;
    size_t n;

    if (!pair || !scd21_db || max_points == 0) return -1;

    n = (pair->num_samples < max_points) ? pair->num_samples : max_points;

    for (i = 0; i < n; i++) {
        double v_diff = pair->differential[i].voltage;
        double v_cm   = pair->common_mode[i].voltage;

        if (fabs(v_diff) > TDR_EPS) {
            scd21_db[i] = 20.0 * log10(fabs(v_cm / v_diff));
        } else {
            scd21_db[i] = -100.0;  /* essentially no conversion */
        }
    }

    return (int)n;
}

/**
 * tdr_diff_crosstalk_estimate
 *
 * Estimates crosstalk from the induced waveform energy.
 * In a differential TDR, when one line is driven and the other
 * is quiet, the ratio of energies estimates coupling.
 */
int tdr_diff_crosstalk_estimate(TDR_DiffPair *pair, double *xtalk_db)
{
    size_t i;
    double energy_a = 0.0, energy_b = 0.0;

    if (!pair || !xtalk_db) return -1;

    /* Compute energy in each line's TDR waveform */
    for (i = 0; i < pair->num_samples; i++) {
        double va = pair->line_a[i].voltage;
        double vb = pair->line_b[i].voltage;
        energy_a += va * va;
        energy_b += vb * vb;
    }

    /* If B was not driven, its energy represents crosstalk from A */
    if (energy_a > TDR_EPS && energy_b > TDR_EPS) {
        /* Both lines driven → use differential vs common mode */
        double energy_diff = 0.0, energy_cm = 0.0;
        for (i = 0; i < pair->num_samples; i++) {
            energy_diff += pair->differential[i].voltage *
                           pair->differential[i].voltage;
            energy_cm   += pair->common_mode[i].voltage *
                           pair->common_mode[i].voltage;
        }
        if (energy_diff > TDR_EPS) {
            *xtalk_db = 10.0 * log10(energy_cm / energy_diff);
        } else {
            *xtalk_db = -100.0;
        }
    } else if (energy_a > TDR_EPS) {
        /* Only A driven: B energy = crosstalk */
        *xtalk_db = 10.0 * log10(energy_b / energy_a);
    } else {
        *xtalk_db = -100.0;
    }

    return 0;
}

/**
 * tdr_diff_compliance_check
 *
 * Checks all points in the differential impedance profile against
 * the specified nominal impedance and tolerance.
 *
 * Typical specifications (from USB-IF, PCI-SIG, HDMI Licensing):
 *   USB 2.0: Z_diff = 90Ω ± 15%
 *   USB 3.2: Z_diff = 90Ω ± 10% (Gen1), ±7% (Gen2)
 *   HDMI 2.0: Z_diff = 100Ω ± 15% (TMDS), ±10% (recommended)
 *   PCIe 4.0: Z_diff = 85Ω ± 10%
 *   DisplayPort: Z_diff = 100Ω ± 10%
 *   SATA 3.0: Z_diff = 100Ω ± 15%
 *
 * Reference: IPC-9151D, USB-IF Compliance Specification.
 */
int tdr_diff_compliance_check(TDR_DiffPair *pair,
                               double z_diff_nominal,
                               double tolerance_pct,
                               size_t *defect_count)
{
    size_t i;
    double z_min, z_max;
    size_t defects = 0;

    if (!pair || tolerance_pct < 0.0) {
        if (defect_count) *defect_count = 0;
        return 0;
    }

    z_min = z_diff_nominal * (1.0 - tolerance_pct / 100.0);
    z_max = z_diff_nominal * (1.0 + tolerance_pct / 100.0);

    for (i = 0; i < pair->num_samples; i++) {
        double z = pair->differential[i].impedance;
        if (z < z_min || z > z_max) {
            defects++;
        }
    }

    if (defect_count) *defect_count = defects;
    return (defects > 0) ? 1 : 0;
}

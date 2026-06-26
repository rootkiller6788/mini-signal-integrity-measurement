/**
 * @file    tdr_core.c
 * @brief   Core TDR computations: reflection coefficient, impedance conversion,
 *          VSWR, return loss, time-distance conversion, Z0 computation.
 *
 * Every function implements an independent knowledge point from the
 * transmission line theory curriculum (Pozar, Paul, Johnson & Graham).
 *
 * Knowledge Coverage:
 *   L1: impedance, Γ, VSWR, return loss, mismatch loss, propagation delay
 *   L2: risetime degradation, spatial resolution
 *   L3: Telegrapher's equation consequences (Z0 from L,C)
 *   L4: Reflection coefficient law, Z-Γ duality, velocity factor
 *
 * @author mini-electronic-info
 * @date   2026
 */

#include "tdr_core.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Speed of light in vacuum: mm/ps (299.792458 mm/ps) */
#define C_MM_PER_PS  0.299792458

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_E
#define M_E  2.71828182845904523536
#endif

/* ================================================================
 * L1 & L4: Reflection and impedance conversions
 * ================================================================ */

/**
 * tdr_reflection_coefficient
 *
 * Γ = (Z_L − Z_0) / (Z_L + Z_0)
 *
 * Physical interpretation:
 *   Γ = −1 → short circuit (Z_L = 0)
 *   Γ =  0 → perfect match (Z_L = Z_0)
 *   Γ = +1 → open circuit (Z_L → ∞)
 *
 * Reference: Pozar §4.2, Paul §2.3.
 */
double tdr_reflection_coefficient(double z_load, double z_source)
{
    if (z_source <= 0.0) {
        return 1.0;  /* degenerate: return open-like behavior */
    }
    if (z_load < 0.0) {
        return -1.0;  /* negative resistance: unphysical, treat as short */
    }
    /* Handle infinite load (open circuit) */
    if (!isfinite(z_load)) {
        return 1.0;
    }
    return (z_load - z_source) / (z_load + z_source);
}

/**
 * tdr_impedance_from_gamma
 *
 * Z_L = Z_0 × (1 + Γ) / (1 − Γ)
 *
 * The inverse of the reflection coefficient formula.
 * Valid for |Γ| < 1 (passive loads).
 *
 * Reference: Pozar §4.2.
 */
double tdr_impedance_from_gamma(double gamma, double z_source)
{
    if (z_source <= 0.0) {
        return 0.0;
    }
    /* Γ ≥ 1 means open circuit → infinite impedance */
    if (gamma >= 1.0) {
        return INFINITY;
    }
    /* Γ ≤ −1 (short) should not happen for passive, but handle */
    if (gamma <= -1.0) {
        return 0.0;
    }
    return z_source * (1.0 + gamma) / (1.0 - gamma);
}

/**
 * tdr_vswr
 *
 * VSWR = (1 + |Γ|) / (1 − |Γ|)
 *
 * Ranges from 1 (perfect match) to ∞ (total reflection).
 * VSWR = 2.0 corresponds to |Γ| = 1/3.
 *
 * Reference: Paul §2.3, Pozar §4.2.
 */
double tdr_vswr(double gamma)
{
    double abs_gamma = fabs(gamma);
    if (abs_gamma >= 1.0) {
        return INFINITY;
    }
    return (1.0 + abs_gamma) / (1.0 - abs_gamma);
}

/**
 * tdr_return_loss_db
 *
 * RL_dB = −20 × log10(|Γ|)
 *
 * Measures how much power is reflected back to the source.
 * RL > 20 dB is considered a good match.
 *
 * Reference: Paul §2.3.
 */
double tdr_return_loss_db(double gamma)
{
    double abs_gamma = fabs(gamma);
    if (abs_gamma <= 0.0) {
        return INFINITY;  /* perfect match: infinite return loss */
    }
    if (abs_gamma >= 1.0) {
        return 0.0;  /* total reflection: 0 dB return loss */
    }
    return -20.0 * log10(abs_gamma);
}

/**
 * tdr_mismatch_loss_db
 *
 * ML_dB = −10 × log10(1 − Γ²)
 *
 * The fraction of power delivered to the load is (1 − Γ²).
 * Mismatch loss quantifies the power not delivered.
 *
 * Reference: Paul §2.4.
 */
double tdr_mismatch_loss_db(double gamma)
{
    double gamma_sq = gamma * gamma;
    double transmitted = 1.0 - gamma_sq;
    if (gamma_sq >= 1.0) {
        return INFINITY;  /* no power delivered */
    }
    if (transmitted <= 0.0) {
        return INFINITY;
    }
    return -10.0 * log10(transmitted);
}

/**
 * tdr_transmission_coefficient
 *
 * T = 1 + Γ (voltage transmission coefficient at a single interface)
 *
 * For a lossless junction, power conservation gives |T|² = 1 − |Γ|².
 */
double tdr_transmission_coefficient(double gamma)
{
    return 1.0 + gamma;
}

/* ================================================================
 * L1 & L2: Time-distance conversions
 * ================================================================ */

/**
 * tdr_time_to_distance
 *
 * d = (vf × c × t) / 2
 *
 * Division by 2 accounts for round-trip travel.
 * c = 299.792458 × 10⁶ m/s = 299.792458 mm/ps (exact).
 *
 * Example: t = 100 ps, vf = 0.695 (PTFE) → d ≈ 10.42 mm
 *
 * Reference: IPC-TM-650 §2.5.5.7.
 */
double tdr_time_to_distance(double time_ps, double velocity_factor)
{
    if (time_ps < 0.0 || velocity_factor <= 0.0 || velocity_factor > 1.0) {
        return 0.0;
    }
    return (velocity_factor * C_MM_PER_PS * time_ps) / 2.0;
}

/**
 * tdr_distance_to_time
 *
 * t = (2 × d) / (vf × c)
 */
double tdr_distance_to_time(double distance_mm, double velocity_factor)
{
    if (distance_mm < 0.0 || velocity_factor <= 0.0 || velocity_factor > 1.0) {
        return 0.0;
    }
    return (2.0 * distance_mm) / (velocity_factor * C_MM_PER_PS);
}

/**
 * tdr_velocity_factor_from_epsr
 *
 * vf = 1 / √(ε_r)
 *
 * The velocity factor is the ratio of propagation speed in the medium
 * to the speed of light in vacuum.
 *
 * Derivation: From Maxwell's equations in a dielectric medium,
 *   v = 1 / √(με) = c / √(ε_r), when μ_r ≈ 1.
 *
 * Examples:
 *   ε_r = 1.0 (air):     vf = 1.000
 *   ε_r = 4.0 (FR-4):    vf = 0.500
 *   ε_r = 2.1 (PTFE):    vf ≈ 0.690
 *   ε_r = 9.9 (alumina): vf ≈ 0.318
 *
 * Reference: Pozar §3.1.
 */
double tdr_velocity_factor_from_epsr(double epsilon_r)
{
    if (epsilon_r < 1.0) {
        return 1.0;  /* vacuum as lower bound */
    }
    return 1.0 / sqrt(epsilon_r);
}

/**
 * tdr_epsr_from_velocity_factor
 *
 * ε_r = 1 / (vf)²
 *
 * This is the inverse formula, used to determine the effective
 * dielectric constant from TDR propagation delay measurements.
 *
 * If a TDR measurement shows a 5 mm trace has a round-trip time
 * of 66.7 ps, then:
 *   vf = (2 × 5 mm) / (66.7 ps × c) ≈ 0.5
 *   ε_r = 1 / 0.5² = 4.0
 */
double tdr_epsr_from_velocity_factor(double velocity_factor)
{
    if (velocity_factor <= 0.0 || velocity_factor > 1.0) {
        return 1.0;
    }
    return 1.0 / (velocity_factor * velocity_factor);
}

/**
 * tdr_propagation_delay_ps_per_mm
 *
 * t_pd = 1 / v = 1 / (vf × c)
 *
 * Units: ps/mm.
 *
 * For FR-4 (vf ≈ 0.5):
 *   t_pd ≈ 1 / (0.5 × 0.2998 mm/ps) ≈ 6.67 ps/mm
 *
 * This means a 15 cm trace has a one-way delay of:
 *   15 cm × 6.67 ps/mm ≈ 1000 ps = 1 ns.
 *
 * Reference: Johnson & Graham §1.3.
 */
double tdr_propagation_delay_ps_per_mm(double velocity_factor)
{
    if (velocity_factor <= 0.0 || velocity_factor > 1.0) {
        return INFINITY;
    }
    return 1.0 / (velocity_factor * C_MM_PER_PS);
}

/* ================================================================
 * L2: Spatial resolution and bandwidth
 * ================================================================ */

/**
 * tdr_spatial_resolution
 *
 * Δz_min = (vf × c × t_rise) / 2
 *
 * Two discontinuities cannot be resolved if their round-trip times
 * differ by less than the system risetime.
 *
 * Example: t_rise = 35 ps, vf = 0.5 → Δz ≈ 2.6 mm.
 *
 * For measuring fine features (e.g., 1 mm BGA via spacing), a
 * risetime of 35 ps or better is needed for FR-4.
 *
 * Reference: Keysight Application Note 1304-6, Tektronix 80E04 Manual.
 */
double tdr_spatial_resolution(double risetime_ps, double velocity_factor)
{
    if (risetime_ps <= 0.0 || velocity_factor <= 0.0 || velocity_factor > 1.0) {
        return 0.0;
    }
    return (velocity_factor * C_MM_PER_PS * risetime_ps) / 2.0;
}

/**
 * tdr_required_bandwidth
 *
 * BW_GHz = 0.5 / t_rise_ns
 *
 * For TDR, we use the 20%–80% risetime approximation (factor 0.5)
 * rather than the 10%–90% (0.35). This gives a slightly more
 * conservative bandwidth requirement.
 *
 * To resolve 1 mm features in FR-4:
 *   Need t_rise < (2 × 1mm) / (0.5 × c) ≈ 13.3 ps
 *   BW > 0.5 / 0.0133 ns ≈ 37.5 GHz
 *
 * Reference: Johnson & Graham §1.3.
 */
double tdr_required_bandwidth(double spatial_resolution_mm,
                               double velocity_factor)
{
    double t_rise_ps;
    if (spatial_resolution_mm <= 0.0 || velocity_factor <= 0.0) {
        return INFINITY;
    }
    /* t_rise = 2 × Δz / (vf × c) */
    t_rise_ps = (2.0 * spatial_resolution_mm) / (velocity_factor * C_MM_PER_PS);
    /* BW_GHz = 0.5 / t_rise_ns = 500 / t_rise_ps */
    if (t_rise_ps <= 0.0) {
        return INFINITY;
    }
    return 500.0 / t_rise_ps;  /* 0.5 × 1000 ps/ns → 500 */
}

/**
 * tdr_risetime_degradation
 *
 * t_r_out = √(t_r_in² + t_r_system²)
 *
 * Cascaded risetime formula. When a fast edge passes through multiple
 * bandwidth-limiting elements (cable, probe, oscilloscope), the risetimes
 * add in quadrature.
 *
 * Example: t_r_in = 15 ps, t_r_system = 25 ps → t_r_out ≈ 29.2 ps
 *
 * Reference: Johnson & Graham §1.4.
 */
double tdr_risetime_degradation(double t_rise_in_ps, double t_rise_system_ps)
{
    if (t_rise_in_ps < 0.0 || t_rise_system_ps < 0.0) {
        return 0.0;
    }
    return sqrt(t_rise_in_ps * t_rise_in_ps +
                t_rise_system_ps * t_rise_system_ps);
}

/* ================================================================
 * L1 & L3: Characteristic impedance computation
 * ================================================================ */

/**
 * tdr_z0_from_lc
 *
 * Z_0 = √(L / C)
 *
 * Derived from the Telegrapher's equations for a lossless transmission line.
 * L and C are per-unit-length quantities.
 *
 * The units are chosen so that L (nH/mm) / C (pF/mm) gives:
 *   √(10⁻⁹ / 10⁻¹²) = √(1000) in Ohms, so no scaling factor needed
 *   since nH/mm = 10⁻⁹ H/mm, pF/mm = 10⁻¹² F/mm, ratio = 10³.
 *
 * Example: FR-4 microstrip might have L ≈ 0.3 nH/mm, C ≈ 0.12 pF/mm
 *   Z_0 = √(0.3 / 0.12) = √(2.5) ≈ 1.58 × √(1000) ≈ 50.0 Ω
 *   Wait, let me recompute: 0.3 nH/mm = 0.3×10⁻⁹ H/mm
 *   0.12 pF/mm = 0.12×10⁻¹² F/mm
 *   Ratio = 0.3×10⁻⁹ / 0.12×10⁻¹² = 2.5×10³
 *   √(2.5×10³) = √2500 = 50.0 Ω. Correct!
 *
 * Reference: Pozar §2.1.
 */
double tdr_z0_from_lc(double inductance_nh_per_mm,
                       double capacitance_pf_per_mm)
{
    if (capacitance_pf_per_mm <= 0.0) {
        return INFINITY;
    }
    if (inductance_nh_per_mm < 0.0) {
        return 0.0;
    }
    return sqrt(inductance_nh_per_mm / capacitance_pf_per_mm) * sqrt(1000.0);
}

/**
 * tdr_microstrip_effective_epsr
 *
 * ε_eff = (ε_r + 1)/2 + (ε_r − 1)/2 × 1/√(1 + 12h/W)
 *
 * Accounts for the fact that microstrip fields are partly in the
 * substrate and partly in the air above.
 *
 * Limits:
 *   W/h → 0 (narrow trace): ε_eff → (ε_r + 1)/2
 *   W/h → ∞ (wide trace):  ε_eff → ε_r
 *
 * Reference: Pozar §3.8, IPC-2141A.
 */
double tdr_microstrip_effective_epsr(double epsilon_r,
                                      double width_mm, double height_mm)
{
    double wh_ratio;
    if (height_mm <= 0.0 || epsilon_r < 1.0) {
        return 1.0;
    }
    if (width_mm <= 0.0) {
        return (epsilon_r + 1.0) / 2.0;
    }
    wh_ratio = width_mm / height_mm;
    return (epsilon_r + 1.0) / 2.0 +
           (epsilon_r - 1.0) / 2.0 * (1.0 / sqrt(1.0 + 12.0 / wh_ratio));
}

/**
 * tdr_microstrip_z0
 *
 * Microstrip characteristic impedance using IPC-2141A formulas.
 *
 * For W/h ≤ 1 (narrow traces):
 *   Z_0 = (60 / √ε_eff) × ln(8h/W + W/(4h))
 *
 * For W/h > 1 (wide traces):
 *   Z_0 = 120π / (√ε_eff × (W/h + 1.393 + 0.667 × ln(W/h + 1.444)))
 *
 * The effective width W_eff accounts for strip thickness t:
 *   W_eff = W + (t/π) × ln(4e / √((t/h)² + (t/(W+1.1t))²))
 *
 * Reference: IPC-2141A, Wadell §3.2.
 */
double tdr_microstrip_z0(double width_mm, double height_mm,
                          double epsilon_r, double thickness_mm)
{
    double eps_eff, wh_ratio, z0;
    double w_eff, t;

    if (height_mm <= 0.0 || width_mm <= 0.0 || epsilon_r < 1.0) {
        return 0.0;
    }

    /* Effective width correction for non-zero thickness */
    if (thickness_mm > 0.0) {
        t = thickness_mm;
        w_eff = width_mm + (t / M_PI) *
                log(4.0 * M_E / sqrt((t/height_mm)*(t/height_mm) +
                    (t/(width_mm + 1.1*t))*(t/(width_mm + 1.1*t))));
    } else {
        w_eff = width_mm;
    }

    wh_ratio = w_eff / height_mm;
    eps_eff = tdr_microstrip_effective_epsr(epsilon_r, width_mm, height_mm);

    if (wh_ratio <= 1.0) {
        /* Narrow trace formula */
        z0 = (60.0 / sqrt(eps_eff)) *
             log(8.0 / wh_ratio + wh_ratio / 4.0);
    } else {
        /* Wide trace formula */
        z0 = (120.0 * M_PI) /
             (sqrt(eps_eff) *
              (wh_ratio + 1.393 + 0.667 * log(wh_ratio + 1.444)));
    }

    return z0;
}

/**
 * tdr_stripline_z0
 *
 * Stripline Z0 (IPC-2141A approximation).
 *
 * The stripline conductor is symmetrically centered between two
 * ground planes. All fields are contained within the dielectric.
 *
 * Formula (symmetric stripline):
 *   Z_0 = (60 / √ε_r) × ln(4h / (0.67×π × (0.8W + t)))
 *
 * where h is the total height between ground planes.
 *
 * Reference: IPC-2141A, Wadell §4.2.
 */
double tdr_stripline_z0(double width_mm, double total_height_mm,
                         double epsilon_r, double thickness_mm)
{
    double effective_width, argument;

    if (width_mm <= 0.0 || total_height_mm <= 0.0 || epsilon_r < 1.0) {
        return 0.0;
    }

    /* Effective width accounting for thickness */
    effective_width = 0.8 * width_mm + thickness_mm;

    /* Denominator: 0.67 * π * W_eff */
    argument = (4.0 * total_height_mm) / (0.67 * M_PI * effective_width);

    if (argument <= 0.0) {
        return 0.0;
    }

    return (60.0 / sqrt(epsilon_r)) * log(argument);
}

/**
 * tdr_coplanar_z0
 *
 * Coplanar waveguide (CPW) characteristic impedance.
 *
 * CPW has all conductors on the same layer: a center strip and
 * ground planes on either side. This simplifies fabrication and
 * is widely used in RF IC design.
 *
 * Simplified formula (infinite substrate approximation):
 *   Z_0 = (30π / √ε_eff) × K(k') / K(k)
 *
 * where K is the complete elliptic integral of the first kind,
 * k = a / (a + 2g), k' = √(1 − k²), with a = W/2, g = gap.
 *
 * We approximate Z0 with a closed-form from Wadell:
 *   Z_0 ≈ (60π / √ε_eff) × ln(2 × (1+√k) / (1−√k))⁻¹  for k ≤ 1/√2
 *
 * Reference: Wadell §5.3.
 */
double tdr_coplanar_z0(double width_mm, double gap_mm, double height_mm,
                        double epsilon_r, double thickness_mm)
{
    double a, b, k, k_prime, eps_eff;
    double sqrt_k, ratio;
    (void)thickness_mm;  /* simplified: zero-thickness CPW */

    if (width_mm <= 0.0 || gap_mm <= 0.0 || epsilon_r < 1.0) {
        return 0.0;
    }

    /* Half-width and half-gap for elliptic integral parameters */
    a = width_mm / 2.0;
    b = a + gap_mm;

    /* Guard against degenerate geometry */
    if (b <= a) {
        return 0.0;
    }

    k = a / b;
    k_prime = sqrt(1.0 - k * k);

    /* Effective permittivity: approximate as (ε_r+1)/2 for thick substrate */
    if (height_mm > 0.0 && height_mm < 10.0 * (width_mm + 2.0 * gap_mm)) {
        /* Finite substrate: ε_eff is between (ε_r+1)/2 and ε_r */
        eps_eff = (epsilon_r + 1.0) / 2.0;
    } else {
        eps_eff = (epsilon_r + 1.0) / 2.0;  /* thick substrate limit */
    }

    /* Approximation for K(k')/K(k) using logarithmic form */
    sqrt_k = sqrt(k);
    if (sqrt_k >= 1.0) {
        return INFINITY;
    }
    ratio = (1.0 + sqrt_k) / (1.0 - sqrt_k);

    if (ratio <= 0.0) {
        return INFINITY;
    }

    return (30.0 * M_PI / sqrt(eps_eff)) *
           (1.0 / log(2.0 * ratio));
}

/* ================================================================
 * Initialization and validation
 * ================================================================ */

/**
 * tdr_params_init
 *
 * Default initialization for 50Ω TDR measurement setup.
 */
void tdr_params_init(TDR_Params *params)
{
    if (!params) return;
    params->step_amplitude_v   = 0.2;
    params->step_risetime_ps   = 35.0;
    params->reference_impedance = 50.0;
    params->sample_interval_ps = 1.0;
    params->num_samples        = 4096;
    params->velocity_factor    = 0.695;  /* PTFE / typical low-loss cable */
    params->effective_epsilon_r = 1.0 / (0.695 * 0.695);  /* ≈ 2.07 */
    params->differential_mode  = 0;
}

/**
 * tdr_result_alloc
 *
 * Allocates TDR_Result with internal sample and discontinuity arrays.
 */
TDR_Result *tdr_result_alloc(const TDR_Params *params)
{
    TDR_Result *result;
    size_t n;

    if (!params || params->num_samples == 0 ||
        params->num_samples > TDR_MAX_SAMPLES) {
        return NULL;
    }

    result = (TDR_Result *)calloc(1, sizeof(TDR_Result));
    if (!result) return NULL;

    n = params->num_samples;

    result->samples = (TDR_Sample *)calloc(n, sizeof(TDR_Sample));
    if (!result->samples) {
        free(result);
        return NULL;
    }

    result->discontinuities = (TDR_Discontinuity *)calloc(
        TDR_MAX_DISCONTINUITIES, sizeof(TDR_Discontinuity));
    if (!result->discontinuities) {
        free(result->samples);
        free(result);
        return NULL;
    }

    result->params    = *params;
    result->num_samples = n;
    result->num_discontinuities = 0;
    result->z_min_ohm  = INFINITY;
    result->z_max_ohm  = 0.0;
    result->z_mean_ohm = 0.0;
    result->z_stddev_ohm = 0.0;

    return result;
}

/**
 * tdr_result_free
 */
void tdr_result_free(TDR_Result *result)
{
    if (!result) return;
    free(result->samples);
    free(result->discontinuities);
    free(result);
}

/**
 * tdr_is_valid_impedance
 *
 * For passive circuits, impedance must be ≥ 0.
 * Active circuits can have negative impedance, but TDR
 * typically measures passive structures.
 */
int tdr_is_valid_impedance(double impedance_ohm)
{
    return (impedance_ohm >= 0.0 && isfinite(impedance_ohm)) ? 1 : 0;
}

/**
 * tdr_is_valid_gamma
 *
 * For passive loads: |Γ| ≤ 1.
 * For active loads with gain: |Γ| may exceed 1.
 */
int tdr_is_valid_gamma(double gamma)
{
    return (fabs(gamma) <= 1.0) ? 1 : 0;
}


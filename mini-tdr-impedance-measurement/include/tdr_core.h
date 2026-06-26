/**
 * @file    tdr_core.h
 * @brief   Core TDR (Time Domain Reflectometry) definitions and data structures.
 *
 * TDR is a measurement technique where a fast step or pulse is injected into
 * a transmission line. Impedance discontinuities cause reflections that are
 * analyzed to determine impedance profiles along the line.
 *
 * Knowledge Coverage:
 *   L1 - Definitions: impedance, reflection coefficient, VSWR, return loss
 *   L2 - Core Concepts: TDR step response, reflection analysis
 *   L3 - Mathematical: transmission line equations, gamma-Z conversion
 *
 * Reference Textbooks:
 *   - Paul, "Introduction to Electromagnetic Compatibility", Wiley 2006 (Ch.6)
 *   - Pozar, "Microwave Engineering", Wiley 2012 (Ch.4)
 *   - Dascher, D.J., "Measuring Parasitic Capacitance and Inductance
 *     Using TDR", Hewlett-Packard Journal, April 1996
 *
 * @author  mini-electronic-info
 * @date    2026
 */

#ifndef TDR_CORE_H
#define TDR_CORE_H

#include <stdint.h>
#include <stddef.h>

/* ================================================================
 * L1: Core Definitions
 * ================================================================ */

#define TDR_MAX_SAMPLES  65536
#define TDR_MAX_DISCONTINUITIES  1024

typedef struct {
    double  step_amplitude_v;
    double  step_risetime_ps;
    double  reference_impedance;
    double  sample_interval_ps;
    size_t  num_samples;
    double  velocity_factor;
    double  effective_epsilon_r;
    int     differential_mode;
} TDR_Params;

typedef struct {
    double  time_ps;
    double  distance_mm;
    double  voltage;
    double  impedance;
    double  reflection_coefficient;
} TDR_Sample;

typedef struct {
    size_t  sample_index;
    double  distance_mm;
    double  z_before_ohm;
    double  z_after_ohm;
    double  gamma;
    int     type;
    double  magnitude;
    double  estimated_parasitic;
} TDR_Discontinuity;

#define TDR_DISC_IMPEDANCE_STEP    0
#define TDR_DISC_SERIES_INDUCTIVE  1
#define TDR_DISC_SHUNT_CAPACITIVE  2
#define TDR_DISC_OPEN_CIRCUIT      3
#define TDR_DISC_SHORT_CIRCUIT     4
#define TDR_DISC_RESISTIVE_ANOMALY 5
#define TDR_DISC_CONNECTOR         6
#define TDR_DISC_VIA               7
#define TDR_DISC_BGA_PAD           8

typedef struct {
    TDR_Params        params;
    TDR_Sample       *samples;
    size_t            num_samples;
    TDR_Discontinuity *discontinuities;
    size_t            num_discontinuities;
    double            z_min_ohm;
    double            z_max_ohm;
    double            z_mean_ohm;
    double            z_stddev_ohm;
    double            total_distance_mm;
    double            vswr_max;
} TDR_Result;

typedef struct {
    size_t            num_freq_points;
    double           *freq_hz;
    double           *s11_real;
    double           *s11_imag;
    double           *s21_real;
    double           *s21_imag;
    double            freq_start_hz;
    double            freq_stop_hz;
    double            reference_impedance;
} TDR_SParams;

typedef struct {
    double  trace_width_mm;
    double  trace_thickness_mm;
    double  dielectric_height_mm;
    double  dielectric_constant;
    double  loss_tangent;
    double  gap_mm;
    double  trace_spacing_mm;
    int     geometry_type;
} TDR_Geometry;

#define TDR_GEO_MICROSTRIP          0
#define TDR_GEO_STRIPLINE           1
#define TDR_GEO_COPLANAR_WAVEGUIDE  2
#define TDR_GEO_COPLANAR_GROUNDED   3

#ifdef __cplusplus
extern "C" {
#endif

double tdr_reflection_coefficient(double z_load, double z_source);
double tdr_impedance_from_gamma(double gamma, double z_source);
double tdr_vswr(double gamma);
double tdr_return_loss_db(double gamma);
double tdr_mismatch_loss_db(double gamma);
double tdr_transmission_coefficient(double gamma);
double tdr_time_to_distance(double time_ps, double velocity_factor);
double tdr_distance_to_time(double distance_mm, double velocity_factor);
double tdr_velocity_factor_from_epsr(double epsilon_r);
double tdr_epsr_from_velocity_factor(double velocity_factor);
double tdr_propagation_delay_ps_per_mm(double velocity_factor);
double tdr_spatial_resolution(double risetime_ps, double velocity_factor);
double tdr_required_bandwidth(double spatial_resolution_mm, double velocity_factor);
double tdr_risetime_degradation(double t_rise_in_ps, double t_rise_system_ps);
double tdr_z0_from_lc(double inductance_nh_per_mm, double capacitance_pf_per_mm);
double tdr_microstrip_z0(double width_mm, double height_mm, double epsilon_r, double thickness_mm);
double tdr_microstrip_effective_epsr(double epsilon_r, double width_mm, double height_mm);
double tdr_stripline_z0(double width_mm, double total_height_mm, double epsilon_r, double thickness_mm);
double tdr_coplanar_z0(double width_mm, double gap_mm, double height_mm, double epsilon_r, double thickness_mm);
void tdr_params_init(TDR_Params *params);
TDR_Result *tdr_result_alloc(const TDR_Params *params);
void tdr_result_free(TDR_Result *result);
int tdr_is_valid_impedance(double impedance_ohm);
int tdr_is_valid_gamma(double gamma);

#ifdef __cplusplus
}
#endif

#endif /* TDR_CORE_H */

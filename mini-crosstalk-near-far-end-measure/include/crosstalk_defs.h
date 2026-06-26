/*
 * crosstalk_defs.h - Core Definitions for Crosstalk Measurement
 *
 * L1 Definitions: NEXT, FEXT, coupling coefficients, S-parameters,
 *                 characteristic impedance modes, propagation constants
 * L2 Core Concepts: Capacitive/inductive coupling, odd/even modes
 *
 * References:
 *   Paul, "Introduction to Electromagnetic Compatibility", 2nd ed, Ch.10
 *   Bogatin, "Signal and Power Integrity - Simplified", 2nd ed, Ch.11
 *   Pozar, "Microwave Engineering", 4th ed, Ch.7
 *
 * Courses: MIT 6.630, Stanford EE359, Illinois ECE 451
 */

#ifndef CROSSTALK_DEFS_H
#define CROSSTALK_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>
#include <math.h>

/* Ensure M_PI is defined (needed on Windows/MinGW) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* Port Convention for 4-port coupled-line network:
 *   Port 1 --------+----------+------ Port 2
 *                  |  Line A  |  (aggressor)
 *   Port 3 --------+----------+------ Port 4
 *                  |  Line B  |  (victim)
 *   S31 = NEXT (backward crosstalk)
 *   S41 = FEXT (forward crosstalk)
 */

typedef enum {
    CROSS_COUPLING_NONE       = 0,
    CROSS_COUPLING_CAPACITIVE = 1,
    CROSS_COUPLING_INDUCTIVE  = 2,
    CROSS_COUPLING_MIXED      = 3
} coupling_type_t;

typedef enum {
    CROSS_NEAR_END  = 0,
    CROSS_FAR_END   = 1
} crosstalk_direction_t;

typedef enum {
    CROSS_DOMAIN_FREQUENCY = 0,
    CROSS_DOMAIN_TIME      = 1,
    CROSS_DOMAIN_BOTH      = 2
} measurement_domain_t;

typedef enum {
    CROSS_TERM_MATCHED   = 0,
    CROSS_TERM_OPEN      = 1,
    CROSS_TERM_SHORT     = 2,
    CROSS_TERM_ARBITRARY = 3
} termination_t;

/* Per-Unit-Length parameters (Paul 2006, Eq.10.1-10.4) */

typedef struct {
    double l_self;     /* [H/m] */
    double l_mutual;   /* [H/m] */
} pul_inductance_t;

typedef struct {
    double c_self;     /* [F/m] */
    double c_mutual;   /* [F/m] */
} pul_capacitance_t;

typedef struct {
    pul_inductance_t  L;
    pul_capacitance_t C;
    double            Rdc;
    double            Gdc;
    double            length;
} pul_parameters_t;

/* Coupling coefficients:
 *   k_c = C_mutual / C_self
 *   k_l = L_mutual / L_self
 * From Paul 2006, Eq.10.22-10.23 */

typedef struct {
    double k_capacitive;
    double k_inductive;
    coupling_type_t dominant_type;
} coupling_coefficients_t;

/* Mode impedances (Pozar 2012, Eq.7.73-7.74):
 *   Z_even = sqrt((L_self + L_mutual) / (C_self - C_mutual))
 *   Z_odd  = sqrt((L_self - L_mutual) / (C_self + C_mutual))
 */

typedef struct {
    double z_even;
    double z_odd;
    double vp_even;
    double vp_odd;
    double epsilon_eff_even;
    double epsilon_eff_odd;
} mode_impedances_t;

/* Crosstalk metrics:
 *   NEXT = 20*log10(|S31|) [dB]
 *   FEXT = 20*log10(|S41|) [dB]
 *   PSNEXT = 10*log10(sum(10^(NEXT_i/10))) [dB]
 */

typedef struct {
    double frequency_hz;
    double next_db;
    double fext_db;
    double complex s31;
    double complex s41;
    double insertion_loss_db;
    double return_loss_db;
} crosstalk_point_t;

typedef struct {
    uint32_t          num_points;
    double            freq_start_hz;
    double            freq_stop_hz;
    crosstalk_point_t *points;
} crosstalk_sweep_t;

typedef struct {
    double icn_next_vrms;
    double icn_fext_vrms;
    double psnext_db;
    double psfext_db;
    double worst_next_db;
    double worst_fext_db;
    double worst_next_freq_hz;
    double worst_fext_freq_hz;
} integrated_crosstalk_t;

/* Time-domain crosstalk waveform */

typedef struct {
    uint32_t      num_samples;
    double        time_step_s;
    double        t_start_s;
    double       *next_waveform;
    double       *fext_waveform;
    double       *aggressor_wave;
    double        next_peak_v;
    double        fext_peak_v;
    double        next_fwhm_s;
    double        fext_fwhm_s;
    double        odd_even_delay_diff_s;
} tdr_crosstalk_t;

/* 4-port S-parameter matrix:
 *   [b] = [S][a]
 *   S31 = NEXT, S41 = FEXT
 */

typedef struct {
    double frequency_hz;
    double complex s11, s12, s13, s14;
    double complex s21, s22, s23, s24;
    double complex s31, s32, s33, s34;
    double complex s41, s42, s43, s44;
    double reference_impedance_ohm;
} s4p_matrix_t;

typedef struct {
    double frequency_hz;
    double complex next_s31;
    double complex fext_s41;
    double coupling_length_m;
    int    deembed_valid;
} deembedded_crosstalk_t;

/* VNA configuration */

typedef struct {
    double freq_start_hz;
    double freq_stop_hz;
    uint32_t num_points;
    double if_bandwidth_hz;
    double source_power_dbm;
    int    averaging_factor;
    termination_t term_config;
    double z0_ohm;
    uint32_t port_count;
} vna_config_t;

/* TDR configuration */

typedef struct {
    double tdr_rise_time_s;
    double tdr_amplitude_v;
    double time_window_s;
    uint32_t num_samples;
    double z0_ohm;
    int    differential_mode;
} tdr_config_t;

/* PCB geometries */

typedef struct {
    double trace_width_m;
    double trace_spacing_m;
    double trace_thickness_m;
    double substrate_height_m;
    double epsilon_r;
    double loss_tangent;
    double coupling_length_m;
} microstrip_geometry_t;

typedef struct {
    double trace_width_m;
    double trace_spacing_m;
    double trace_thickness_m;
    double substrate_height_m;
    double epsilon_r;
    double loss_tangent;
    double coupling_length_m;
} stripline_geometry_t;

typedef struct {
    double trace_width_m;
    double trace_spacing_m;
    double pair_spacing_m;
    double substrate_height_m;
    double epsilon_r;
    double coupling_length_m;
    int    is_edge_coupled;
} differential_pair_geometry_t;

/* Crosstalk budget */

typedef struct {
    double total_crosstalk_budget_db;
    double next_budget_db;
    double fext_budget_db;
    double allocated_next_db;
    double allocated_fext_db;
    double margin_next_db;
    double margin_fext_db;
    int    budget_exceeded;
} crosstalk_budget_t;

/* Aggressor/Victim configuration */

typedef struct {
    uint32_t aggressor_id;
    double   rise_time_s;
    double   amplitude_v;
    double   data_rate_bps;
    double   coupling_length_m;
    double   separation_m;
} aggressor_t;

typedef struct {
    double z0_ohm;
    double termination_source_ohm;
    double termination_load_ohm;
    double victim_length_m;
    double sensitivity_mv;
} victim_config_t;

typedef struct {
    uint32_t        num_aggressors;
    aggressor_t    *aggressors;
    victim_config_t victim;
    double          psnext_total_db;
    double          psfext_total_db;
} multi_aggressor_scenario_t;

/* Frequency-dependent loss model parameters */

typedef struct {
    double alpha_d_coeff;
    double alpha_c_coeff;
    double surface_roughness;
    double roughness_factor;
} loss_parameters_t;

/* Crosstalk transfer function */

typedef struct {
    uint32_t       num_freqs;
    double        *frequencies_hz;
    double complex *H_next;
    double complex *H_fext;
    double        *mag_next_db;
    double        *mag_fext_db;
    double        *phase_next_rad;
    double        *phase_fext_rad;
} crosstalk_transfer_function_t;

/* Eye diagram with crosstalk */

typedef struct {
    double eye_height_v;
    double eye_width_ui;
    double worst_case_next_v;
    double worst_case_fext_v;
    double eye_height_with_xtalk_v;
    double eye_width_with_xtalk_ui;
    double total_jitter_rms_s;
    double total_jitter_pp_s;
} eye_crosstalk_metrics_t;

/* Opaque simulation state */
struct crosstalk_sim_state_s;

#ifdef __cplusplus
}
#endif

#endif /* CROSSTALK_DEFS_H */

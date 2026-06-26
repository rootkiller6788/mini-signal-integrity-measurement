/**
 * @file dp_skew_defs.h
 * @brief Differential Pair Skew Measurement ? Core Definitions & Data Structures
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L1 Definitions, L2 Core Concepts
 *
 * This header defines all fundamental types, constants, and data structures
 * for differential pair skew measurement and analysis in high-speed digital
 * interconnect signal integrity.
 *
 * @references
 *   - Paul, "Introduction to Electromagnetic Compatibility", 2nd Ed., 2006
 *   - Bogatin, "Signal and Power Integrity ? Simplified", 3rd Ed., 2018
 *   - Johnson & Graham, "High-Speed Digital Design: A Handbook of Black Magic", 1993
 *   - Hall, Hall & McCall, "High-Speed Digital System Design", 2000
 */

#ifndef DP_SKEW_DEFS_H
#define DP_SKEW_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <complex.h>
#include <math.h>

/* Common math constants (ensure availability regardless of platform) */
#ifndef M_PI
#define M_PI         3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2      1.41421356237309504880
#endif

/* ---------------------------------------------------------------------------
 * L1 Definitions — Fundamental Constants & Enumerations
 * --------------------------------------------------------------------------- */

/** Standard impedance values for differential signaling (ohms) */
#define DP_Z0_DIFF_100      100.0    /* 100? differential (LVDS, PCIe) */
#define DP_Z0_DIFF_90        90.0    /* 90? differential (USB) */
#define DP_Z0_DIFF_85        85.0    /* 85? differential (DDR clock) */
#define DP_Z0_DIFF_120      120.0    /* 120? differential (CAN, RS-485) */
#define DP_Z0_DIFF_150      150.0    /* 150? differential (HDMI TMDS) */

#define DP_Z0_SE_50          50.0    /* Standard single-ended 50? */
#define DP_Z0_SE_40          40.0    /* 40? single-ended */
#define DP_Z0_SE_60          60.0    /* 60? single-ended */

/** Propagation velocities (fraction of speed of light) */
#define DP_VEL_FR4           0.47
#define DP_VEL_FR4_STRIPLINE 0.44
#define DP_VEL_TEFLON        0.70
#define DP_VEL_POLYIMIDE     0.59
#define DP_VEL_ROGERS_4350   0.64
#define DP_VEL_ROGERS_4003   0.69
#define DP_VEL_AIR           1.00

/** Speed of light in vacuum (m/s) ? IEEE 802.3 standard value */
#define DP_C_LIGHT           2.99792458e8

/** Propagation delay per unit length (ps/mm) */
#define DP_DELAY_FR4_PS_PER_MM       7.08
#define DP_DELAY_FR4_STRIP_PS_PER_MM 7.56
#define DP_DELAY_TEFLON_PS_PER_MM    4.76

/** Skew tolerance limits per standard (ps) */
#define DP_SKEW_PCIE_GEN3_MAX    5.0
#define DP_SKEW_PCIE_GEN4_MAX    3.5
#define DP_SKEW_PCIE_GEN5_MAX    2.5
#define DP_SKEW_USB3_1_MAX       5.0
#define DP_SKEW_HDMI_2_1_MAX     10.0
#define DP_SKEW_10GBE_MAX        5.0
#define DP_SKEW_DDR5_CLK_MAX     2.0

typedef enum {
    DP_SKEW_INTRA_PAIR = 0,
    DP_SKEW_INTER_PAIR = 1,
    DP_SKEW_LANE_TO_LANE = 2,
    DP_SKEW_CHIP_TO_CHIP = 3,
    DP_SKEW_PS_TO_NRZ = 4,
    DP_SKEW_MODE_CONV = 5
} dp_skew_type_t;

typedef enum {
    DP_ENC_NRZ = 0,
    DP_ENC_PAM4 = 1,
    DP_ENC_PAM8 = 2,
    DP_ENC_MLT3 = 3,
    DP_ENC_DUOBINARY = 4,
    DP_ENC_Manchester = 5
} dp_encoding_t;

typedef enum {
    DP_INSTR_TDR = 0,
    DP_INSTR_TDT = 1,
    DP_INSTR_VNA = 2,
    DP_INSTR_OSCILLOSCOPE = 3,
    DP_INSTR_SAMPLING_SCOPE = 4,
    DP_INSTR_BERT = 5
} dp_instrument_t;

typedef enum {
    DP_RISE_10_90 = 0,
    DP_RISE_20_80 = 1,
    DP_RISE_30_70 = 2
} dp_rise_convention_t;

typedef enum {
    DP_MMSP_SDD = 0,
    DP_MMSP_SCC = 1,
    DP_MMSP_SCD = 2,
    DP_MMSP_SDC = 3
} dp_mmsp_type_t;

typedef enum {
    DP_JITTER_TJ = 0,
    DP_JITTER_DJ = 1,
    DP_JITTER_RJ = 2,
    DP_JITTER_PJ = 3,
    DP_JITTER_DCD = 4,
    DP_JITTER_ISI = 5,
    DP_JITTER_BUJ = 6,
    DP_JITTER_DDJ = 7
} dp_jitter_type_t;

typedef enum {
    DP_COMPL_PCIE_GEN3 = 0,
    DP_COMPL_PCIE_GEN4 = 1,
    DP_COMPL_PCIE_GEN5 = 2,
    DP_COMPL_USB32_GEN1 = 3,
    DP_COMPL_USB32_GEN2 = 4,
    DP_COMPL_HDMI_20 = 5,
    DP_COMPL_HDMI_21 = 6,
    DP_COMPL_10GBE_KR = 7,
    DP_COMPL_25GBE_KR = 8,
    DP_COMPL_100GBE_CR4 = 9,
    DP_COMPL_DDR5 = 10,
    DP_COMPL_LPDDR5 = 11,
    DP_COMPL_SATA_GEN3 = 12,
    DP_COMPL_CUSTOM = 13
} dp_compliance_std_t;

typedef enum {
    DP_WINDOW_RECTANGULAR = 0,
    DP_WINDOW_HANN = 1,
    DP_WINDOW_HAMMING = 2,
    DP_WINDOW_BLACKMAN = 3,
    DP_WINDOW_KAISER = 4,
    DP_WINDOW_GAUSSIAN = 5,
    DP_WINDOW_CHEBYSHEV = 6
} dp_window_type_t;

typedef enum {
    DP_DELAY_MATCH_NONE = 0,
    DP_DELAY_MATCH_SERPENTINE = 1,
    DP_DELAY_MATCH_TROMBONE = 2,
    DP_DELAY_MATCH_DIELECTRIC = 3,
    DP_DELAY_MATCH_ACTIVE = 4,
    DP_DELAY_MATCH_LENGTH_TUNING = 5
} dp_delay_match_type_t;

/* ---------------------------------------------------------------------------
 * L1 Definitions ? Core Data Structures
 * --------------------------------------------------------------------------- */

typedef struct {
    double voltage;
    double time_ps;
} dp_waveform_point_t;

typedef struct {
    dp_waveform_point_t *signal_p;
    dp_waveform_point_t *signal_n;
    size_t num_points;
    double sample_interval_ps;
    double t_start_ps;
    double t_stop_ps;
    double bit_rate_gbps;
    dp_encoding_t encoding;
} dp_differential_waveform_t;

typedef struct {
    double skew_ps;
    double skew_percent_ui;
    double skew_delay_mm;
    double velocity_factor;
    double confidence_95pct;
    int measurement_count;
    dp_skew_type_t skew_type;
    const char *measurement_method;
} dp_skew_result_t;

typedef struct {
    double complex s_dd;
    double complex s_cc;
    double complex s_cd;
    double complex s_dc;
} dp_sparam_4port_t;

typedef struct {
    dp_sparam_4port_t *data;
    double *freq_ghz;
    size_t num_freq_points;
    double f_start_ghz;
    double f_stop_ghz;
    double z0_diff;
    double z0_comm;
    double cable_delay_ps;
    bool is_deembedded;
} dp_sparam_matrix_t;

typedef struct {
    double mask_width_ui;
    double mask_height_v;
    double mask_center_ui;
    double mask_center_v;
    double eye_height_v;
    double eye_width_ps;
    double eye_width_ui;
    double eye_amplitude_v;
    double crossing_percent;
    double rise_time_ps;
    double fall_time_ps;
    double rms_jitter_ps;
    double peak_to_peak_jitter_ps;
    int mask_hit_count;
    int total_ui_count;
    double skew_ps;
    double eye_height_no_skew;
    double eye_height_with_skew;
    double height_degradation_pct;
    double width_degradation_pct;
} dp_eye_diagram_t;

typedef struct {
    double tj_at_ber;
    double target_ber;
    double dj_pk_pk_ps;
    double rj_rms_ps;
    double rj_pk_pk_ps;
    double pj_amplitude_ps;
    double pj_frequency_mhz;
    double dcd_ps;
    double isi_ps;
    double buj_ps;
    double bathtub_left;
    double bathtub_right;
    double eye_opening_at_ber;
    int decomposition_method;
} dp_jitter_decomp_t;

typedef struct {
    double tdr_rise_time_ps;
    double tdr_amplitude_v;
    double tdr_sample_interval_ps;
    double tdr_time_window_ps;
    double port_impedance;
    bool differential_mode;
    int averaging_count;
    dp_window_type_t window;
} dp_tdr_config_t;

typedef struct {
    double f_start_ghz;
    double f_stop_ghz;
    int num_points;
    double if_bandwidth_khz;
    double source_power_dbm;
    bool full_4port;
    bool mixed_mode;
} dp_vna_config_t;

typedef struct {
    double length_mm;
    double width_mm;
    double spacing_mm;
    double pair_to_pair_mm;
    double dielectric_thickness_mm;
    double copper_thickness_um;
    double relative_permittivity;
    double loss_tangent;
    double surface_roughness_um;
    int num_vias;
    bool has_connector;
} dp_channel_params_t;

typedef struct {
    double target_delay_ps;
    double segment_length_mm;
    double segment_spacing_mm;
    int num_segments;
    double total_length_mm;
    double added_delay_ps;
    double corner_radius_mm;
    double velocity_factor;
    double insertion_loss_db;
    double impedance_perturbation_pct;
} dp_serpentine_t;

typedef struct {
    double *ber_values;
    double *ui_offset_left;
    double *ui_offset_right;
    size_t num_points;
    double tj_at_ber_1e12;
    double tj_at_ber_1e15;
    double eye_center_ui;
    double q_scale;
} dp_bathtub_curve_t;

typedef struct {
    dp_compliance_std_t standard;
    double measured_intra_skew_ps;
    double max_allowed_skew_ps;
    bool skew_pass;
    double measured_diff_impedance;
    double diff_impedance_min;
    double diff_impedance_max;
    bool impedance_pass;
    double insertion_loss_db;
    double max_insertion_loss_db;
    bool loss_pass;
    double return_loss_db;
    double min_return_loss_db;
    bool return_loss_pass;
    double mode_conversion_db;
    double max_mode_conversion_db;
    bool mode_conv_pass;
    bool overall_pass;
    int failed_items;
    const char *failed_descriptions[16];
} dp_compliance_report_t;

typedef struct {
    double *phase_at_freq;
    double *delay_ps;
    size_t num_pairs;
    double *pair_to_pair_skew;
    double max_inter_pair_skew;
    double min_inter_pair_skew;
    double mean_inter_pair_skew;
    double std_inter_pair_skew;
    double reference_freq_ghz;
} dp_phase_skew_analysis_t;

typedef struct {
    double *correlation;
    size_t corr_length;
    double lag_resolution_ps;
    double estimated_skew_ps;
    double correlation_peak;
    double snr_estimate_db;
    int interpolation_factor;
} dp_cross_correlation_t;

typedef struct {
    double R_per_m;
    double L_per_m;
    double C_per_m;
    double G_per_m;
    double Zc;
    double gamma_real;
    double gamma_imag;
    double phase_velocity;
    double attenuation_db_per_m;
    double frequency_hz;
} dp_rlcg_params_t;

typedef struct {
    double mean_skew_ps;
    double std_dev_skew_ps;
    double skew_min_ps;
    double skew_max_ps;
    double skew_95pct;
    double skew_99pct;
    size_t sample_count;
    double *histogram_bins;
    size_t num_histogram_bins;
    double bin_width_ps;
    bool is_normal;
    double normality_p_value;
} dp_skew_statistics_t;

/* ---------------------------------------------------------------------------
 * L3 Mathematical Structures ? Matrix/Vector types
 * --------------------------------------------------------------------------- */

typedef struct {
    double complex *data;
    size_t length;
} dp_complex_vector_t;

typedef struct {
    double *data;
    size_t rows;
    size_t cols;
    bool row_major;
} dp_matrix_t;

typedef struct {
    double x;
    double y;
    double a, b, c, d;
} dp_spline_knot_t;

typedef struct {
    dp_spline_knot_t *knots;
    size_t num_knots;
    bool natural;
} dp_cubic_spline_t;

#endif /* DP_SKEW_DEFS_H */

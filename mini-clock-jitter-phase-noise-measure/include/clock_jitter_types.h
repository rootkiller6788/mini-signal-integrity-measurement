/**
 * clock_jitter_types.h — Core Type Definitions for Jitter & Phase Noise (L1)
 * Reference: IEEE 2414-2020, ITU-T G.810, JEDEC JESD65B, NIST SP 1065
 */
#ifndef CLOCK_JITTER_TYPES_H
#define CLOCK_JITTER_TYPES_H
#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>
#include <math.h>

#define JITTER_MAX_SAMPLES      100000
#define JITTER_DISPLAY_SAMPLES  5000
#define JITTER_HIST_MAX_BINS    256
#define PHASE_NOISE_MAX_POINTS  2048
#define JITTER_KB               1.380649e-23
#define JITTER_QE               1.602176634e-19
#define JITTER_T0               290.0
#define ALLAN_MAX_TAUS          128
#define PLL_MAX_ORDER           6
#define JITTER_DECOMP_MAX_ITER  50
#define JITTER_DECOMP_TOL       1e-9
#define JITTER_PI               3.14159265358979323846
#define JITTER_SQRT2            1.41421356237309504880

typedef enum {
    JITTER_TYPE_PERIOD = 0, JITTER_TYPE_CYCLE_TO_CYCLE = 1,
    JITTER_TYPE_TIE = 2, JITTER_TYPE_N_PERIOD = 3,
    JITTER_TYPE_HALF_PERIOD = 4, JITTER_TYPE_LONG_TERM = 5,
    JITTER_TYPE_PHASE_JITTER = 6, JITTER_TYPE_TIMING_JITTER = 7,
    JITTER_TYPE_PERIODIC = 8
} jitter_type_t;

typedef enum {
    JITTER_COMP_TJ = 0, JITTER_COMP_RJ = 1, JITTER_COMP_DJ = 2,
    JITTER_COMP_PJ = 3, JITTER_COMP_DDJ = 4, JITTER_COMP_DCD = 5,
    JITTER_COMP_BUJ = 6, JITTER_COMP_ISI = 7, JITTER_COMP_SJ = 8
} jitter_component_t;

typedef enum {
    PHASE_NOISE_SSB = 0, PHASE_NOISE_DSB = 1, PHASE_NOISE_AM = 2,
    PHASE_NOISE_PM = 3, PHASE_NOISE_RESIDUAL = 4,
    PHASE_NOISE_ADDITIVE = 5, PHASE_NOISE_ABSOLUTE = 6
} phase_noise_type_t;

typedef enum {
    PNSLOPE_RANDOM_WALK_FM = 0, PNSLOPE_FLICKER_FM = 1,
    PNSLOPE_WHITE_FM = 2, PNSLOPE_FLICKER_PM = 3,
    PNSLOPE_WHITE_PM = 4, PNSLOPE_HYBRID = 5
} phase_noise_slope_t;

typedef enum {
    OSC_TYPE_XO = 0, OSC_TYPE_TCXO = 1, OSC_TYPE_OCXO = 2,
    OSC_TYPE_VCXO = 3, OSC_TYPE_SAW = 4, OSC_TYPE_LC_VCO = 5,
    OSC_TYPE_RING = 6, OSC_TYPE_RC = 7,
    OSC_TYPE_SILICON = 8, OSC_TYPE_RUBIDIUM = 9
} oscillator_type_t;

typedef enum {
    INST_REAL_TIME_SCOPE = 0, INST_SAMPLING_SCOPE = 1,
    INST_PHASE_NOISE_ANA = 2, INST_SPECTRUM_ANALYZER = 3,
    INST_TIA = 4, INST_BERT = 5, INST_VNA = 6, INST_DIGITIZER = 7
} instrument_type_t;

typedef enum {
    JSTAT_RMS = 0, JSTAT_PEAK_PEAK = 1, JSTAT_MEAN = 2,
    JSTAT_MEDIAN = 3, JSTAT_SIGMA = 4, JSTAT_PERCENTILE = 5, JSTAT_CREST = 6
} jitter_statistic_t;

typedef enum {
    BER_1E3 = 0, BER_1E6 = 1, BER_1E9 = 2,
    BER_1E12 = 3, BER_1E15 = 4, BER_1E18 = 5
} ber_level_t;

typedef struct {
    double value_s; double relative_ui; int64_t sample_index; int64_t timestamp_ps;
} jitter_sample_t;

typedef struct {
    jitter_type_t type; double nominal_freq_hz; double nominal_period_s;
    double sample_rate_hz; int64_t num_samples; int64_t num_periods_n;
    double trigger_level_v; double trigger_hysteresis_v;
    bool interleaved; bool exclude_outliers; double outlier_sigma;
    instrument_type_t instrument;
} jitter_meas_config_t;

typedef struct {
    jitter_type_t type; double rms_s; double peak_peak_s;
    double mean_s; double median_s; double sigma_s;
    double rms_ui; double peak_peak_ui; int64_t sample_count;
    double min_value_s; double max_value_s;
    double values[JITTER_DISPLAY_SAMPLES];
    jitter_meas_config_t config;
} jitter_result_t;

typedef struct {
    double bin_edges[JITTER_HIST_MAX_BINS + 1];
    int64_t bin_counts[JITTER_HIST_MAX_BINS];
    int num_bins; double bin_width_s; double min_val_s; double max_val_s;
    double data_mean_s; double data_sigma_s; int64_t total_count;
} jitter_histogram_t;

typedef struct {
    double offset_hz; double l_dbchz; double s_rad2_per_hz; double noise_floor;
} phase_noise_point_t;

typedef struct {
    phase_noise_type_t type; double carrier_freq_hz;
    double start_offset_hz; double stop_offset_hz;
    int num_points; bool log_spacing; double rbw_hz; double vbw_hz;
    int averaging; bool xcorr_mode; int xcorr_count; instrument_type_t instrument;
} pn_meas_config_t;

typedef struct {
    phase_noise_point_t points[PHASE_NOISE_MAX_POINTS];
    int num_points; double carrier_freq_hz; double carrier_power_dbm;
    double integrated_rms_rad; double integrated_rms_s; double integrated_rms_deg;
    double noise_floor_dbchz; double spurious_tone_dbchz; double spurious_tone_hz;
    pn_meas_config_t config;
} pn_measurement_result_t;

typedef struct {
    double tj_pp_ber_s; double rj_rms_s; double rj_pp_ber_s;
    double dj_pp_s; double pj_rms_s; double pj_freq_hz;
    double ddj_pp_s; double dcd_pp_s; double buj_pp_s;
    double left_tail_sigma_s; double right_tail_sigma_s;
    ber_level_t ber; double conversion_confidence;
} jitter_decomposition_t;

typedef struct {
    double tau_s[ALLAN_MAX_TAUS]; double adev[ALLAN_MAX_TAUS];
    double oadev[ALLAN_MAX_TAUS]; double mdev[ALLAN_MAX_TAUS];
    double hdev[ALLAN_MAX_TAUS]; double tdev_s[ALLAN_MAX_TAUS];
    int num_taus; double white_fm_level; double flicker_fm_level;
    double flicker_pm_level; double white_pm_level; double random_walk_fm_level;
    double linear_drift_hz_per_s; char noise_type_dominant[32];
} allan_variance_result_t;

typedef struct {
    oscillator_type_t type; double carrier_freq_hz; double output_power_dbm;
    double loaded_q; double corner_flicker_hz; double noise_figure_db;
    double flicker_noise_coeff; double tuning_sensitivity_hz_v;
    double supply_pushing_hz_v; double temperature_k; double bias_current_ma;
} oscillator_params_t;

typedef struct {
    oscillator_params_t osc; double f0_hz; double ql; double ps_w;
    double f_noise; double fc_hz; double predicted_floor_dbchz;
    double predicted_l_1khz_dbchz; double predicted_l_10khz_dbchz;
    double predicted_l_100khz_dbchz; double predicted_l_1mhz_dbchz;
} leeson_model_t;

typedef struct {
    double ref_freq_hz; double vco_freq_hz; double loop_bw_hz;
    double phase_margin_deg; double charge_pump_current_a;
    double kvco_hz_per_v; double n_divider; double r_divider;
    int loop_filter_order; double loop_filter_zeros_hz[3];
    double loop_filter_poles_hz[4]; double ref_noise_floor_dbchz;
    double vco_floor_dbchz; double pfd_noise_floor_dbchz;
    double div_noise_floor_dbchz; double filt_noise_floor_dbchz;
} pll_noise_params_t;

typedef struct {
    double total_l_dbchz; double ref_contrib_dbchz; double vco_contrib_dbchz;
    double pfd_contrib_dbchz; double div_contrib_dbchz; double filt_contrib_dbchz;
    double total_rms_rad; double total_rms_s; double spur_level_dbchz;
    pll_noise_params_t params;
} pll_noise_result_t;

void jitter_config_init(jitter_meas_config_t *config, double freq_hz);
void pn_config_init(pn_meas_config_t *config, double carrier_hz,
                    double start_hz, double stop_hz, int num_points);
double jitter_crest_factor(ber_level_t ber);
double jitter_q_to_ber(double q_ber);
void jitter_period_to_tie(const double *period_jitter_s, int n, double *tie_s);
void jitter_tie_to_period(const double *tie_s, int n, double *period_s);
void jitter_tie_to_cycle_to_cycle(const double *tie_s, int n, double *c2c_s);
int jitter_n_period(const double *period_s, int n, int np, double *out);
void jitter_statistics(const double *samples, int n,
                       double *rms, double *pkpk, double *mean, double *sigma);
void jitter_histogram_build(const double *samples, int n, jitter_histogram_t *hist);
void jitter_histogram_to_pdf(const jitter_histogram_t *hist, double *pdf);
void jitter_histogram_to_cdf(const jitter_histogram_t *hist, double *cdf);
double jitter_tj_at_ber(double rj_rms, double dj_pp, ber_level_t ber);

#endif

/**
 * @file si_metrics.h
 * @brief Signal Integrity Metrics and Analysis
 *
 * Knowledge Mapping:
 *   L1 Definitions:  Rise time, overshoot, undershoot, ringing, skew,
 *                    crosstalk (NEXT/FEXT), jitter, BER, SNR
 *   L2 Concepts:     Signal quality, timing margin, voltage margin,
 *                    power integrity interaction (SSN/SSO)
 *   L3 Math:         Fourier analysis of signal degradation,
 *                    statistical distributions of jitter
 *   L4 Laws:         Bandwidth-rise time relationship (BW * tr ? 0.35),
 *                    Kramers-Kronig relation for causal channels
 *   L5 Algorithms:   Jitter separation (RJ/DJ/DCD/PJ), BER extrapolation,
 *                    COM computation per IEEE 802.3
 *   L6 Problems:     DDR timing budget, PCIe link budget, SerDes margin
 *
 * Reference: E. Bogatin, "Signal and Power Integrity - Simplified",
 *            3rd Ed, Prentice Hall, 2018.
 *            H. Johnson & M. Graham, "High-Speed Digital Design:
 *            A Handbook of Black Magic", Prentice Hall, 1993.
 */

#ifndef SI_METRICS_H
#define SI_METRICS_H

#include "s_parameter.h"

/* ============================================================================
 * L1: Fundamental SI Metrics
 * ============================================================================ */

/**
 * @brief Time-domain waveform metrics
 */
typedef struct {
    double    amplitude_v;        /**< Peak-to-peak amplitude */
    double    v_high;             /**< Logic high level */
    double    v_low;              /**< Logic low level */
    double    rise_time_20_80_s;  /**< 20%-80% rise time */
    double    fall_time_20_80_s;  /**< 80%-20% fall time */
    double    rise_time_10_90_s;  /**< 10%-90% rise time */
    double    fall_time_10_90_s;  /**< 90%-10% fall time */
    double    overshoot_pct;      /**< Overshoot as % of amplitude */
    double    undershoot_pct;     /**< Undershoot as % of amplitude */
    double    ringing_freq_hz;    /**< Dominant ringing frequency */
    double    ringing_q;          /**< Ringing quality factor */
    double    settling_time_s;    /**< Time to settle within 1% */
    double    slew_rate_v_per_s;  /**< Slew rate */
    double    dc_offset_v;        /**< DC offset */
    double    rms_noise_v;        /**< RMS noise on flat regions */
    double    snr_db;             /**< Signal-to-noise ratio */
} waveform_metrics_t;

/**
 * @brief Crosstalk metrics
 */
typedef struct {
    double    next_db;            /**< Near-End Crosstalk: -20*log10(|S31|) */
    double    fext_db;            /**< Far-End Crosstalk: -20*log10(|S41|) */
    double    next_peak_db;       /**< Peak NEXT in frequency band */
    double    fext_peak_db;       /**< Peak FEXT in frequency band */
    double    power_sum_next_db;  /**< Power-sum NEXT (multiple aggressors) */
    double    power_sum_fext_db;  /**< Power-sum FEXT */
    double    alien_next_db;      /**< Alien NEXT from adjacent channels */
    double    icn_db;             /**< Integrated Crosstalk Noise (IEEE 802.3) */
    double    icr_db;             /**< Insertion loss to Crosstalk Ratio */
} crosstalk_metrics_t;

/**
 * @brief Timing metrics
 */
typedef struct {
    double    skew_ps;             /**< Intra-pair or inter-pair skew */
    double    propagation_delay_ps;/**< End-to-end delay */
    double    group_delay_ps;      /**< Group delay at Nyquist freq */
    double    group_delay_variation_ps; /**< Peak-to-peak delay variation */
    double    phase_linearity_pct; /**< Phase linearity deviation */
} timing_metrics_t;

/**
 * @brief Frequency-domain SI metrics
 */
typedef struct {
    double    bandwidth_3db_hz;    /**< -3 dB bandwidth */
    double    bandwidth_10db_hz;   /**< -10 dB bandwidth */
    double    insertion_loss_at_nyquist_db;  /**< IL at Nyquist frequency */
    double    return_loss_min_db;  /**< Minimum return loss in band */
    double    return_loss_at_nyquist_db;     /**< RL at Nyquist frequency */
    double    mode_conversion_db;  /**< Differential-to-common conversion */
    double    resonant_freqs_hz[8];/**< Up to 8 resonant frequencies */
    int       num_resonances;      /**< Number of resonances found */
} freq_domain_metrics_t;

/* ============================================================================
 * L2: Composite SI Analysis
 * ============================================================================ */

/**
 * @brief Complete signal integrity report
 */
typedef struct {
    waveform_metrics_t  waveform;
    crosstalk_metrics_t crosstalk;
    timing_metrics_t    timing;
    freq_domain_metrics_t freq;
    double              channel_ber;        /**< Estimated channel BER */
    double              timing_margin_ui;   /**< Timing margin in UI */
    double              voltage_margin_v;   /**< Voltage margin at Rx */
    double              com_db;             /**< Channel Operating Margin */
    int                 num_violations;     /**< Number of spec violations */
    char                violations[16][128];/**< Violation descriptions */
} si_report_t;

/* ============================================================================
 * Time-Domain Metrics Functions
 * ============================================================================ */

/**
 * @brief Measure rise time using linear interpolation
 *
 * Rise time = t(80%) - t(20%)
 *
 * Theorem (Bandwidth-Rise Time): BW * tr ? 0.35 for 1st-order RC
 *                                BW * tr ? 0.34 for Gaussian response
 *
 * @param waveform   Voltage samples
 * @param num_pts    Number of samples
 * @param dt_s       Time step
 * @param low_pct    Low threshold (e.g., 0.2 for 20%)
 * @param high_pct   High threshold (e.g., 0.8 for 80%)
 * @return Rise time in seconds, or -1 if edge not found
 */
double si_measure_rise_time(const double *waveform, int num_pts,
                             double dt_s, double low_pct, double high_pct);

/**
 * @brief Measure fall time
 */
double si_measure_fall_time(const double *waveform, int num_pts,
                             double dt_s, double low_pct, double high_pct);

/**
 * @brief Measure overshoot
 *
 * overshoot(%) = (V_peak - V_steady) / (V_steady - V_base) * 100
 */
double si_measure_overshoot(const double *waveform, int num_pts,
                             double dt_s, double v_base, double v_top);

/**
 * @brief Measure undershoot
 */
double si_measure_undershoot(const double *waveform, int num_pts,
                              double dt_s, double v_base, double v_top);

/**
 * @brief Measure ringing frequency and Q factor
 *
 * Identifies damped sinusoidal oscillation on waveform.
 * Uses zero-crossing detection and exponential decay fitting.
 */
int si_measure_ringing(const double *waveform, int num_pts,
                        double dt_s, double *freq_hz, double *q_factor);

/**
 * @brief Measure settling time (time to enter and stay within band)
 *
 * @param band_pct  Tolerance band (e.g., 0.01 for 1%)
 * @return Settling time in seconds
 */
double si_measure_settling_time(const double *waveform, int num_pts,
                                 double dt_s, double final_value,
                                 double band_pct);

/**
 * @brief Measure slew rate (max dV/dt)
 */
double si_measure_slew_rate(const double *waveform, int num_pts,
                             double dt_s);

/**
 * @brief Compute RMS noise on a flat region of the waveform
 */
double si_measure_rms_noise(const double *waveform, int start_idx,
                             int end_idx);

/**
 * @brief Compute SNR from waveform
 *
 * SNR = 20 * log10(A_signal / A_noise_rms)
 */
double si_compute_snr(const double *waveform, int num_pts,
                       double signal_amplitude, double noise_rms);

/* ============================================================================
 * Frequency-Domain Metrics Functions
 * ============================================================================ */

/**
 * @brief Find -3 dB bandwidth from S21 magnitude data
 */
double si_bandwidth_from_s21(const sparam_dataset_t *ds,
                              int port_from, int port_to);

/**
 * @brief Calculate insertion loss at Nyquist frequency
 *
 * f_Nyquist = bit_rate / 2
 * IL_nyquist = -20 * log10(|S21(f_Nyquist)|)
 */
double si_il_at_nyquist(const sparam_dataset_t *ds,
                         double bit_rate_bps,
                         int port_from, int port_to);

/**
 * @brief Find resonances in S11 return loss
 *
 * Detects S11 minima that indicate resonant frequencies.
 * Useful for identifying package/PCB resonances.
 */
int si_find_resonances(const sparam_dataset_t *ds, int port,
                        double *freqs_hz, int max_resonances,
                        double threshold_db);

/**
 * @brief Compute mode conversion SCD21
 *
 * For differential pair on ports 1-2:
 *   SCD21 = (S31 - S32 - S41 + S42) / 2
 *
 * This quantifies differential-to-common mode conversion.
 */
double si_mode_conversion_scd21(const complex_t *s_4x4);

/* ============================================================================
 * Crosstalk Metrics Functions
 * ============================================================================ */

/**
 * @brief Compute NEXT from S-parameters
 *
 * NEXT = -20 * log10(|S31|) where port 3 is near-end of victim
 *
 * @param ds          S-parameter dataset
 * @param freq_idx    Frequency index
 * @param aggr_port   Aggressor input port
 * @param vict_port   Victim near-end port
 * @return NEXT in dB
 */
double si_next_db(const sparam_dataset_t *ds, int freq_idx,
                   int aggr_port, int vict_port);

/**
 * @brief Compute FEXT from S-parameters
 *
 * FEXT = -20 * log10(|S41|) where port 4 is far-end of victim
 */
double si_fext_db(const sparam_dataset_t *ds, int freq_idx,
                   int aggr_port, int vict_port);

/**
 * @brief Compute Power-Sum NEXT for multiple aggressors
 */
double si_power_sum_next(const sparam_dataset_t *ds, int freq_idx,
                          const int *aggressor_ports, int num_aggressors,
                          int victim_port);

/**
 * @brief Compute Power-Sum FEXT for multiple aggressors
 */
double si_power_sum_fext(const sparam_dataset_t *ds, int freq_idx,
                          const int *aggressor_ports, int num_aggressors,
                          int victim_port);

/**
 * @brief Integrated Crosstalk Noise per IEEE 802.3
 *
 * ICN = integral of crosstalk PSD weighted by receiver equalizer
 *
 * This is a key metric for 10GBASE-KR and similar standards.
 */
double si_integrated_crosstalk_noise(const sparam_dataset_t *ds,
                                       double bit_rate_bps,
                                       const int *aggressors, int n_aggr);

/**
 * @brief Insertion loss to Crosstalk Ratio (ICR)
 *
 * ICR = IL - PSXT (all in dB)
 *
 * Higher ICR means better signal quality.
 */
double si_icr_db(const sparam_dataset_t *ds, int freq_idx,
                  const int *aggressors, int n_aggr,
                  int vict_port);

/* ============================================================================
 * L4: Timing Metrics
 * ============================================================================ */

/**
 * @brief Measure intra-pair skew from S-parameters
 *
 * Skew = group_delay(port1) - group_delay(port2)
 *
 * Excessive skew causes mode conversion in differential pairs.
 */
double si_intra_pair_skew(const sparam_dataset_t *ds,
                           int port_p, int port_n);

/**
 * @brief Phase linearity measurement
 *
 * Computes deviation from linear phase (ideal delay)
 * across the frequency band.
 */
double si_phase_linearity(const sparam_dataset_t *ds,
                           int port_from, int port_to);

/* ============================================================================
 * L5: Composite Report Generation
 * ============================================================================ */

/**
 * @brief Generate complete SI report from S-parameter measurements
 *
 * Aggregates all metrics: waveform, crosstalk, timing, frequency.
 * Prints violations against standard thresholds.
 *
 * @param ds      4-port S-parameter dataset (differential pair)
 * @param br_bps  Bit rate
 * @param report  Output report structure
 * @return 0 on success
 */
int si_generate_report(const sparam_dataset_t *ds,
                        double br_bps, si_report_t *report);

/**
 * @brief Print SI report to stdout (human-readable)
 */
void si_report_print(const si_report_t *report);

/**
 * @brief Initialize SI report structure
 */
void si_report_init(si_report_t *report);

/**
 * @brief Free resources in SI report
 */
void si_report_free(si_report_t *report);

/* ============================================================================
 * Signal Integrity Rule-of-Thumb Constants
 * ============================================================================ */

/** Bandwidth-Rise Time product constants */
#define SI_BW_TR_PRODUCT_1ST_ORDER  0.3496  /**< 1st order RC: BW*tr ? 0.35 */
#define SI_BW_TR_PRODUCT_GAUSSIAN   0.3385  /**< Gaussian: BW*tr ? 0.34 */
#define SI_BW_TR_PRODUCT_CRITICAL   0.3960  /**< Critically damped: BW*tr ? 0.40 */

/** FR4 approximate propagation delay: ~170 ps/inch (6.7 ps/mm) */
#define SI_FR4_DELAY_PS_PER_INCH    170.0
#define SI_FR4_DELAY_PS_PER_MM      6.69
#define SI_FR4_DK                    4.0    /**< FR4 dielectric constant at 1 GHz */

/** Maximum recommended IL at Nyquist for common standards (dB) */
#define SI_MAX_IL_PCIE_GEN3         20.0
#define SI_MAX_IL_PCIE_GEN4         28.0
#define SI_MAX_IL_PCIE_GEN5         36.0
#define SI_MAX_IL_USB3_5G           15.0
#define SI_MAX_IL_10GBASE_KR        15.0
#define SI_MAX_IL_DDR5_5600         12.0

/** Minimum NEXT/FEXT recommendations */
#define SI_MIN_NEXT_DB              30.0   /**< Minimum 30 dB NEXT isolation */
#define SI_MIN_FEXT_DB              25.0   /**< Minimum 25 dB FEXT isolation */

#endif /* SI_METRICS_H */

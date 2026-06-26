/**
 * @file tdr.h
 * @brief Time-Domain Reflectometry (TDR) and Time-Domain Transmission (TDT)
 *
 * Knowledge Mapping:
 *   L1 Definitions:  TDR, TDT, impedance profile, rise time, round-trip delay
 *   L2 Concepts:     Time-frequency duality, step/pulse response,
 *                    characteristic impedance vs position
 *   L3 Math:         IFFT from S11 to time domain, convolution,
 *                    inverse scattering
 *   L4 Laws:         Telegrapher's equations, reflection and transmission
 *                    at impedance discontinuities
 *   L5 Algorithms:   Peeling algorithm for impedance profile extraction,
 *                    layer-peeling, IFFT-based TDR
 *   L6 Problems:     PCB trace impedance profiling, cable fault location,
 *                    connector discontinuity identification
 *
 * Reference: D. Pozar, "Microwave Engineering", 4th Ed, Wiley, 2012
 *            Keysight AN 1304-2, "Time Domain Reflectometry Theory"
 */

#ifndef TDR_H
#define TDR_H

#include "s_parameter.h"

/* ============================================================================
 * L1: TDR Core Definitions
 * ============================================================================ */

/**
 * @brief TDR measurement configuration
 */
typedef struct {
    double    start_time_s;       /**< Start of time window */
    double    stop_time_s;        /**< End of time window */
    double    dt_s;               /**< Time step */
    int       num_samples;        /**< Number of time samples */
    double    rise_time_s;        /**< TDR step rise time (10%-90%) */
    double    source_impedance;   /**< Source impedance (typically 50 ohm) */
    double    propagation_velocity; /**< v_p = c/sqrt(epsilon_eff) in m/s */
    int       use_window;         /**< Apply window function (1=Kaiser, 0=none) */
    double    window_beta;        /**< Kaiser window beta parameter */
} tdr_config_t;

/**
 * @brief TDR impedance profile result
 */
typedef struct {
    double   *time_s;            /**< Time axis [num_samples] */
    double   *impedance_ohm;     /**< Impedance vs time [num_samples] */
    double   *reflection_coeff;  /**< Reflection coefficient vs time */
    double   *distance_m;        /**< Distance from reference plane [num_samples] */
    int       num_samples;
    double    peak_impedance;    /**< Maximum impedance found */
    double    min_impedance;     /**< Minimum impedance found */
    double    mean_impedance;    /**< Average impedance */
} tdr_profile_t;

/**
 * @brief TDR discontinuity event
 */
typedef struct {
    double    distance_m;        /**< Location of discontinuity */
    double    time_s;            /**< Time of reflection */
    double    impedance_before;  /**< Z0 before discontinuity */
    double    impedance_after;   /**< Z0 after discontinuity */
    double    reflection_magnitude; /**< Magnitude of reflection */
    int       is_inductive;      /**< 1 if inductive, 0 if capacitive */
} tdr_discontinuity_t;

/* ============================================================================
 * L2: TDR Core Operations
 * ============================================================================ */

/**
 * @brief Convert S11 frequency data to TDR impedance profile via IFFT
 *
 * Algorithm:
 *   1. Extend S11 to DC using extrapolation
 *   2. Form Hermitian symmetric spectrum for real-valued time domain
 *   3. Apply window function (Kaiser/Hamming/None)
 *   4. Compute IFFT to get time-domain reflection rho(t)
 *   5. Convert rho(t) to Z(t) via: Z(t) = Z0 * (1+rho(t))/(1-rho(t))
 *
 * Complexity: O(N log N) via FFT
 *
 * @param ds         S-parameter dataset (uses S11)
 * @param config     TDR configuration
 * @param profile    Output impedance profile (allocated by caller via
 *                   tdr_profile_alloc)
 * @return 0 on success, -1 on error
 */
int tdr_from_s11(const sparam_dataset_t *ds,
                  const tdr_config_t *config,
                  tdr_profile_t *profile);

/**
 * @brief Impedance peeling algorithm for layered media
 *
 * Recovers impedance profile layer-by-layer from reflection response.
 * Each layer reflects a portion of the incident wave; the peeling
 * algorithm removes each layer's contribution sequentially.
 *
 * Algorithm (Layer Peeling):
 *   For k = 0 to N-1:
 *     Gamma_k = reflection at interface k
 *     Z_{k+1} = Z_k * (1+Gamma_k)/(1-Gamma_k)
 *     Remove layer k contribution from signal
 *
 * Reference: Bruckstein & Kailath, "Inverse Scattering for Discrete
 *            Transmission-Line Models", SIAM Review, 1987.
 *
 * Complexity: O(N^2) where N = number of time samples
 */
int tdr_layer_peeling(const double *tdr_waveform,
                       int num_samples, double dt_s,
                       double z0, double vp,
                       double *impedance_profile);

/**
 * @brief Compute round-trip delay from distance
 *
 * t_rt = 2 * distance / v_p
 *
 * where v_p = c / sqrt(epsilon_eff)
 */
double tdr_round_trip_time(double distance_m, double propagation_velocity);

/**
 * @brief Convert time to distance in TDR
 *
 * distance = t * v_p / 2
 * (division by 2 accounts for round-trip travel)
 */
double tdr_time_to_distance(double time_s, double propagation_velocity);

/* ============================================================================
 * L3: Advanced TDR Processing
 * ============================================================================ */

/**
 * @brief Window functions for TDR processing
 *
 * Windows reduce sidelobes in time-domain response at the cost
 * of reduced spatial resolution.
 */
typedef enum {
    TDR_WINDOW_NONE      = 0,
    TDR_WINDOW_HAMMING   = 1,
    TDR_WINDOW_HANN      = 2,
    TDR_WINDOW_KAISER    = 3,
    TDR_WINDOW_BLACKMAN  = 4,
    TDR_WINDOW_GAUSSIAN  = 5
} tdr_window_type_t;

/**
 * @brief Apply window to frequency-domain data before IFFT
 *
 * @param freq_data    Complex frequency-domain data [num_freq]
 * @param num_freq     Number of frequency points
 * @param window_type  Window function selection
 * @param beta         Kaiser window beta (only used for KAISER)
 */
void tdr_apply_window(complex_t *freq_data, int num_freq,
                       tdr_window_type_t window_type, double beta);

/**
 * @brief Low-pass step response synthesis from S-parameters
 *
 * Generates the TDR step response by:
 *   1. Computing H(f) = (1 + S11(f)) / 2
 *   2. Inverse transforming to get step response
 *
 * This is more physical than direct IFFT of S11 because it
 * properly accounts for the DC value.
 */
int tdr_step_response(const sparam_dataset_t *ds,
                       const tdr_config_t *config,
                       double *step_response);

/**
 * @brief Time-domain gating to isolate specific discontinuity
 *
 * After computing the TDR response, a time gate can isolate
 * the reflection from a specific section of the DUT.
 *
 * @param profile         Full TDR profile
 * @param gate_start_m    Gate start distance
 * @param gate_stop_m     Gate stop distance
 * @param gated_profile   Output gated profile
 */
int tdr_time_gating(const tdr_profile_t *profile,
                     double gate_start_m, double gate_stop_m,
                     tdr_profile_t *gated_profile);

/* ============================================================================
 * L4: Telegrapher's Equations in TDR Context
 * ============================================================================ */

/**
 * @brief Compute propagation constant gamma = alpha + j*beta
 *
 * From Telegrapher's equations for a transmission line:
 *   gamma = sqrt((R + jwL)(G + jwC))
 *
 * For low-loss line: alpha ? R/(2Z0) + G*Z0/2, beta ? w*sqrt(LC)
 *
 * @param freq_hz       Frequency
 * @param r_per_m       Resistance per unit length (ohm/m)
 * @param l_per_m       Inductance per unit length (H/m)
 * @param g_per_m       Conductance per unit length (S/m)
 * @param c_per_m       Capacitance per unit length (F/m)
 * @param alpha         Output: attenuation constant (Np/m)
 * @param beta          Output: phase constant (rad/m)
 */
void tdr_propagation_constant(double freq_hz,
                               double r_per_m, double l_per_m,
                               double g_per_m, double c_per_m,
                               double *alpha, double *beta);

/**
 * @brief Characteristic impedance from RLGC parameters
 *
 * Z0 = sqrt((R + jwL)/(G + jwC))
 *
 * For lossless case: Z0 = sqrt(L/C)
 */
complex_t tdr_characteristic_impedance_rlgc(
    double freq_hz, double r_per_m, double l_per_m,
    double g_per_m, double c_per_m);

/**
 * @brief Compute effective dielectric constant from propagation velocity
 *
 * epsilon_eff = (c / v_p)^2
 */
double tdr_effective_permittivity(double propagation_velocity);

/* ============================================================================
 * L5: Discontinuity Detection
 * ============================================================================ */

/**
 * @brief Detect impedance discontinuities in TDR profile
 *
 * Uses first-derivative threshold crossing to identify
 * locations where impedance changes significantly.
 *
 * @param profile       TDR impedance profile
 * @param threshold_pct Threshold for detection (e.g., 5% impedance change)
 * @param events        Output array of discontinuity events
 * @param max_events    Maximum number of events to detect
 * @return Number of discontinuities found
 */
int tdr_detect_discontinuities(const tdr_profile_t *profile,
                                double threshold_pct,
                                tdr_discontinuity_t *events,
                                int max_events);

/**
 * @brief Compute spatial resolution of TDR measurement
 *
 * delta_d = v_p / (2 * f_max)
 *
 * where f_max is the maximum frequency in the S-parameter data.
 * Higher bandwidth ? finer spatial resolution.
 */
double tdr_spatial_resolution(double f_max_hz,
                               double propagation_velocity);

/**
 * @brief Compute maximum unambiguous range
 *
 * d_max = v_p / (2 * delta_f)
 *
 * where delta_f is the frequency step size.
 */
double tdr_max_range(double delta_f_hz, double propagation_velocity);

/* ============================================================================
 * Memory Management
 * ============================================================================ */

tdr_profile_t *tdr_profile_alloc(int num_samples);
void tdr_profile_free(tdr_profile_t *profile);

/**
 * @brief Initialize TDR config with sensible defaults
 */
void tdr_config_init(tdr_config_t *config);

#endif /* TDR_H */

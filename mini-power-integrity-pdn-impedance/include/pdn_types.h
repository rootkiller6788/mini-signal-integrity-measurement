/**
 * @file pdn_types.h
 * @brief Core Power Distribution Network (PDN) Type Definitions
 *
 * The Power Distribution Network delivers clean, stable power from the
 * Voltage Regulator Module (VRM) through PCB planes, vias, and decoupling
 * capacitors to the active device (FPGA, ASIC, processor).
 *
 * PDN impedance Z(f) is the single most important metric: it determines
 * the voltage ripple dV = Z(f) * dI for a given current transient dI.
 *
 * Reference textbooks:
 * - "Power Integrity Modeling and Design" Swaminathan & Engin (2007)
 * - "Signal and Power Integrity - Simplified" Bogatin (2020)
 * - "Principles of Power Integrity for PDN Design" Smith & Bogatin (2017)
 * - "Right the First Time" Lee Ritchey (2003)
 *
 * Course mapping (L1-L9):
 *   L1: Zpdn, Ztarget, RLC parasitics, impedance definitions
 *   L2: PDN impedance profile, target impedance methodology
 *   L3: Complex impedance algebra, RLC network topology
 *   L4: Ohm Law (Z domain), maximum impedance criterion Ztarget = dV/dI
 *   L5: 2-port shunt-through measurement, capacitor selection algorithm
 *   L6: FPGA decoupling network design, anti-resonance mitigation
 *   L7: DDR4 power integrity, SerDes PDN design
 *   L8: Embedded capacitance, EBG structures, measurement de-embedding
 *   L9: Chiplet PDN, AI accelerator power delivery (documented)
 *
 * Schools covered:
 *   MIT 6.002/6.334, Stanford EE292, Berkeley EE290C,
 *   Illinois ECE 451, Michigan EECS 411, Georgia Tech ECE 6360,
 *   TU Munich HF, ETH 227-0455, Tsinghua EMC
 */

#ifndef PDN_TYPES_H
#define PDN_TYPES_H

#include <stddef.h>
#include <complex.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Complex impedance Z = R + jX */
typedef struct {
    double real;
    double imag;
} complex_z_t;

/* Frequency sweep specification */
typedef struct {
    double f_start;
    double f_stop;
    int    n_points;
    int    log_scale;
} freq_sweep_t;

/* Single frequency point with impedance */
typedef struct {
    double      freq;
    complex_z_t impedance;
    double      mag_z;
    double      phase_deg;
} freq_point_t;

/* Ideal resistor: Z_R = R */
typedef struct {
    double resistance;
} res_model_t;

/* Ideal inductor: Z_L = jwL */
typedef struct {
    double inductance;
} ind_model_t;

/* Ideal capacitor: Z_C = -j/(wC) */
typedef struct {
    double capacitance;
} cap_model_t;

/*
 * Real capacitor model - series RLC with parasitics.
 * Z_cap = ESR + j*w*ESL + 1/(j*w*C)
 * At SRF = 1/(2*PI*sqrt(ESL*C)): Im{Z}=0, Z = ESR (minimum)
 * Below SRF: capacitive. Above SRF: inductive.
 */
typedef struct {
    double capacitance;
    double esr;
    double esl;
    double srf;
    double voltage_rating;
    char   dielectric[16];
    char   package[8];
} real_cap_t;

/* Inductor with AC resistance (skin effect) */
typedef struct {
    double inductance;
    double r_dc;
    double skin_freq_3db;
} real_ind_t;

/*
 * Power-Ground plane pair.
 * C_plane = eps0 * eps_r * A / d
 * Typical FR-4 4 mil: ~0.35 nF/cm^2
 */
typedef struct {
    double area_m2;
    double thickness_m;
    double epsilon_r;
    double copper_thickness_m;
    double conduc_s_per_m;
} plane_pair_t;

/*
 * Via parameters.
 * L_via ~ (mu0*h/(2*PI)) * [ln(4h/d) + 1]
 */
typedef struct {
    double height_m;
    double diameter_m;
    double pad_diameter_m;
    double antipad_diameter_m;
} via_params_t;

/* PCB layer definition */
typedef struct {
    int    layer_num;
    char   layer_type[16];
    double thickness_m;
    double elevation_m;
} pcb_layer_t;

/* PCB stackup */
typedef struct {
    pcb_layer_t *layers;
    int          n_layers;
    double       total_thickness_m;
    char         material[32];
} pcb_stackup_t;

/* Decoupling capacitor bank */
typedef struct {
    real_cap_t cap_model;
    int        quantity;
    double     mounting_l_h;
} decap_bank_t;

/* VRM model */
typedef struct {
    double v_nominal;
    double i_max;
    double r_out;
    double l_out;
    double bandwidth_hz;
    double phase_margin_deg;
} vrm_model_t;

/*
 * Complete PDN system model.
 * VRM -> bulk caps -> PCB plane -> MLCC bank -> package -> die
 */
typedef struct {
    vrm_model_t   vrm;
    decap_bank_t *bulk_caps;
    int           n_bulk_caps;
    plane_pair_t  pwr_gnd_plane;
    decap_bank_t *mlcc_banks;
    int           n_mlcc_banks;
    double        pkg_inductance_h;
    double        pkg_resistance_ohm;
    double        die_capacitance_f;
    double        die_resistance_ohm;
    double        v_target;
    double        i_transient;
} pdn_system_t;

/* 2-port shunt-through VNA configuration */
typedef struct {
    double z0;
    double port1_power_dbm;
    double if_bandwidth_hz;
    int    n_averages;
    int    sweep_type;
} vna_config_t;

/* S-parameter measurement point */
typedef struct {
    double          freq_hz;
    double _Complex s11;
    double _Complex s21;
    double _Complex s12;
    double _Complex s22;
} sparams_point_t;

/* --- Inline Utility Functions --- */

static inline complex_z_t cz_make(double r, double x) {
    complex_z_t z; z.real = r; z.imag = x; return z;
}

static inline double cz_mag(complex_z_t z) {
    return sqrt(z.real * z.real + z.imag * z.imag);
}

static inline double cz_phase_rad(complex_z_t z) {
    return atan2(z.imag, z.real);
}

static inline double cz_phase_deg(complex_z_t z) {
    return atan2(z.imag, z.real) * 180.0 / M_PI;
}

static inline double angular_freq(double f_hz) {
    return 2.0 * M_PI * f_hz;
}

static inline double to_db(double linear) {
    if (linear <= 0.0) return -200.0;
    return 20.0 * log10(linear);
}

static inline double from_db(double db) {
    return pow(10.0, db / 20.0);
}

#endif /* PDN_TYPES_H */

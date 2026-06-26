/**
 * @file    tdr_calibration.h
 * @brief   TDR calibration and de-embedding methods.
 *
 * Calibration removes systematic errors from TDR measurements:
 * cable losses, connector effects, probe effects, and reference plane
 * offsets. Supports SOL (Short-Open-Load) calibration, normalization,
 * and de-embedding.
 *
 * Knowledge Coverage:
 *   L5 - Algorithms: SOL calibration, de-embedding, reference plane correction
 *   L8 - Advanced: fixture de-embedding, multi-port calibration
 *
 * Reference:
 *   - IEEE 370-2020, "Standard for Electrical Characterization of
 *     Printed Circuit Board and Related Interconnects at Frequencies
 *     up to 50 GHz"
 *   - Rytting, D., "Network Analyzer Error Models and Calibration
 *     Methods", ARFTG/NIST Short Course, 2004.
 */

#ifndef TDR_CALIBRATION_H
#define TDR_CALIBRATION_H

#include "tdr_core.h"

/* Calibration state codes */
#define TDR_CAL_STATE_UNCALIBRATED  0
#define TDR_CAL_STATE_OPEN          1
#define TDR_CAL_STATE_SHORT         2
#define TDR_CAL_STATE_LOAD          3
#define TDR_CAL_STATE_COMPLETE      4

/* Reference plane types */
#define TDR_REF_PLANE_CONNECTOR     0
#define TDR_REF_PLANE_PROBE_TIP     1
#define TDR_REF_PLANE_USER_DEFINED  2

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief TDR calibration data structure.
 *
 * Stores calibration measurements and computed correction parameters.
 */
typedef struct {
    int             state;                  /**< Calibration state. */
    double          reference_z0;           /**< Reference impedance (Ohms). */
    double          open_reflection;        /**< Open-circuit magnitude. */
    double          short_reflection;       /**< Short-circuit magnitude. */
    double          load_reflection;        /**< Load match quality. */
    double          offset_distance_mm;     /**< Reference plane offset. */
    double          offset_loss_db;         /**< Loss in offset section. */
    double          cable_propagation_vel;  /**< Cable velocity factor. */
    double          cable_z0;               /**< Cable characteristic impedance. */
    TDR_Sample     *open_waveform;          /**< Open calibration waveform. */
    TDR_Sample     *short_waveform;         /**< Short calibration waveform. */
    TDR_Sample     *load_waveform;          /**< Load calibration waveform. */
    size_t          waveform_length;        /**< Length of calibration waveforms. */
} TDR_Calibration;

/* ================================================================
 * L5: Calibration initialization and management
 * ================================================================ */

/**
 * @brief Initialize a TDR_Calibration structure with defaults.
 *
 * Sets state to UNCALIBRATED, Z0 to 50 Ω, and allocates waveform
 * buffer for num_points samples.
 *
 * @param cal         Pointer to calibration struct.
 * @param num_points  Number of samples in calibration waveforms.
 * @param ref_z0      Reference impedance (typically 50.0 Ω).
 * @return            Non-zero on success, 0 on allocation failure.
 *
 * Complexity: O(N) for allocation.
 */
int tdr_calibration_init(TDR_Calibration *cal, size_t num_points,
                          double ref_z0);

/**
 * @brief Free calibration resources.
 * @param cal  Pointer to calibration struct.
 */
void tdr_calibration_free(TDR_Calibration *cal);

/* ================================================================
 * L5: Standard calibration measurements
 * ================================================================ */

/**
 * @brief Record open-circuit calibration measurement.
 *
 * The open standard provides a known Γ = +1 reflection. In practice,
 * the open has a small fringing capacitance that must be accounted for.
 * The measured open waveform is stored for subsequent normalization.
 *
 * @param cal              Calibration struct.
 * @param open_waveform    Voltage waveform for open standard.
 * @param num_points       Number of samples (must match cal->waveform_length).
 * @return                 0 on success, -1 on error.
 *
 * Complexity: O(N).  Reference: Keysight 85052B Cal Kit Manual.
 */
int tdr_cal_open(TDR_Calibration *cal,
                  const double *open_waveform,
                  size_t num_points);

/**
 * @brief Record short-circuit calibration measurement.
 *
 * The short standard provides Γ = −1 reflection. The measured
 * short waveform is stored. In practice, a short has a small
 * series inductance.
 *
 * @param cal              Calibration struct.
 * @param short_waveform   Voltage waveform for short standard.
 * @param num_points       Number of samples.
 * @return                 0 on success, -1 on error.
 *
 * Complexity: O(N).
 */
int tdr_cal_short(TDR_Calibration *cal,
                   const double *short_waveform,
                   size_t num_points);

/**
 * @brief Record matched-load calibration measurement.
 *
 * The load standard ideally provides Γ = 0 (perfect match).
 * In practice, the load return loss is typically > 30 dB.
 * The residual reflection is stored for correction.
 *
 * @param cal              Calibration struct.
 * @param load_waveform    Voltage waveform for load standard.
 * @param num_points       Number of samples.
 * @return                 0 on success, -1 on error.
 *
 * Complexity: O(N).
 */
int tdr_cal_load(TDR_Calibration *cal,
                  const double *load_waveform,
                  size_t num_points);

/* ================================================================
 * L5: Calibration computation and application
 * ================================================================ */

/**
 * @brief Perform full 3-standard (SOL) calibration.
 *
 * Uses the three stored calibration waveforms (open, short, load) to
 * compute a correction that accounts for:
 *   1. Directivity error   (reflections in the source path)
 *   2. Source match error  (imperfect source termination)
 *   3. Frequency response  (cable and connector losses)
 *
 * Formula (L5 — SOL One-Port Error Model):
 *   Γ_actual = (Γ_measured − D) / (S × (Γ_measured − D) + R × (1 − D))
 * where D = directivity, S = source match, R = reflection tracking.
 *
 * @param cal  Calibration struct with all three standards recorded.
 * @return     0 on success, -1 if any standard is missing.
 *
 * Complexity: O(N).  Reference: IEEE 370-2020 §5.3.
 */
int tdr_cal_sol_compute(TDR_Calibration *cal);

/**
 * @brief Apply calibration correction to a measured TDR waveform.
 *
 * @param cal                  Calibrated TDR_Calibration.
 * @param raw_waveform         Uncorrected voltage waveform.
 * @param corrected_waveform   Output corrected waveform.
 * @param num_points           Number of samples.
 * @return                    0 on success, -1 on error.
 *
 * Complexity: O(N).
 */
int tdr_cal_apply(const TDR_Calibration *cal,
                   const double *raw_waveform,
                   double *corrected_waveform,
                   size_t num_points);

/**
 * @brief Set the reference plane position.
 *
 * Adjusts the calibration so that the reference plane is shifted
 * by the specified distance. Accounts for the loss and delay of
 * the offset section.
 *
 * @param cal                 Calibration struct.
 * @param distance_mm         Offset distance (positive = move plane forward).
 * @param velocity_factor     Velocity factor of the offset medium.
 * @param loss_db_per_mm      Loss per mm at measurement bandwidth.
 * @return                    0 on success.
 *
 * Complexity: O(1).  Reference: Keysight App Note 1287-9.
 */
int tdr_cal_set_reference_plane(TDR_Calibration *cal,
                                 double distance_mm,
                                 double velocity_factor,
                                 double loss_db_per_mm);

/* ================================================================
 * L5: Normalization and de-embedding
 * ================================================================ */

/**
 * @brief Normalize TDR waveform relative to reference impedance.
 *
 * Normalization removes the source impedance dependency from the
 * measurement, making it a true ratio of V_reflected / V_incident.
 *
 *   V_normalized(t) = V_measured(t) / V_step − 1
 *
 * @param waveform      Input/output waveform.
 * @param num_points    Number of samples.
 * @param v_step        Step amplitude used for normalization.
 *
 * Complexity: O(N).
 */
void tdr_normalize_waveform(double *waveform, size_t num_points,
                             double v_step);

/**
 * @brief De-embed a fixture or test adapter from TDR measurement.
 *
 * When the DUT is accessed through a known fixture (cable, probe,
 * adapter), de-embedding removes the fixture's effects to reveal
 * the true impedance profile of the DUT alone.
 *
 * Uses time-domain subtraction: the fixture's TDR response is
 * measured separately, and its effect is subtracted using the
 * peeling algorithm in reverse.
 *
 * @param dut_result         TDR_Result containing the DUT+fixture profile.
 * @param fixture_waveform   Standalone fixture TDR waveform.
 * @param deembedded_result  Output: de-embedded DUT profile.
 * @return                   0 on success, -1 on error.
 *
 * Complexity: O(N × M).  Reference: Adamian, V., "De-embedding and
 *            Embedding S-Parameter Networks", IEEE MTT-S, 2010.
 */
int tdr_deembed_fixture(TDR_Result *dut_result,
                         const double *fixture_waveform,
                         TDR_Result *deembedded_result);

/**
 * @brief Port extension: extend reference plane using time-domain gating.
 *
 * Shifts the reference plane by a specified time/distance by
 * mathematically extending the measurement port.
 *
 * @param waveform         Input/output waveform.
 * @param num_points       Number of samples.
 * @param extend_ps        Time to extend by (positive = toward DUT).
 * @param dt_ps            Sample interval.
 *
 * Complexity: O(N).
 */
void tdr_port_extension(double *waveform, size_t num_points,
                         double extend_ps, double dt_ps);

#ifdef __cplusplus
}
#endif

#endif /* TDR_CALIBRATION_H */

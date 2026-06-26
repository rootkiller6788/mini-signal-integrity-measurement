/**
 * @file deembed.h
 * @brief De-embedding Algorithms for Fixture Removal
 *
 * Knowledge Mapping:
 *   L1 Definitions:  De-embedding, test fixture, DUT plane, reference plane
 *   L2 Concepts:     Calibration plane shift, fixture model extraction
 *   L3 Math:         Matrix algebra, linear system solving, cascade theory
 *   L4 Laws:         Causality constraint in de-embedded parameters
 *   L5 Algorithms:   Open-Short, Open-Short-Load, Thru-Reflect-Line (TRL),
 *                    Port Extension, 2x-Thru de-embedding
 *   L6 Problems:     PCB trace de-embedding, connector removal
 *
 * Reference: Agilent AN 1364-1, IEEE 370-2020
 */

#ifndef DEEMBED_H
#define DEEMBED_H

#include "s_parameter.h"

typedef enum {
    FIXTURE_OPEN          = 0,
    FIXTURE_SHORT         = 1,
    FIXTURE_LOAD          = 2,
    FIXTURE_THRU          = 3,
    FIXTURE_REFLECT       = 4,
    FIXTURE_LINE          = 5,
    FIXTURE_2X_THRU       = 6,
    FIXTURE_1X_OPEN       = 7,
    FIXTURE_1X_SHORT      = 8
} fixture_type_t;

typedef struct {
    complex_t s11, s12, s21, s22;
    double    z0_ohm;
    double    electrical_length_m;
    double    loss_db_per_m;
    fixture_type_t type;
} fixture_model_t;

typedef struct {
    double    frequency_hz;
    complex_t short_gamma;
    complex_t open_gamma;
    complex_t load_gamma;
    complex_t thru_s11;
    complex_t thru_s21;
    double    thru_delay_ps;
} cal_standard_t;

typedef struct {
    sparam_dataset_t *dut;
    double            confidence;
    double            residual_error;
    double            condition_num;
    int               ill_conditioned;
} deembed_result_t;

/* De-embedding Algorithms */

int deembed_open_short_1port(complex_t s_meas, complex_t s_open,
                              complex_t s_short, double z0,
                              complex_t *s_dut);

int deembed_osl_1port(complex_t s_meas, complex_t s_open,
                       complex_t s_short, complex_t s_load,
                       double z0, complex_t *s_dut);

int deembed_trl(const complex_t s_thru[4],
                complex_t s_reflect_a, complex_t s_reflect_b,
                const complex_t s_line[4], double line_length_m,
                double z0, const complex_t s_dut[4],
                complex_t s_deembedded[4]);

int deembed_2x_thru(const complex_t s_2x_thru[4],
                     const complex_t s_dut_meas[4],
                     double z0, complex_t s_dut[4],
                     double *quality);

void deembed_port_extension(const complex_t s_input[4],
                             double delay_ps, double freq_hz,
                             complex_t s_output[4]);

int deembed_2port_with_fixtures(const fixture_model_t *fixture_a,
                                 const fixture_model_t *fixture_b,
                                 const complex_t s_meas[4],
                                 double freq_hz,
                                 complex_t s_dut[4]);

int deembed_estimate_fixture_from_os(
    const sparam_dataset_t *s_open,
    const sparam_dataset_t *s_short,
    fixture_model_t *model);

double deembed_error_vector(const fixture_model_t *fa,
                             const fixture_model_t *fb,
                             const complex_t s_dut[4],
                             const complex_t s_meas[4]);

#endif /* DEEMBED_H */

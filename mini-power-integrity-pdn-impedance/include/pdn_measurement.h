#ifndef PDN_MEASUREMENT_H
#define PDN_MEASUREMENT_H
#include "pdn_types.h"

complex_z_t z_from_s21_shunt(double _Complex s21, double z0);
complex_z_t z_from_s11_reflect(double _Complex s11, double z0);
double z_mag_from_s21(double _Complex s21, double z0);
complex_z_t z_two_port_series_through(double _Complex s21, double z0);
double s21_from_z_shunt(complex_z_t z, double z0);
double _Complex s21_ideal_shunt(complex_z_t z_dut, double z0);
void vna_config_default(vna_config_t *cfg);
sparams_point_t measure_impedance_simulated(complex_z_t z_dut, double freq_hz, double z0);
double measurement_dynamic_range(double z0, double noise_floor_dbm, double power_dbm);
double kelvin_connection_error(double lead_r, double dut_z);
void deembed_port_extension(sparams_point_t *sp, double delay_ps, double z0);
#endif

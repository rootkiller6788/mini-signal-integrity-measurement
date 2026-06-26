#ifndef PDN_CAPACITOR_H
#define PDN_CAPACITOR_H
#include "pdn_types.h"

double cap_srf_hz(double capacitance, double esl);
double cap_q_factor(const real_cap_t *cap, double freq_hz);
int cap_is_capacitive(const real_cap_t *cap, double freq_hz);
double cap_effective_bandwidth(const real_cap_t *cap, double z_target, double *f_low, double *f_high);
real_cap_t cap_create(double c, double esr, double esl, double v_rating, const char *dielectric, const char *package_info);

typedef struct { const char *name; real_cap_t model; } cap_lib_entry_t;
#define CAP_LIBRARY_SIZE 24
const cap_lib_entry_t *cap_get_library(void);
const real_cap_t *cap_find_by_value(double capacitance);
void cap_print_library(void);

double cap_antiresonance_freq(const real_cap_t *c1, const real_cap_t *c2);
double cap_antiresonance_peak_z(const real_cap_t *c1, const real_cap_t *c2);
double cap_dc_bias_derating(double c_nominal, double v_applied, double v_rated, const char *dielectric);
double cap_temp_derating(double c_nominal, double temp_c, const char *dielectric);
int cap_select_for_pdn(double z_target, double f_min, double f_max, int *selected, int *quantities, int max_slots);

#endif

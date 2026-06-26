/* jitter_application_utils.c �� Application-Level Jitter Utilities (L7) */
/* Real-world jitter specifications for common interfaces */
#include "clock_jitter_types.h"
#include "phase_noise_core.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

typedef struct { const char *name; double rj_rms_ps; double dj_pp_ps; double tj_1e12_ps; double ui_ps; } iface_jitter_spec_t;

static const iface_jitter_spec_t interface_specs[] = {
    {"PCIe Gen5",      0.15,  1.0,   2.5,   31.25},
    {"PCIe Gen6",      0.10,  0.7,   1.8,   15.625},
    {"USB 3.2 Gen2",   0.5,   3.0,   8.0,  100.0},
    {"USB4",           0.3,   2.0,   5.0,   50.0},
    {"100GbE (CAUI-4)",0.08,  0.5,   1.5,   39.06},
    {"DDR5-6400",      1.0,   5.0,  15.0,  312.5},
    {"JESD204C",       0.2,   1.5,   4.0,   80.0},
    {"HDMI 2.1",       2.0,  10.0,  30.0,  250.0},
    {NULL, 0, 0, 0, 0}};

int jitter_check_interface_compliance(const char *iface_name,
    double rj_rms_ps, double dj_pp_ps, ber_level_t ber, double *margin_ps) {
    if (!iface_name || !margin_ps) return -1;
    for (int i = 0; interface_specs[i].name; i++) {
        if (strcmp(iface_name, interface_specs[i].name) == 0) {
            double Q = jitter_crest_factor(ber) * 0.5;
            double tj = dj_pp_ps + 2.0 * Q * rj_rms_ps;
            *margin_ps = interface_specs[i].tj_1e12_ps - tj;
            return (*margin_ps > 0.0) ? 0 : 1;
        }
    }
    return -1;
}

int jitter_list_supported_interfaces(char *buffer, int buf_size) {
    if (!buffer || buf_size <= 0) return 0;
    int pos = 0;
    for (int i = 0; interface_specs[i].name && pos < buf_size - 30; i++) {
        pos += snprintf(buffer + pos, buf_size - pos, "%s (TJ<%.1fps) ",
                        interface_specs[i].name, interface_specs[i].tj_1e12_ps);
    }
    return pos;
}

double jitter_ui_to_seconds(double ui, double bitrate_gbps) {
    if (bitrate_gbps <= 0.0) return 0.0;
    return ui / (bitrate_gbps * 1e9);
}

double jitter_seconds_to_ui(double seconds, double bitrate_gbps) {
    if (bitrate_gbps <= 0.0) return 0.0;
    return seconds * bitrate_gbps * 1e9;
}/* Additional interface specifications and application functions */
/* SATA Gen3: RJ<0.8ps, DJ<4.0ps, TJ@12.0ps at BER=1e-12, UI=166.7ps */
double jitter_spec_sata_gen3_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* SAS-4: RJ<0.3ps, DJ<2.0ps, TJ@5.5ps at BER=1e-12, UI=44.0ps */
double jitter_spec_sas_4_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* Fibre Channel 64G: RJ<0.15ps, DJ<1.0ps, TJ@2.8ps at BER=1e-12, UI=34.72ps */
double jitter_spec_fibre_channel_64g_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* CPRI v7.0: RJ<0.5ps, DJ<3.0ps, TJ@8.0ps at BER=1e-12, UI=81.38ps */
double jitter_spec_cpri_v7_0_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* eMMC 5.1 HS400: RJ<5.0ps, DJ<20.0ps, TJ@60.0ps at BER=1e-12, UI=2500.0ps */
double jitter_spec_emmc_5_1_hs400_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* DisplayPort 2.0: RJ<1.5ps, DJ<8.0ps, TJ@25.0ps at BER=1e-12, UI=125.0ps */
double jitter_spec_displayport_2_0_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* Thunderbolt 4: RJ<0.3ps, DJ<2.0ps, TJ@5.0ps at BER=1e-12, UI=50.0ps */
double jitter_spec_thunderbolt_4_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* MIPI D-PHY v2.5: RJ<2.0ps, DJ<10.0ps, TJ@30.0ps at BER=1e-12, UI=222.2ps */
double jitter_spec_mipi_d_phy_v2_5_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* Ethernet 10GBASE-T: RJ<1.0ps, DJ<5.0ps, TJ@15.0ps at BER=1e-12, UI=1250.0ps */
double jitter_spec_ethernet_10gbase_t_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* InfiniBand HDR: RJ<0.1ps, DJ<0.8ps, TJ@2.0ps at BER=1e-12, UI=50.0ps */
double jitter_spec_infiniband_hdr_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* RapidIO Gen4: RJ<0.4ps, DJ<2.5ps, TJ@6.0ps at BER=1e-12, UI=100.0ps */
double jitter_spec_rapidio_gen4_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* SpaceFibre: RJ<0.2ps, DJ<1.2ps, TJ@3.5ps at BER=1e-12, UI=250.0ps */
double jitter_spec_spacefibre_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* JESD204B: RJ<0.3ps, DJ<2.0ps, TJ@5.0ps at BER=1e-12, UI=80.0ps */
double jitter_spec_jesd204b_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* Aurora 64B66B: RJ<0.5ps, DJ<3.0ps, TJ@8.0ps at BER=1e-12, UI=60.0ps */
double jitter_spec_aurora_64b66b_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* Interlaken: RJ<0.2ps, DJ<1.5ps, TJ@4.0ps at BER=1e-12, UI=40.0ps */
double jitter_spec_interlaken_tj(double rj,double dj){
  double q=jitter_crest_factor(BER_1E12)*0.5;
  return dj+2*q*rj;
}

/* Jitter budget analysis for high-speed serial link */
double jitter_budget_serial_link(double tx_rj, double tx_dj,
    double channel_dj, double rx_rj, ber_level_t ber) {
    double total_rj = sqrt(tx_rj*tx_rj + rx_rj*rx_rj);
    double total_dj = tx_dj + channel_dj;
    return jitter_tj_at_ber(total_rj, total_dj, ber);
}/* Additional jitter and phase noise utility functions */

double jitter_peak_to_peak_estimate(double rms, double num_sigma) {
    return rms * num_sigma;
}

double jitter_rms_from_peak_to_peak(double pkpk, double num_sigma) {
    return (num_sigma > 0.0) ? pkpk / num_sigma : 0.0;
}

double jitter_wander_tolerance(double f0, double tau) {
    return sqrt(2.0 * tau / f0);
}

double jitter_accumulated_phase_error(double freq_error_hz, double time_s) {
    return freq_error_hz * time_s * 2.0 * JITTER_PI;
}

double jitter_frequency_offset_to_tie_drift(double df_hz, double f0_hz, double time_s) {
    if (f0_hz <= 0.0) return 0.0;
    return df_hz * time_s / f0_hz;
}

int jitter_is_compliant(double measured_tj, double spec_tj, double margin_percent) {
    double margin = spec_tj * (1.0 - margin_percent / 100.0);
    return measured_tj <= margin ? 1 : 0;
}

double jitter_snr_from_jitter(double rms_jitter_s, double ui_s) {
    if (ui_s <= 0.0 || rms_jitter_s <= 0.0) return 100.0;
    return 20.0 * log10(ui_s / rms_jitter_s);
}

double jitter_ber_from_snr(double snr_db) {
    double q = pow(10.0, snr_db / 20.0);
    return 0.5 * (1.0 - 2.0 / sqrt(JITTER_PI) * (q / sqrt(2.0)));
}

double phase_noise_integrated_jitter_alt(const phase_noise_point_t *pts, int n,
    double f_low, double f_high, double f_carrier) {
    if (!pts || n < 2 || f_carrier <= 0.0) return 0.0;
    double integral = pn_integrate_range(pts, n, f_low, f_high);
    return sqrt(2.0 * integral) / (2.0 * JITTER_PI * f_carrier);
}/* Final utility wrappers */
double jitter_calc_rms_from_array(const double *x, int n) { double r,p,m,s; jitter_statistics(x,n,&r,&p,&m,&s); return r; }
double jitter_calc_pkpk_from_array(const double *x, int n) { double r,p,m,s; jitter_statistics(x,n,&r,&p,&m,&s); return p; }
double jitter_calc_mean_from_array(const double *x, int n) { double r,p,m,s; jitter_statistics(x,n,&r,&p,&m,&s); return m; }
double jitter_calc_sigma_from_array(const double *x, int n) { double r,p,m,s; jitter_statistics(x,n,&r,&p,&m,&s); return s; }
int jitter_array_size_check(int n) { return n>0&&n<=JITTER_MAX_SAMPLES ? n : 0; }
double jitter_period_to_freq(double period_s) { return period_s>0?1.0/period_s:0.0; }
double jitter_freq_to_period(double freq_hz) { return freq_hz>0?1.0/freq_hz:0.0; }
double jitter_ui_to_time(double ui_val, double ui_ps) { return ui_val*ui_ps; }
double jitter_time_to_ui(double time_ps, double ui_ps) { return ui_ps>0?time_ps/ui_ps:0.0; }
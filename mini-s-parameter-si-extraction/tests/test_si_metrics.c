#include "si_metrics.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <stdlib.h>

static int tr = 0, tp = 0;
#define T(n) do{tr++;printf("  TEST: %s ... ",n);}while(0)
#define P() do{tp++;printf("PASSED\n");}while(0)

static void test_rise_time_measurement(void) {
    T("Rise time measurement");
    int n = 1000;
    double *waveform = (double*)malloc(n * sizeof(double));
    double dt = 1e-12;
    /* Rising edge from 0 to 1 between samples 100-300 */
    for (int i = 0; i < n; i++) {
        if (i < 100) waveform[i] = 0.0;
        else if (i < 300) waveform[i] = (i - 100) / 200.0;
        else waveform[i] = 1.0;
    }
    double tr = si_measure_rise_time(waveform, n, dt, 0.2, 0.8);
    assert(tr > 0.0);
    free(waveform);
    P();
}

static void test_overshoot_measurement(void) {
    T("Overshoot measurement");
    double waveform[10] = {0.0, 0.5, 1.0, 1.2, 1.15, 1.05, 1.02, 1.01, 1.0, 1.0};
    double os = si_measure_overshoot(waveform, 10, 1e-12, 0.0, 1.0);
    assert(os > 0.0);
    P();
}

static void test_slew_rate(void) {
    T("Slew rate measurement");
    double waveform[5] = {0.0, 0.5, 1.0, 1.5, 2.0};
    double sr = si_measure_slew_rate(waveform, 5, 1e-12);
    assert(sr > 0.0);
    P();
}

static void test_rms_noise(void) {
    T("RMS noise measurement");
    double waveform[100];
    for (int i = 0; i < 100; i++) waveform[i] = 1.0 + 0.01 * sin(i * 0.1);
    double noise = si_measure_rms_noise(waveform, 10, 90);
    assert(noise >= 0.0);
    P();
}

static void test_mode_conversion(void) {
    T("Mode conversion SCD21");
    complex_t s[16] = {0};
    for (int i = 0; i < 4; i++) s[i*4+i] = CMPLX(1.0, 0.0);
    double scd21 = si_mode_conversion_scd21(s);
    assert(scd21 < -30.0);  /* Identity => no mode conversion */
    P();
}

static void test_si_report(void) {
    T("SI report generation");
    sparam_dataset_t *ds = sparam_dataset_alloc(3, 4, 50.0);
    for (int i = 0; i < 3; i++) {
        ds->freq_points[i].frequency_hz = (i+1)*1e9;
        ds->freq_points[i].s_matrix[0] = CMPLX(0.1, 0.0);    /* S11 */
        ds->freq_points[i].s_matrix[4] = CMPLX(0.9, 0.0);    /* S21 = index 1*4+0 */
        ds->freq_points[i].s_matrix[1*4+1] = CMPLX(0.1, 0.0);/* S22 */
    }
    si_report_t report;
    si_generate_report(ds, 10e9, &report);
    assert(report.freq.bandwidth_3db_hz > 0.0 || report.freq.insertion_loss_at_nyquist_db < 0.0);
    si_report_print(&report);
    sparam_dataset_free(ds);
    P();
}

int main(void) {
    printf("=== SI Metrics Tests ===\n\n");
    test_rise_time_measurement();
    test_overshoot_measurement();
    test_slew_rate();
    test_rms_noise();
    test_mode_conversion();
    test_si_report();
    printf("\n=== Results: %d/%d tests passed ===\n", tp, tr);
    return (tp == tr) ? 0 : 1;
}

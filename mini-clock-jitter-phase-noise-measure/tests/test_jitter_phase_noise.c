#include "clock_jitter_types.h"
#include "phase_noise_core.h"
#include "jitter_measurement.h"
#include "jitter_decomposition.h"
#include "allan_variance.h"
#include "pll_noise_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int passed = 0;
#define T(n) do{ printf("  TEST: %s... ", n); fflush(stdout); }while(0)
#define P() do{ passed++; printf("PASS\n"); }while(0)
#define AEQ(a,b) do{ if((a)!=(b)){ printf("FAIL\n"); return; } }while(0)
#define ANEAR(a,b,t) do{ if(fabs((a)-(b))>(t)){ printf("FAIL\n"); return; } }while(0)

static void test_config(void) { T("config"); jitter_meas_config_t c;jitter_config_init(&c,100e6);AEQ(c.nominal_freq_hz,100e6);P(); }
static void test_pn_cfg(void) { T("pn_cfg"); pn_meas_config_t c;pn_config_init(&c,1e9,100,1e6,50);AEQ(c.carrier_freq_hz,1e9);P(); }
static void test_crest(void) { T("crest"); double q=jitter_crest_factor(BER_1E12);ANEAR(q,14.069,0.05);P(); }
static void test_tie(void) { T("tie"); double p[]={1e-12,2e-12,3e-12};double t[3];jitter_period_to_tie(p,3,t);ANEAR(t[0],1e-12,1e-15);ANEAR(t[2],6e-12,1e-15);P(); }
static void test_period(void) { T("period"); double t[]={1e-12,3e-12,6e-12};double p[3];jitter_tie_to_period(t,3,p);ANEAR(p[1],2e-12,1e-15);P(); }
static void test_stats(void) { T("stats"); double x[]={-2,0,2};double r,pk,m,s;jitter_statistics(x,3,&r,&pk,&m,&s);ANEAR(m,0,1e-10);P(); }
static void test_hist(void) { T("hist"); double y[1000];for(int i=0;i<1000;i++)y[i]=(i-500)*1e-15;jitter_histogram_t h;jitter_histogram_build(y,1000,&h);AEQ(h.num_bins>5,1);P(); }
static void test_pdf(void) { T("pdf"); double y[100];for(int i=0;i<100;i++)y[i]=0.0;jitter_histogram_t h;jitter_histogram_build(y,100,&h);AEQ(h.total_count,100);P(); }
static void test_tj(void) { T("tj"); double tj=jitter_tj_at_ber(1e-12,2e-12,BER_1E12);ANEAR(tj,2e-12+14.069*1e-12,1e-13);P(); }
static void test_ssb(void) { T("ssb"); double s=pn_ssb_to_dsb(-160);ANEAR(s,2e-16,1e-20);double l=pn_dsb_to_ssb(s);ANEAR(l,-160,0.1);P(); }
static void test_floor(void) { T("floor"); double nf=pn_thermal_floor(3.0,0.0);ANEAR(nf,-174.0,5.0);P(); }
static void test_osc(void) { T("osc"); oscillator_params_t o;oscillator_params_init(&o,OSC_TYPE_XO,100e6);AEQ(o.loaded_q,100000);P(); }
static void test_leeson(void) { T("leeson"); leeson_model_t m;m.f0_hz=100e6;m.ql=100000;m.ps_w=1e-3;m.f_noise=2;m.fc_hz=1000;double L;leeson_model_compute(&m,10000,&L);P(); }
static void test_nper(void) { T("nper"); double p[]={1,2,3,4,5};double o[10];int v=jitter_n_period(p,5,3,o);AEQ(v,3);ANEAR(o[2],12,1e-10);P(); }
static void test_c2c(void) { T("c2c"); double t[]={0,1,3,6};double c[4];jitter_tie_to_cycle_to_cycle(t,4,c);P(); }
static void test_pll(void) { T("pll"); pll_noise_params_t pp;pll_noise_params_init(&pp);pll_noise_result_t pr;pll_noise_predict(&pp,10000,&pr);P(); }

int main(void) {
  printf("=== Jitter & Phase Noise Test Suite ===\n"); fflush(stdout);
  test_config();
  test_pn_cfg();
  test_crest();
  test_tie();
  test_period();
  test_stats();
  test_hist();
  test_pdf();
  test_tj();
  test_ssb();
  test_floor();
  test_osc();
  test_leeson();
  test_nper();
  test_c2c();
  test_pll();
  printf("\n=== %d/%d tests passed ===\n", passed, 16);
  return (passed == 16) ? 0 : 1;
}
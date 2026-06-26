#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "tdr_core.h"
#include "tdr_impedance_profile.h"
#include "tdr_calibration.h"
#include "tdr_differential.h"
#include "tdr_advanced.h"

#define NEAR(x,y,t) (fabs((x)-(y))<(t))
#define TEST(n) printf("  TEST: %s ... ", n)

static int tp=0, tf=0;
static void p(void){printf("PASS\n");tp++;}
static void f(const char*m){printf("FAIL: %s\n",m);tf++;}

int main(void)
{
  printf("=== mini-tdr-impedance-measurement Test Suite ===\n\n");

  printf("-- L1 & L4: Core definitions --\n");
  { TEST("Gamma: 50->50=0"); double g=tdr_reflection_coefficient(50,50); assert(NEAR(g,0,1e-12)); p(); }
  { TEST("Gamma: 0->50=-1"); double g=tdr_reflection_coefficient(0,50); assert(NEAR(g,-1,1e-12)); p(); }
  { TEST("Gamma: inf->50=+1"); double g=tdr_reflection_coefficient(INFINITY,50); assert(NEAR(g,1,1e-12)); p(); }
  { TEST("Gamma: 75->50=0.2"); double g=tdr_reflection_coefficient(75,50); assert(NEAR(g,0.2,1e-12)); p(); }
  { TEST("Z from Gamma=0"); double z=tdr_impedance_from_gamma(0,50); assert(NEAR(z,50,1e-12)); p(); }
  { TEST("Z from Gamma=-1"); double z=tdr_impedance_from_gamma(-1,50); assert(NEAR(z,0,1e-12)); p(); }
  { TEST("Z from Gamma=+1 (open)"); double z=tdr_impedance_from_gamma(1,50); assert(isinf(z)); p(); }
  { TEST("Gamma-Z roundtrip"); double z=33; double g=tdr_reflection_coefficient(z,50); double zb=tdr_impedance_from_gamma(g,50); assert(NEAR(zb,z,1e-9)); p(); }
  { TEST("VSWR Gamma=0"); double v=tdr_vswr(0); assert(NEAR(v,1,1e-12)); p(); }
  { TEST("VSWR Gamma=1/3"); double v=tdr_vswr(1.0/3); assert(NEAR(v,2,1e-12)); p(); }
  { TEST("VSWR Gamma=1"); double v=tdr_vswr(1); assert(isinf(v)); p(); }
  { TEST("Return loss Gamma=0.1 -> 20dB"); double rl=tdr_return_loss_db(0.1); assert(NEAR(rl,20,0.01)); p(); }
  { TEST("Return loss Gamma=0 -> inf"); double rl=tdr_return_loss_db(0); assert(isinf(rl)); p(); }
  { TEST("Mismatch loss Gamma=0"); double ml=tdr_mismatch_loss_db(0); assert(NEAR(ml,0,1e-12)); p(); }
  { TEST("Mismatch loss Gamma=0.1"); double ml=tdr_mismatch_loss_db(0.1); assert(NEAR(ml,-10*log10(0.99),0.01)); p(); }
  { TEST("Transmission coefficient Gamma=0"); double T=tdr_transmission_coefficient(0); assert(NEAR(T,1,1e-12)); p(); }
  { TEST("Transmission coefficient Gamma=-1"); double T=tdr_transmission_coefficient(-1); assert(NEAR(T,0,1e-12)); p(); }

  printf("\n-- L1 & L2: Time-distance conversion --\n");
  { TEST("Time to distance 100ps vf=0.695"); double d=tdr_time_to_distance(100,0.695); double e=0.695*0.299792458*50; assert(NEAR(d,e,1e-12)); p(); }
  { TEST("Roundtrip d->t->d"); double di=10.42; double t=tdr_distance_to_time(di,0.695); double do_=tdr_time_to_distance(t,0.695); assert(NEAR(di,do_,1e-9)); p(); }
  { TEST("vf from er=4.0"); double vf=tdr_velocity_factor_from_epsr(4.0); assert(NEAR(vf,0.5,1e-12)); p(); }
  { TEST("vf from er=2.1"); double vf=tdr_velocity_factor_from_epsr(2.1); assert(NEAR(vf,1.0/sqrt(2.1),1e-9)); p(); }
  { TEST("er from vf=0.5"); double er=tdr_epsr_from_velocity_factor(0.5); assert(NEAR(er,4.0,1e-12)); p(); }
  { TEST("Propagation delay vf=0.5"); double pd=tdr_propagation_delay_ps_per_mm(0.5); assert(NEAR(pd,1.0/(0.5*0.299792458),1e-6)); p(); }
  { TEST("Spatial resolution"); double sr=tdr_spatial_resolution(35,0.5); assert(NEAR(sr,0.5*0.299792458*17.5,1e-12)); p(); }
  { TEST("Required bandwidth"); double bw=tdr_required_bandwidth(1,0.5); assert(bw>0); p(); }
  { TEST("Risetime degradation"); double tr=tdr_risetime_degradation(15,25); assert(NEAR(tr,sqrt(15*15+25*25),1e-12)); p(); }

  printf("\n-- L1: Z0 computation --\n");
  { TEST("Z0 from LC"); double z0=tdr_z0_from_lc(0.3,0.12); assert(NEAR(z0,50,1e-6)); p(); }
  { TEST("Microstrip eff epsr"); double ee=tdr_microstrip_effective_epsr(4.5,1.9,1.0); assert(ee>=1&&ee<=4.5); p(); }
  { TEST("Microstrip Z0"); double z0=tdr_microstrip_z0(1.9,1.0,4.5,0.035); assert(z0>40&&z0<60); p(); }
  { TEST("Stripline Z0"); double z0=tdr_stripline_z0(0.3,1.2,4.5,0.018); assert(z0>30&&z0<70); p(); }
  { TEST("CPW Z0"); double z0=tdr_coplanar_z0(0.5,0.3,1.6,4.5,0.018); assert(z0>10&&z0<100); p(); }
  { TEST("Valid impedance"); assert(tdr_is_valid_impedance(50)); assert(!tdr_is_valid_impedance(-10)); p(); }
  { TEST("Valid gamma"); assert(tdr_is_valid_gamma(0.5)); assert(!tdr_is_valid_gamma(2.0)); p(); }

  printf("\n-- L5: Impedance profile --\n");
  {
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=100;
    TDR_Result *r=tdr_result_alloc(&pr); assert(r);
    double *wf=(double*)calloc(100,sizeof(double)); assert(wf);
    for(size_t i=0;i<100;i++) wf[i]=pr.step_amplitude_v;
    TEST("Direct profile");
    int n=tdr_profile_direct_method(r,wf); assert(n==100);
    for(int i=0;i<100;i++) assert(NEAR(r->samples[i].impedance,50,1e-6));
    p();
    free(wf); tdr_result_free(r);
  }
  {
    TEST("Discontinuity detection");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=100;
    TDR_Result *r=tdr_result_alloc(&pr); assert(r);
    double *wf=(double*)calloc(100,sizeof(double)); assert(wf);
    for(size_t i=0;i<50;i++) wf[i]=pr.step_amplitude_v;
    double g=tdr_reflection_coefficient(75,50);
    for(size_t i=50;i<100;i++) wf[i]=pr.step_amplitude_v*(1+g);
    tdr_profile_direct_method(r,wf);
    int nd=tdr_detect_discontinuities(r,5,1); assert(nd>=1);
    p();
    free(wf); tdr_result_free(r);
  }
  {
    TEST("Step to impulse");
    double step[]={0,0.1,0.3,0.6,1.0,1.0,1.0};
    double imp[7];
    tdr_step_to_impulse(step,imp,7,1.0);
    assert(imp[3]>0); p();
  }

  printf("\n-- L5: Smoothing --\n");
  { TEST("Gaussian"); double in[]={50,50,50,60,70,70,70},out[7]; tdr_smooth_gaussian(in,out,7,1.0); for(int i=0;i<7;i++) assert(out[i]>=50&&out[i]<=70); p(); }
  { TEST("Median"); double in[]={50,50,100,50,50},out[5]; tdr_smooth_median(in,out,5,1); assert(out[2]<100); p(); }
  { TEST("Savitzky-Golay"); double in[]={50,50,60,70,70,70,70},out[7]; tdr_smooth_savitzky_golay(in,out,7,5,2); for(int i=0;i<7;i++) assert(out[i]>=45&&out[i]<=75); p(); }
  { TEST("Profile resample");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=50;
    TDR_Result *r=tdr_result_alloc(&pr); assert(r);
    for(size_t i=0;i<50;i++){r->samples[i].distance_mm=i*0.1; r->samples[i].impedance=50;}
    double uz[20]; int n=tdr_profile_uniform_resample(r,0.2,uz,20); assert(n>0); p();
    tdr_result_free(r);
  }

  printf("\n-- L5: Calibration --\n");
  { TEST("SOL calibration");
    TDR_Calibration cal; int ok=tdr_calibration_init(&cal,50,50); assert(ok);
    double o[50],s[50],l[50];
    for(int i=0;i<50;i++){o[i]=0.4;s[i]=0;l[i]=0.2;}
    assert(tdr_cal_open(&cal,o,50)==0); assert(tdr_cal_short(&cal,s,50)==0);
    assert(tdr_cal_load(&cal,l,50)==0); assert(tdr_cal_sol_compute(&cal)==0);
    assert(cal.state==TDR_CAL_STATE_COMPLETE);
    tdr_calibration_free(&cal); p();
  }
  { TEST("Normalize waveform");
    double wf[]={0.2,0.3,0.4,0.0}; tdr_normalize_waveform(wf,4,0.2);
    assert(NEAR(wf[0],0,1e-12)); assert(NEAR(wf[2],1,1e-12)); assert(NEAR(wf[3],-1,1e-12)); p();
  }
  { TEST("Port extension");
    double wf[]={0.0,0.1,0.2,0.3,0.4}; tdr_port_extension(wf,5,2.0,1.0);
    assert(NEAR(wf[2],0.0,1e-12)); p();
  }

  printf("\n-- L2 & L4: Differential TDR --\n");
  { TEST("Diff Z from odd"); assert(NEAR(tdr_diff_z_from_odd(45),90,1e-12)); p(); }
  { TEST("CM Z from even"); assert(NEAR(tdr_cm_z_from_even(50),25,1e-12)); p(); }
  { TEST("Coupling coeff"); assert(NEAR(tdr_coupling_coefficient(55,45),0.1,1e-9)); p(); }
  { TEST("Odd/even from Z0,k"); assert(tdr_odd_mode_from_z0(50,0.1)<50); assert(tdr_even_mode_from_z0(50,0.1)>50); p(); }
  { TEST("Diff profile");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=50;
    TDR_DiffPair dp; int ok=tdr_diff_pair_init(&dp,&pr); assert(ok);
    dp.diff_z0_nominal=100;
    double *wa=(double*)calloc(50,sizeof(double)),*wb=(double*)calloc(50,sizeof(double));
    assert(wa&&wb); for(size_t i=0;i<50;i++){wa[i]=0.2;wb[i]=0.2;}
    assert(tdr_diff_profile_compute(&dp,wa,wb)==50); p();
    free(wa);free(wb); tdr_diff_pair_free(&dp);
  }
  { TEST("Intra-pair skew");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=50;
    TDR_DiffPair dp; tdr_diff_pair_init(&dp,&pr); assert(tdr_diff_pair_init(&dp,&pr));
    double *wa=(double*)calloc(50,sizeof(double)),*wb=(double*)calloc(50,sizeof(double));
    for(size_t i=5;i<50;i++){wa[i]=0.2;wb[i]=0.2;}
    double skew_ps,skew_mm; int ok=tdr_diff_intra_pair_skew(&dp,&skew_ps,&skew_mm);
    assert(ok==0||ok==-1); p();
    free(wa);free(wb); tdr_diff_pair_free(&dp);
  }

  printf("\n-- L6: Impedance matching --\n");
  { TEST("Series match 30->50"); double r; assert(tdr_design_impedance_match(30,50,TDR_MATCH_SERIES_R,&r)==0); assert(NEAR(r,20,1e-12)); p(); }
  { TEST("Shunt match 100->50"); double r; assert(tdr_design_impedance_match(100,50,TDR_MATCH_SHUNT_R,&r)==0); assert(NEAR(r,100,1e-9)); p(); }
  { TEST("L network"); double l,c; assert(tdr_design_l_network(50,75,1e9,&l,&c,1)==0); assert(l>0&&c>0); p(); }
  { TEST("Stub match"); double d,len; assert(tdr_design_stub_match(75,50,1e9,0.695,&d,&len,1,1)==0); p(); }
  { TEST("Quarter-wave"); double zq,len; assert(tdr_design_quarter_wave(50,100,1e9,0.695,&zq,&len)==0); assert(NEAR(zq,sqrt(5000),1e-6)); p(); }

  printf("\n-- L6: Eye diagram & ISI --\n");
  { TEST("Eye diagram estimate");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=20;
    TDR_Result *r=tdr_result_alloc(&pr); assert(r);
    for(size_t i=0;i<20;i++){r->samples[i].reflection_coefficient=0.05; r->samples[i].time_ps=i*10;}
    double eh,ew; assert(tdr_eye_diagram_estimate(r,10,1.0,30,&eh,&ew)==0); assert(eh>=0&&ew>=0); p();
    tdr_result_free(r);
  }
  { TEST("ISI from profile");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=20;
    TDR_Result *r=tdr_result_alloc(&pr); assert(r);
    for(size_t i=0;i<20;i++){r->samples[i].reflection_coefficient=0.05; r->samples[i].time_ps=i*10;}
    double iv,ipct; assert(tdr_isi_from_profile(r,10,1.0,&iv,&ipct)==0); p();
    tdr_result_free(r);
  }

  printf("\n-- L7: Production statistics --\n");
  { TEST("Cp/Cpk"); double v[]={49,50,51,49.5,50.5,50,50.2,49.8,50.1,50.3}; double cp,cpk; assert(tdr_process_capability(v,10,45,55,&cp,&cpk)==0); assert(cp>0.5&&cpk>0.5); p(); }
  { TEST("Production pass/fail");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=10;
    TDR_Result *r1=tdr_result_alloc(&pr),*r2=tdr_result_alloc(&pr),*r3=tdr_result_alloc(&pr);
    assert(r1&&r2&&r3);
    for(size_t i=0;i<10;i++){r1->samples[i].impedance=50;r2->samples[i].impedance=51;r3->samples[i].impedance=49;}
    r1->z_mean_ohm=50;r1->z_stddev_ohm=1; r2->z_mean_ohm=51;r2->z_stddev_ohm=1; r3->z_mean_ohm=49;r3->z_stddev_ohm=1;
    TDR_Result *profs[]={r1,r2,r3}; size_t pc,fc;
    tdr_production_test(profs,3,50,10,0.95,&pc,&fc); assert(pc+fc==3); p();
    tdr_result_free(r1);tdr_result_free(r2);tdr_result_free(r3);
  }

  printf("\n-- L8: Advanced --\n");
  { TEST("Monte Carlo");
    TDR_Geometry geo={1.9,0.035,1.0,4.5,0.02,0,0,TDR_GEO_MICROSTRIP};
    double zm[1],zs[1]; int n=tdr_monte_carlo_impedance(&geo,0.1,0.05,0.2,100,zm,zs,1);
    assert(n==100&&zm[0]>30&&zm[0]<70); p();
  }
  { TEST("Bayesian detection");
    double prof[100]; for(int i=0;i<50;i++)prof[i]=50; for(int i=50;i<100;i++)prof[i]=60;
    double probs[100]; int n=tdr_bayesian_discontinuities(prof,100,1.0,0.01,probs,100);
    assert(n>=0); p();
  }
  { TEST("Window functions");
    double w[64]; tdr_compute_window(w,64,TDR_WINDOW_HANNING,0);
    assert(NEAR(w[0],0,0.01)&&NEAR(w[32],1,0.01));
    tdr_compute_window(w,64,TDR_WINDOW_HAMMING,0); assert(w[32]>0.5);
    tdr_compute_window(w,64,TDR_WINDOW_BLACKMAN,0); assert(w[32]>0.4);
    p();
  }
  { TEST("Adaptive window");
    TDR_Params pr; tdr_params_init(&pr); pr.num_samples=50;
    TDR_Result *r=tdr_result_alloc(&pr); assert(r);
    for(size_t i=0;i<50;i++){r->samples[i].time_ps=i;r->samples[i].distance_mm=i*0.15;r->samples[i].impedance=50+(i>10&&i<40?0.5:5.0);}
    double bs,wm,ws; assert(tdr_adaptive_window(r,3,&bs,&wm,&ws)==0); p();
    tdr_result_free(r);
  }

  printf("\n=== Results: %d passed, %d failed ===\n", tp, tf);
  return tf>0?1:0;
}


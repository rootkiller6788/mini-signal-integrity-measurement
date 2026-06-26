/** @example example_ddr4_pdn.c
 * @brief DDR4 Memory Power Integrity Example
 * VDD=1.2V, VTT=0.6V, I_step=2A, tr=200ps
 */
#include <stdio.h>
#include <math.h>
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_capacitor.h"
#include "../include/pdn_target.h"
#include "../include/pdn_resonance.h"
#include "../include/pdn_vrm.h"
#include "../include/pdn_network.h"

int main(void) {
    printf("=== DDR4 PDN Design Example ===\n");
    double vddr=1.2, istep=2.0, tr=200e-12;
    double zt=ztarget_constant(vddr,3.0,istep);
    printf("Ztarget: %.4f Ohm (%.1f mOhm)\n",zt,zt*1000);

    double fknee=0.35/tr;
    printf("Bandwidth: %.1f GHz\n\n",fknee/1e9);

    pdn_system_t pdn;
    pdn_system_init_default(&pdn,vddr,istep);
    pdn.vrm=vrm_create(1.2,5.0,0.003,30e-9,80000.0,60.0);

    decap_bank_t mlcc[3];
    mlcc[0].cap_model=cap_create(100e-9,0.03,0.5e-9,16,"X7R","0402");
    mlcc[0].quantity=20; mlcc[0].mounting_l_h=0.3e-9;
    mlcc[1].cap_model=cap_create(1e-6,0.015,0.8e-9,10,"X7R","0603");
    mlcc[1].quantity=10; mlcc[1].mounting_l_h=0.5e-9;
    mlcc[2].cap_model=cap_create(10e-6,0.008,1.3e-9,10,"X7R","0805");
    mlcc[2].quantity=4; mlcc[2].mounting_l_h=0.8e-9;
    pdn.mlcc_banks=mlcc; pdn.n_mlcc_banks=3;

    decap_bank_t bulk;
    bulk.cap_model=cap_create(330e-6,0.012,3.0e-9,6.3,"AlPoly","SMD");
    bulk.quantity=1; bulk.mounting_l_h=2.0e-9;
    pdn.bulk_caps=&bulk; pdn.n_bulk_caps=1;

    freq_sweep_t sw={100.0,2e9,200,1};
    freq_point_t results[200];
    pdn_impedance_sweep(&pdn,&sw,results);

    double max_z=pdn_find_max_impedance(results,200);
    double pf=0;
    pdn_find_peak(results,200,&pf);
    double margin=pdn_margin_db(results,200,zt);

    printf("=== Results ===\n");
    printf("Max |Z|: %.4f Ohm at %.2e Hz\n",max_z,pf);
    printf("Margin: %.1f dB\n",margin);
    printf("Status: %s\n",margin>0?"PASS":"FAIL");

    double af[32];
    int na=find_antiresonances(results,200,af,32);
    printf("Anti-resonance peaks: %d\n",na);
    for(int i=0;i<na;i++) printf("  %.2e Hz\n",af[i]);

    printf("\nImpedance profile:\n");
    for(int i=0;i<200;i+=30)
        printf("%-12.2e %-12.4f\n",results[i].freq,results[i].mag_z);
    return margin>0?0:1;
}

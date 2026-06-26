/** @example example_fpga_pdn.c
 * @brief FPGA PDN Design Example
 * Complete decoupling network design for 100K LUT FPGA.
 * 1.0V core, 5A, 5% ripple tolerance.
 */
#include <stdio.h>
#include <math.h>
#include "../include/pdn_types.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_capacitor.h"
#include "../include/pdn_target.h"
#include "../include/pdn_vrm.h"
#include "../include/pdn_network.h"

int main(void) {
    printf("=== FPGA PDN Design Example ===\n");
    double vcore=1.0, imax=5.0, ripple=5.0;
    double zt=ztarget_constant(vcore,ripple,imax);
    printf("Ztarget = %.4f Ohm (%.1f mOhm)\n",zt,zt*1000);

    int sel[8], qty[8];
    int n=cap_select_for_pdn(zt,100.0,500e6,sel,qty,8);
    printf("Selected %d capacitor types:\n",n);
    const cap_lib_entry_t *lib=cap_get_library();
    for(int i=0;i<n;i++) printf("  %d x %s\n",qty[i],lib[sel[i]].name);

    pdn_system_t pdn;
    pdn_system_init_default(&pdn,vcore,imax);
    pdn.vrm=vrm_create(1.0,10.0,0.002,50e-9,100000.0,65.0);
    pdn.pwr_gnd_plane.area_m2=0.01;
    pdn.pwr_gnd_plane.thickness_m=0.0001;

    decap_bank_t banks[8];
    for(int i=0;i<n;i++){
        banks[i].cap_model=lib[sel[i]].model;
        banks[i].quantity=qty[i];
        banks[i].mounting_l_h=0.5e-9;
    }
    pdn.mlcc_banks=banks; pdn.n_mlcc_banks=n;

    decap_bank_t bulk;
    bulk.cap_model=cap_create(330e-6,0.012,3.0e-9,6.3,"AlPoly","SMD");
    bulk.quantity=2; bulk.mounting_l_h=2.0e-9;
    pdn.bulk_caps=&bulk; pdn.n_bulk_caps=1;

    freq_sweep_t sw={100.0,1e9,100,1};
    freq_point_t results[100];
    pdn_impedance_sweep(&pdn,&sw,results);

    double max_z=pdn_find_max_impedance(results,100);
    double pf=0;
    pdn_find_peak(results,100,&pf);
    int pass=pdn_verify_against_target(results,100,zt);

    printf("\n=== Results ===\n");
    printf("Max |Zpdn|=%.4f Ohm at %.2e Hz\n",max_z,pf);
    printf("Target=%.4f Ohm\n",zt);
    printf("Status: %s\n",pass?"PASS":"FAIL");
    printf("Total caps: %d, Total C: %.1f uF, Eff ESL: %.2f nH\n",
           pdn_count_total_caps(&pdn),pdn_total_capacitance(&pdn)*1e6,
           pdn_effective_esl(&pdn)*1e9);

    printf("\nKey frequency points:\n");
    printf("%-12s %-12s\n","Freq(Hz)","|Z|(Ohm)");
    for(int i=0;i<100;i+=10)
        printf("%-12.2e %-12.4f\n",results[i].freq,results[i].mag_z);
    return pass?0:1;
}

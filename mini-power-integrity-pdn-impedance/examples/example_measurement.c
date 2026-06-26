/** @example example_measurement.c
 * @brief PDN Impedance Measurement Example
 * Demonstrates 2-port shunt-through VNA measurement and analysis.
 */
#include <stdio.h>
#include <math.h>
#include "../include/pdn_types.h"
#include "../include/pdn_measurement.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_target.h"

int main(void) {
    printf("=== PDN Measurement Example ===\n");
    printf("2-Port Shunt-Through Method\n\n");

    double zt=0.05;
    printf("%-12s %-12s %-12s %-12s\n","Freq(Hz)","|S21|","|Z|(Ohm)","Check");
    double freqs[]={1e3,1e4,1e5,1e6,1e7,1e8,5e8,1e9};

    for(int i=0;i<8;i++){
        double f=freqs[i];
        complex_z_t z_at_f=cz_make(0.1,2.0*M_PI*f*1.0e-9);
        sparams_point_t sp=measure_impedance_simulated(z_at_f,f,50.0);
        complex_z_t zm=z_from_s21_shunt(sp.s21,50.0);
        double zmag=cz_mag(zm);
        printf("%-12.2e %-12.6f %-12.4f %s\n",
               f,cabs(sp.s21),zmag,zmag<zt?"OK":"FAIL");
    }

    printf("\nPort extension de-embedding:\n");
    sparams_point_t sp;
    sp.freq_hz=1e9; sp.s11=0.1+0.0*I;
    sp.s21=0.01+0.0*I; sp.s12=0.01+0.0*I; sp.s22=0.1+0.0*I;
    printf("Before: |S21|=%.6f\n",cabs(sp.s21));
    deembed_port_extension(&sp,100.0,50.0);
    printf("After (100ps): |S21|=%.6f\n",cabs(sp.s21));

    double err=kelvin_connection_error(0.01,0.1);
    printf("\nKelvin error (10mOhm lead, 100mOhm DUT): %.1f%%\n",err*100);

    double dr=measurement_dynamic_range(50.0,-120.0,-10.0);
    printf("Dynamic range: %.0f dB, min Z: %.0f uOhm\n",
           dr,50.0*pow(10,-dr/20)*1e6);
    return 0;
}

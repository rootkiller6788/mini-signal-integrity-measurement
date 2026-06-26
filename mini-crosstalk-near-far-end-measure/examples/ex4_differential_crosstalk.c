/*
 * ex4_differential_crosstalk.c - Differential Crosstalk with Mixed-Mode S-Params
 *
 * L8 advanced example: Mixed-mode S-parameter analysis for differential
 * pair crosstalk, including mode conversion.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#include "crosstalk_defs.h"
#include "coupled_tline.h"
#include "s_parameter_utils.h"

int main(void)
{
    pul_parameters_t pul;
    s4p_matrix_t s4p;
    double complex mixed_mode[16];
    double diff_next_db, diff_fext_db;

    printf("=== Example 4: Differential Crosstalk Analysis ===\n\n");

    /* Differential pair: tighter coupling within pair */
    pul.L.l_self  = 280e-9;
    pul.L.l_mutual = 100e-9;   /* stronger coupling in diff pair */
    pul.C.c_self  = 110e-12;
    pul.C.c_mutual = 40e-12;
    pul.length = 0.05;  /* 5 cm */
    pul.Rdc = 0.0;
    pul.Gdc = 0.0;

    printf("Differential pair PUL parameters:\n");
    printf("  L_self: %.1f nH/m, L_mutual: %.1f nH/m\n",
           pul.L.l_self * 1e9, pul.L.l_mutual * 1e9);
    printf("  C_self: %.1f pF/m, C_mutual: %.1f pF/m\n",
           pul.C.c_self * 1e12, pul.C.c_mutual * 1e12);

    /* Simulate the 4-port single-ended S-parameters */
    simulate_coupled_line_s4p(&pul, 5e9, 50.0, &s4p);

    printf("\nSingle-ended NEXT: %.2f dB\n",
           20.0 * log10(cabs(s4p.s31)));
    printf("Single-ended FEXT: %.2f dB\n",
           20.0 * log10(cabs(s4p.s41)));

    /* Convert to mixed-mode */
    single_ended_to_mixed_mode(&s4p, mixed_mode);
    compute_differential_crosstalk(mixed_mode, &diff_next_db, &diff_fext_db);

    printf("\nMixed-mode differential crosstalk:\n");
    printf("  Diff NEXT: %.2f dB\n", diff_next_db);
    printf("  Diff FEXT: %.2f dB\n", diff_fext_db);

    /* Check passivity */
    printf("\nQuality checks:\n");
    printf("  Passive: %s\n",
           check_passivity(&s4p, 0.01) ? "YES" : "NO");
    printf("  Reciprocal: %s\n",
           check_reciprocity(&s4p, 1e-6) ? "YES" : "NO");

    printf("\n=== End of Example 4 ===\n");
    return 0;
}

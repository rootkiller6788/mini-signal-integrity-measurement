/*
 * ex2_pcie_budget.c - PCI Express Crosstalk Budget Analysis
 *
 * L7 application: Allocates crosstalk budget for a PCIe 5.0 link
 * with multiple aggressor channels.
 *
 * Build: gcc -I../include ex2_pcie_budget.c ../src/crosstalk_measure.c -lm
 *            -o ex2_pcie_budget
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#include "crosstalk_defs.h"
#include "crosstalk_measure.h"

int main(void)
{
    crosstalk_budget_t budget;
    double next_limit, fext_limit;
    int gen, ret;

    printf("=== Example 2: PCI Express Crosstalk Budget ===\n\n");

    for (gen = 1; gen <= 6; gen++) {
        next_limit = get_pcie_crosstalk_limit(gen, CROSS_NEAR_END);
        fext_limit = get_pcie_crosstalk_limit(gen, CROSS_FAR_END);

        printf("PCIe Gen %d (%.1f GT/s):\n",
               gen, (gen <= 2) ? 2.5 * (1 << (gen-1))
                               : 8.0 * (1 << (gen-3)));
        printf("  NEXT limit: %.0f dB\n", next_limit);
        printf("  FEXT limit: %.0f dB\n", fext_limit);

        /* Create a budget with 70% allocation to NEXT, 30% to FEXT */
        init_crosstalk_budget(next_limit, 0.7, &budget);

        /* Simulate allocating crosstalk from 3 aggressors */
        printf("  Aggressor contributions:\n");
        {
            double agg_next[] = {next_limit - 6.0, next_limit - 8.0, next_limit - 10.0};
            double agg_fext[] = {fext_limit - 6.0, fext_limit - 8.0, fext_limit - 10.0};
            int i;
            for (i = 0; i < 3; i++) {
                ret = allocate_crosstalk(&budget, agg_next[i], agg_fext[i]);
                printf("    Aggressor %d: NEXT %.0f dB, FEXT %.0f dB -> %s\n",
                       i+1, agg_next[i], agg_fext[i],
                       (ret == 0) ? "OK" : "EXCEEDED");
            }
        }

        printf("  Remaining margin: NEXT %.1f dB, FEXT %.1f dB\n",
               budget.margin_next_db, budget.margin_fext_db);
        printf("  Status: %s\n\n",
               budget.budget_exceeded ? "BUDGET EXCEEDED" : "WITHIN BUDGET");
    }

    printf("=== End of Example 2 ===\n");
    return 0;
}

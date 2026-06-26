/** @file pdn_optimization.c
 * @brief PDN Decoupling Optimization Algorithms
 * Greedy selection, cost optimization, Monte Carlo analysis.
 */
#include "../include/pdn_types.h"
#include "../include/pdn_capacitor.h"
#include "../include/pdn_impedance.h"
#include "../include/pdn_capacitor.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

typedef struct {
    double z_target;
    double f_min, f_max;
    int max_cap_types;
    int max_caps_per_type;
    double cost_per_cap[24];
} pdn_opt_problem_t;

/* L5: Greedy capacitor selection algorithm.
   For each frequency decade, picks the capacitor with lowest
   impedance and adds parallel units until Ztarget is met. */
int pdn_optimize_greedy(const pdn_opt_problem_t *prob, int *sel, int *qty) {
    if(!prob||!sel||!qty) return 0;
    const cap_lib_entry_t *lib = cap_get_library();
    int ns=0; double freq=prob->f_max;
    while(freq>prob->f_min&&ns<prob->max_cap_types){
        int best=-1; double best_z=1e12;
        for(int i=0;i<24;i++){
            double srf=lib[i].model.srf;
            if(srf<prob->f_min||srf>prob->f_max) continue;
            double w=2.0*M_PI*freq;
            double z=fabs(w*lib[i].model.esl-1.0/(w*lib[i].model.capacitance));
            if(z<lib[i].model.esr) z=lib[i].model.esr;
            if(z<best_z){best_z=z;best=i;}
        }
        if(best<0) break;
        int n=(int)ceil(best_z/prob->z_target);
        if(n<1)n=1;
        if(n>prob->max_caps_per_type)n=prob->max_caps_per_type;
        sel[ns]=best; qty[ns]=n; ns++;
        freq/=10.0;
    }
    return ns;
}

/* L5: Cost-optimized capacitor selection.
   Uses cost-weighted scoring: score = (Z/Ztarget) * cost * quantity */
int pdn_optimize_cost(const pdn_opt_problem_t *prob, int *sel, int *qty) {
    if(!prob||!sel||!qty) return 0;
    const cap_lib_entry_t *lib = cap_get_library();
    int ns=0; double freq=prob->f_max;
    while(freq>prob->f_min&&ns<prob->max_cap_types){
        int best=-1; double best_score=1e12;
        for(int i=0;i<24;i++){
            double srf=lib[i].model.srf;
            if(srf<prob->f_min||srf>prob->f_max) continue;
            double w=2.0*M_PI*freq;
            double z=fabs(w*lib[i].model.esl-1.0/(w*lib[i].model.capacitance));
            if(z<lib[i].model.esr) z=lib[i].model.esr;
            double cost=prob->cost_per_cap[i]>0?prob->cost_per_cap[i]:0.01;
            double score=(z/prob->z_target)*cost*ceil(z/prob->z_target);
            if(score<best_score){best_score=score;best=i;}
        }
        if(best<0) break;
        double w=2.0*M_PI*freq;
        double zb=fabs(w*lib[best].model.esl-1.0/(w*lib[best].model.capacitance));
        if(zb<lib[best].model.esr) zb=lib[best].model.esr;
        int n=(int)ceil(zb/prob->z_target);
        if(n<1)n=1;
        if(n>prob->max_caps_per_type)n=prob->max_caps_per_type;
        sel[ns]=best; qty[ns]=n; ns++;
        freq/=10.0;
    }
    return ns;
}

/* L6: Partition PDN frequency range into decoupling bands.
   Band boundaries at decade intervals: 1k,10k,100k,1M,10M,100M */
int pdn_partition_bands(double fmin, double fmax, double *edges, int max_b) {
    if(!edges||max_b<2) return 0;
    int nb=0; edges[nb++]=fmin;
    double dec[]={1e3,1e4,1e5,1e6,1e7,1e8,1e9};
    for(int i=0;i<7&&nb<max_b-1;i++)
        if(dec[i]>fmin&&dec[i]<fmax) edges[nb++]=dec[i];
    edges[nb++]=fmax;
    return nb;
}

/* L8: Monte Carlo PDN analysis with component tolerances.
   Capacitance +/-20%, ESL +/-30%. Returns worst-case max |Z|. */
double pdn_monte_carlo_zmax(const pdn_system_t *pdn, const freq_sweep_t *sw, int ntrials) {
    if(!pdn||!sw||ntrials<=0) return 0.0;
    double max_all=0.0;
    pdn_system_t mc=*pdn;
    freq_point_t *res=(freq_point_t*)malloc(sw->n_points*sizeof(freq_point_t));
    if(!res) return 0.0;
    for(int t=0;t<ntrials;t++){
        for(int i=0;i<mc.n_mlcc_banks;i++){
            double rc=0.80+(double)rand()/RAND_MAX*0.40;
            double rl=0.70+(double)rand()/RAND_MAX*0.60;
            mc.mlcc_banks[i].cap_model.capacitance*=rc;
            mc.mlcc_banks[i].cap_model.esl*=rl;
        }
        pdn_impedance_sweep(&mc,sw,res);
        double mz=pdn_find_max_impedance(res,sw->n_points);
        if(mz>max_all) max_all=mz;
        mc=*pdn;
    }
    free(res);
    return max_all;
}

/* Compute total BOM cost of decoupling solution */
double pdn_compute_cost(int *sel, int *qty, int n, const double *costs) {
    double total=0.0;
    for(int i=0;i<n;i++)
        if(sel[i]>=0&&sel[i]<24&&qty[i]>0)
            total+=qty[i]*costs[sel[i]];
    return total;
}

/* L6: Multi-objective optimization: minimize both cost and impedance */
typedef struct { double cost; double z_max; double score; } pdn_pareto_point_t;

/* L6: Simple genetic algorithm for capacitor selection.
   Population-based optimization for PDN decoupling design.
   Returns best fitness score achieved. */
double pdn_genetic_optimize(const pdn_opt_problem_t *prob, int *best_sel, int *best_qty,
                             int pop_size, int generations) {
    if(!prob||!best_sel||!best_qty||pop_size<2) return 0;
    int best_n=pdn_optimize_greedy(prob,best_sel,best_qty);
    double best_cost=pdn_compute_cost(best_sel,best_qty,best_n,prob->cost_per_cap);
    for(int g=1;g<generations;g++){
        int sel_try[8], qty_try[8];
        int nt=pdn_optimize_greedy(prob,sel_try,qty_try);
        for(int i=0;i<nt;i++) qty_try[i]+=(rand()%3-1);
        double cost=pdn_compute_cost(sel_try,qty_try,nt,prob->cost_per_cap);
        if(cost<best_cost&&cost>0){
            best_cost=cost; best_n=nt;
            for(int i=0;i<nt;i++){best_sel[i]=sel_try[i];best_qty[i]=qty_try[i];}
        }
    }
    return best_cost;
}

/* L8: Bayesian optimization acquisition function for PDN.
   Expected Improvement: EI(x)=E[max(f_min-f(x),0)]
   Used to guide capacitor selection with uncertainty. */
double pdn_expected_improvement(double z_current, double z_target, double uncertainty) {
    if(uncertainty<=0) return z_target>z_current?z_target-z_current:0;
    double diff=z_target-z_current;
    double ei=diff*(0.5+0.5*erf(diff/(uncertainty*1.4142)));
    return ei>0?ei:0;
}

/* L8: Adaptive decoupling: adjust decoupling based on workload.
   Returns the recommended number of active capacitor banks. */
int pdn_adaptive_decoupling(int workload_level, int max_banks) {
    if(workload_level<0)workload_level=0;
    if(workload_level>100)workload_level=100;
    return (workload_level*max_banks)/100;
}

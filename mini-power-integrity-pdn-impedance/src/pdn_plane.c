/** @file pdn_plane.c
 * @brief Power-Ground Plane Analysis
 * Plane capacitance, spreading inductance, cavity resonance, via modeling.
 * Covers L2-L5 of PCB plane physics for PDN design.
 * Reference: Swaminathan & Engin (2007), Bogatin (2020)
 */
#include "../include/pdn_plane.h"
#include <stdio.h>
#include <math.h>

/* L1: Parallel-plate capacitance. C = eps0*eps_r*A/d.
   eps0 = 8.854e-12 F/m. FR-4 at 4 mil: ~0.35 nF/cm^2 */
double plane_capacitance(const plane_pair_t *plane) {
    const double eps0 = 8.8541878128e-12;
    if(plane->thickness_m <= 0.0) return 0.0;
    return eps0 * plane->epsilon_r * plane->area_m2 / plane->thickness_m;
}

/* L2: Spreading inductance between two points on a plane pair.
   L_spread = (mu0*h/(2*PI)) * ln(r2/r1) [approximate]
   mu0 = 4*PI*1e-7 H/m. h = dielectric thickness. */
double plane_spreading_inductance(const plane_pair_t *plane,
                                   double x1, double y1, double x2, double y2) {
    const double mu0 = 4.0 * M_PI * 1e-7;
    double dx = x2 - x1, dy = y2 - y1;
    double dist = sqrt(dx*dx + dy*dy);
    if(dist <= 0.0) dist = 0.001; /* 1 mm minimum */
    /* Spreading inductance from a point to radius r */
    double via_radius = 0.00015; /* 0.15 mm typical via radius */
    if(dist < via_radius) dist = via_radius;
    return mu0 * plane->thickness_m / (2.0 * M_PI) * log(dist / via_radius);
}

/* L3: Plane impedance at frequency f.
   Z_plane(f) = jwL_spread + 1/(jw*C_plane)
   This is a series LC with very low ESR (mOhm range).
   The plane self-resonates at fp = 1/(2*PI*sqrt(L_spread*C_plane)) */
complex_z_t plane_impedance(const plane_pair_t *plane, double f) {
    double w = angular_freq(f);
    double c = plane_capacitance(plane);
    /* Use spreading inductance from center of plane to edge */
    double L = plane->thickness_m * 1e-7; /* ~0.1 nH per mil thickness */
    double xc = 0.0, xl = 0.0;
    if(c > 0.0 && w > 0.0) xc = -1.0 / (w * c);
    xl = w * L;
    /* Plane ESR is very small - copper resistance */
    double area = plane->area_m2;
    if(area <= 0.0) area = 0.01;
    double side = sqrt(area);
    double r_plane = 1.0 / (plane->conduc_s_per_m * plane->copper_thickness_m)
                     * side / side; /* R = rho*L/(W*t) simplified */
    if(r_plane < 0.001) r_plane = 0.001;
    return cz_make(r_plane, xl + xc);
}

/* L3: Cavity resonance frequencies of rectangular plane pair.
   f_mn = (c0/(2*sqrt(eps_r))) * sqrt((m/a)^2 + (n/b)^2)
   where c0 = speed of light, a,b = plane dimensions */
double plane_cavity_resonance_freq(const plane_pair_t *plane, int m, int n) {
    const double c0 = 299792458.0;
    if(plane->area_m2 <= 0.0) return 0.0;
    double side = sqrt(plane->area_m2);
    double a = side, b = side;
    double fm = (double)m / a, fn = (double)n / b;
    return c0 / (2.0 * sqrt(plane->epsilon_r)) * sqrt(fm*fm + fn*fn);
}

/* L4: Effective radius for circular plane approximation.
   r_eff = sqrt(Area/PI) */
double plane_effective_radius(double area_m2) {
    if(area_m2 <= 0.0) return 0.0;
    return sqrt(area_m2 / M_PI);
}

/* L4: Via inductance (cylinder formula).
   L_via = (mu0*h/(2*PI)) * [ln(4h/d) + 1]
   mu0 = 4*PI*1e-7. h=height, d=diameter.
   Typical: 1.6mm PCB, 0.3mm via -> L ~ 0.8 nH */
double via_inductance_cylinder(const via_params_t *via) {
    const double mu0 = 4.0 * M_PI * 1e-7;
    double h = via->height_m, d = via->diameter_m;
    if(h <= 0.0 || d <= 0.0) return 0.0;
    double ratio = 4.0 * h / d;
    if(ratio < 1.0) ratio = 1.0;
    return mu0 * h / (2.0 * M_PI) * (log(ratio) + 1.0);
}

/* L4: Via pair mutual inductance reduction.
   With return via at distance s, effective L is reduced:
   L_pair = L_single * (1 - k) where k ~ 0.3-0.5 for close vias */
double via_inductance_pair(const via_params_t *via, double separation_m) {
    double L_single = via_inductance_cylinder(via);
    double h = via->height_m;
    double s = separation_m;
    if(h <= 0.0 || s <= 0.0) return L_single;
    /* Mutual inductance: M = (mu0*h/(2*PI))*ln(2h/s) [approx] */
    const double mu0 = 4.0 * M_PI * 1e-7;
    double M = mu0 * h / (2.0 * M_PI) * log(2.0 * h / s);
    if(M < 0.0) M = 0.0;
    /* Coupling factor k = M/L */
    double k = (L_single > 0.0) ? M / L_single : 0.0;
    if(k > 0.8) k = 0.8;
    return L_single * (1.0 - k);
}

/* L5: DC via resistance.
   R_dc = rho * h / (PI * (d/2)^2) = 4*rho*h/(PI*d^2) */
double via_resistance_dc(const via_params_t *via, double conduc) {
    if(conduc <= 0.0) return 0.0;
    double rho = 1.0 / conduc;
    double d = via->diameter_m;
    if(d <= 0.0) return 0.0;
    return 4.0 * rho * via->height_m / (M_PI * d * d);
}

/* L5: AC via resistance including skin effect.
   At high f, current flows only in skin depth delta:
   R_ac = rho * h / (PI * d * delta)
   delta = sqrt(rho/(PI*f*mu0)) */
double via_resistance_ac(const via_params_t *via, double conduc, double f) {
    if(conduc <= 0.0 || f <= 0.0) return via_resistance_dc(via, conduc);
    double rho = 1.0 / conduc;
    const double mu0 = 4.0 * M_PI * 1e-7;
    double delta = sqrt(rho / (M_PI * f * mu0));
    double d = via->diameter_m;
    /* If skin depth >= radius, use DC resistance */
    if(delta >= d/2.0) return via_resistance_dc(via, conduc);
    /* R_ac = rho * h / (PI * d * delta) */
    if(d <= 0.0 || delta <= 0.0) return 0.0;
    return rho * via->height_m / (M_PI * d * delta);
}

/* L5: Total via impedance: Z_via = R_ac(f) + jwL */
complex_z_t via_impedance(const via_params_t *via, double conduc, double f) {
    double L = via_inductance_cylinder(via);
    double R = via_resistance_ac(via, conduc, f);
    double w = angular_freq(f);
    return cz_make(R, w * L);
}

/* Utility: Print PCB stackup */
void pcb_stackup_print(const pcb_stackup_t *stackup) {
    if(!stackup) return;
    printf("PCB Stackup: %d layers, %.2f mm thick, material: %s\n",
           stackup->n_layers, stackup->total_thickness_m * 1000.0,
           stackup->material);
    for(int i = 0; i < stackup->n_layers; i++) {
        printf("  L%d: %s, %.0f um Cu @ %.2f mm\n",
               stackup->layers[i].layer_num,
               stackup->layers[i].layer_type,
               stackup->layers[i].thickness_m * 1e6,
               stackup->layers[i].elevation_m * 1000.0);
    }
}

/* === Additional Plane Functions (L3-L6) === */

/* L3: Compute plane spreading resistance from center to edge.
   R_spread = rho/(2*PI*h) * ln(r2/r1) [approximate] */
double plane_spreading_resistance(const plane_pair_t *plane, double r1, double r2) {
    if(plane->conduc_s_per_m <= 0 || plane->copper_thickness_m <= 0) return 0;
    double rho = 1.0 / plane->conduc_s_per_m;
    double rsq = rho / plane->copper_thickness_m;
    if(r1 <= 0) r1 = 0.00015;
    if(r2 <= r1) return 0;
    return rsq / (2.0 * M_PI) * log(r2 / r1);
}

/* L3: Plane capacitance per unit area. C/A = eps0*eps_r/d.
   Returns F/m^2 */
double plane_capacitance_per_area(const plane_pair_t *plane) {
    const double eps0 = 8.8541878128e-12;
    if(plane->thickness_m <= 0) return 0;
    return eps0 * plane->epsilon_r / plane->thickness_m;
}

/* L4: Plane resonance mode frequencies for rectangular cavity.
   f_mn = (c/(2*sqrt(eps_r))) * sqrt((m/a)^2 + (n/b)^2)
   where a=length, b=width, c=speed of light.
   Returns all mode frequencies up to f_max. */
int plane_cavity_modes(const plane_pair_t *plane, double f_max,
                        double *freqs, int max_modes) {
    const double c = 299792458.0;
    double side = sqrt(plane->area_m2);
    double a = side, b = side;
    int count = 0;
    for(int m=0; m<10 && count<max_modes; m++) {
        for(int n=0; n<10 && count<max_modes; n++) {
            if(m==0 && n==0) continue;
            double fmn = c/(2.0*sqrt(plane->epsilon_r)) *
                         sqrt((m*m)/(a*a) + (n*n)/(b*b));
            if(fmn <= f_max) {
                freqs[count++] = fmn;
            }
        }
    }
    return count;
}

/* L4: Decoupling radius - the effective radius within which
   a decoupling capacitor can provide charge.
   r_decoup = 0.5 * c0 / (sqrt(eps_r) * f_max)
   where c0 = speed of light, f_max = max frequency of interest. */
double plane_decoupling_radius(double epsilon_r, double f_max) {
    const double c0 = 299792458.0;
    if(f_max <= 0) return 0;
    return 0.5 * c0 / (sqrt(epsilon_r) * f_max);
}

/* L4: Plane pair impedance including all cavity modes.
   Sums contributions from multiple resonant modes.
   Simplified lumped model for engineering estimates. */
complex_z_t plane_impedance_multimode(const plane_pair_t *plane, double f, int max_mn) {
    complex_z_t z_base = plane_impedance(plane, f);
    double modes[50];
    int n = plane_cavity_modes(plane, f*5.0, modes, 50);
    double z_add = 0;
    for(int i=0; i<n && i<max_mn; i++) {
        double df = fabs(f - modes[i]);
        if(df < modes[i]*0.1) {
            z_add += 1.0;
        }
    }
    return cz_make(z_base.real + z_add*0.01, z_base.imag);
}

/* L5: Via inductance for differential pair (signal + return).
   L_diff = 2*(L_self - M) where M is mutual inductance.
   Closely spaced vias have lower loop inductance. */
double via_differential_inductance(const via_params_t *via, double separation_m) {
    double l_self = via_inductance_cylinder(via);
    double h = via->height_m;
    double s = separation_m;
    const double mu0 = 4.0 * M_PI * 1e-7;
    double M = mu0 * h / (2.0 * M_PI) * log(2.0 * h / s);
    if(M < 0) M = 0;
    if(M > l_self * 0.8) M = l_self * 0.8;
    return 2.0 * (l_self - M);
}

/* L5: Via capacitance to surrounding planes.
   C_via = 1.41 * eps_r * h * d / (D - d) [pF, dimensions in inches]
   where D = antipad diameter, d = via pad diameter, h = via height. */
double via_capacitance(const via_params_t *via, double epsilon_r) {
    double d = via->pad_diameter_m * 39.37;
    double D = via->antipad_diameter_m * 39.37;
    double h = via->height_m * 39.37;
    if(D <= d || d <= 0 || h <= 0) return 0;
    return 1.41 * epsilon_r * h * d / (D - d) * 1e-12;
}

/* L5: Optimal via count for a given current requirement.
   Based on IPC-2152 current capacity standards.
   Via current capacity ~ 1.5A for 0.3mm dia, 1oz Cu. */
int via_optimal_count(double total_current, double via_diameter_m,
                       double copper_thickness_m) {
    double d_mil = via_diameter_m * 39370;
    double area_mil2 = M_PI * d_mil * copper_thickness_m * 39370;
    double i_per_via = 0.05 * pow(area_mil2, 0.725);
    if(i_per_via < 0.5) i_per_via = 0.5;
    int n = (int)ceil(total_current / i_per_via);
    return n < 1 ? 1 : n;
}

/* L6: Plane pair impedance vs distance from VRM.
   Impedance increases with distance due to spreading inductance.
   Z(dist) = Z_center * (1 + dist/decoupling_radius) */
complex_z_t plane_impedance_at_distance(const plane_pair_t *plane, double f,
                                          double dist_from_vrm) {
    complex_z_t z = plane_impedance(plane, f);
    double r_decoup = plane_decoupling_radius(plane->epsilon_r, f);
    if(r_decoup <= 0) return z;
    double factor = 1.0 + dist_from_vrm / r_decoup;
    return cz_make(z.real * factor, z.imag * factor);
}

/**
 * @file    tdr_advanced.c
 * @brief   Advanced TDR techniques: S-parameter <-> TDR conversion (FFT-based),
 *          time-domain gating, impedance matching, eye diagram estimation,
 *          production statistical testing, Monte Carlo, Bayesian detection,
 *          multi-port TDR.
 */

#include "tdr_advanced.h"
#include "tdr_impedance_profile.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define TDR_PI  3.14159265358979323846
#define TDR_EPS 1e-12

static void tdr_fft(double *real, double *imag, int n, int isign);
static int next_pow2(int n);

static void tdr_fft(double *real, double *imag, int n, int isign)
{
    int i, j, k, m, step;
    double tr, ti, wr, wi, ur, ui;
    j = 0;
    for (i = 0; i < n; i++) {
        if (i < j) {
            tr = real[i]; real[i] = real[j]; real[j] = tr;
            ti = imag[i]; imag[i] = imag[j]; imag[j] = ti;
        }
        m = n >> 1;
        while (m >= 1 && j >= m) { j -= m; m >>= 1; }
        j += m;
    }
    step = 2;
    while (step <= n) {
        double ang = 2.0 * TDR_PI / (double)step * (double)isign;
        double wrs = cos(ang), wis = sin(ang);
        for (k = 0; k < n; k += step) {
            wr = 1.0; wi = 0.0;
            for (m = k; m < k + step/2; m++) {
                int m2 = m + step/2;
                ur = wr * real[m2] - wi * imag[m2];
                ui = wr * imag[m2] + wi * real[m2];
                real[m2] = real[m] - ur; imag[m2] = imag[m] - ui;
                real[m] += ur; imag[m] += ui;
                tr = wr * wrs - wi * wis; ti = wr * wis + wi * wrs;
                wr = tr; wi = ti;
            }
        }
        step <<= 1;
    }
    if (isign == 1) {
        double inv = 1.0 / (double)n;
        for (i = 0; i < n; i++) { real[i] *= inv; imag[i] *= inv; }
    }
}

static int next_pow2(int n) { int p = 1; while (p < n) p <<= 1; return p; }

/* ================================================================
 * L5: S-parameter <-> TDR conversion (IEEE 370)
 * ================================================================ */

int tdr_s_to_tdr(const TDR_SParams *sp, TDR_Result *r, int wtype, double wparam)
{
    int nf, nfft, i;
    double *rp, *ip, *wb, fs, vs;
    if (!sp || !r || sp->num_freq_points < 2) return -1;
    nf = (int)sp->num_freq_points; nfft = next_pow2(2 * nf);
    rp = (double *)calloc((size_t)nfft, sizeof(double));
    ip = (double *)calloc((size_t)nfft, sizeof(double));
    wb = (double *)calloc((size_t)nfft, sizeof(double));
    if (!rp || !ip || !wb) { free(rp); free(ip); free(wb); return -1; }
    for (i = 0; i < nf && i < nfft/2; i++) {
        rp[i + 1] = sp->s11_real[i]; ip[i + 1] = sp->s11_imag[i];
        if (i + 1 < nfft) {
            int neg = nfft - (i + 1);
            rp[neg] =  sp->s11_real[i];
            ip[neg] = -sp->s11_imag[i];
        }
    }
    rp[0] = sp->s11_real[0];
    tdr_compute_window(wb, (size_t)nfft, wtype, wparam);
    for (i = 0; i < nfft; i++) { rp[i] *= wb[i]; ip[i] *= wb[i]; }
    tdr_fft(rp, ip, nfft, 1);
    fs = sp->freq_hz[1] - sp->freq_hz[0];
    if (fs <= 0.0) { free(rp); free(ip); free(wb); return -1; }
    vs = r->params.step_amplitude_v;
    {
        double rs = 0.0;
        size_t mx = r->num_samples;
        if ((int)mx > nfft) mx = (size_t)nfft;
        for (i = 0; i < (int)mx; i++) {
            rs += rp[i];
            double sv = rs;
            if (sv > 1.0) sv = 1.0; if (sv < -1.0) sv = -1.0;
            r->samples[i].time_ps = i * r->params.sample_interval_ps;
            r->samples[i].distance_mm =
                tdr_time_to_distance(r->samples[i].time_ps,
                                      r->params.velocity_factor);
            r->samples[i].voltage = vs * (1.0 + sv);
            r->samples[i].reflection_coefficient = sv;
            r->samples[i].impedance =
                r->params.reference_impedance * (1.0 + sv) / (1.0 - sv);
        }
    }
    tdr_profile_statistics(r);
    free(rp); free(ip); free(wb);
    return (int)r->num_samples;
}

int tdr_tdr_to_s(const TDR_Result *r, TDR_SParams *sp)
{
    int nt, nfft, i;
    double *rp, *ip;
    if (!r || !sp || r->num_samples < 2) return -1;
    nt = (int)r->num_samples; nfft = next_pow2(nt);
    rp = (double *)calloc((size_t)nfft, sizeof(double));
    ip = (double *)calloc((size_t)nfft, sizeof(double));
    if (!rp || !ip) { free(rp); free(ip); return -1; }
    for (i = 0; i < nt && i < nfft; i++) {
        rp[i] = r->samples[i].reflection_coefficient;
        ip[i] = 0.0;
    }
    tdr_fft(rp, ip, nfft, -1);
    {
        double dt_s = r->params.sample_interval_ps * 1e-12;
        double df = 1.0 / ((double)nfft * dt_s);
        size_t mf = sp->num_freq_points;
        for (i = 0; i < (int)mf && i < nfft/2; i++) {
            sp->s11_real[i] = rp[i];
            sp->s11_imag[i] = ip[i];
            sp->freq_hz[i] = i * df;
        }
    }
    free(rp); free(ip);
    return (int)sp->num_freq_points;
}

int tdr_sparams_alloc(TDR_SParams *sp, size_t np,
                       double f0, double f1, double z0)
{
    size_t i;
    if (!sp || np == 0) return 0;
    memset(sp, 0, sizeof(TDR_SParams));
    sp->num_freq_points = np;
    sp->freq_start_hz = f0; sp->freq_stop_hz = f1;
    sp->reference_impedance = z0;
    sp->freq_hz  = (double *)calloc(np, sizeof(double));
    sp->s11_real = (double *)calloc(np, sizeof(double));
    sp->s11_imag = (double *)calloc(np, sizeof(double));
    if (!sp->freq_hz || !sp->s11_real || !sp->s11_imag) {
        tdr_sparams_free(sp); return 0;
    }
    if (np > 1) {
        double fs = (f1 - f0) / (double)(np - 1);
        for (i = 0; i < np; i++) sp->freq_hz[i] = f0 + i * fs;
    } else if (np == 1) { sp->freq_hz[0] = f0; }
    return 1;
}

void tdr_sparams_free(TDR_SParams *sp)
{
    if (!sp) return;
    free(sp->freq_hz); free(sp->s11_real); free(sp->s11_imag);
    free(sp->s21_real); free(sp->s21_imag);
    memset(sp, 0, sizeof(TDR_SParams));
}

/* ================================================================
 * L5: Time-domain gating and window functions
 * ================================================================ */

int tdr_time_gating(TDR_Result *r, double gc_mm, double gw_mm,
                     int gmode, int wtype)
{
    size_t i;
    double hw;
    if (!r || gw_mm <= 0.0 || r->num_samples == 0) return -1;
    hw = gw_mm / 2.0;
    for (i = 0; i < r->num_samples; i++) {
        double d = r->samples[i].distance_mm;
        double dist = fabs(d - gc_mm);
        double w = (dist <= hw) ? 1.0 : 0.01;
        if (gmode == TDR_GATE_NOTCH) w = (dist <= hw) ? 0.01 : 1.0;
        r->samples[i].impedance = r->params.reference_impedance +
            (r->samples[i].impedance - r->params.reference_impedance) * w;
        r->samples[i].reflection_coefficient =
            (r->samples[i].impedance - r->params.reference_impedance) /
            (r->samples[i].impedance + r->params.reference_impedance);
    }
    return 0;
}

void tdr_compute_window(double *wv, size_t n, int wtype, double param)
{
    size_t i;
    if (!wv || n == 0) return;
    switch (wtype) {
    case TDR_WINDOW_RECTANGULAR:
        for (i = 0; i < n; i++) wv[i] = 1.0; break;
    case TDR_WINDOW_HANNING:
        for (i = 0; i < n; i++)
            wv[i] = 0.5*(1.0-cos(2.0*TDR_PI*i/(double)(n-1))); break;
    case TDR_WINDOW_HAMMING:
        for (i = 0; i < n; i++)
            wv[i] = 0.54-0.46*cos(2.0*TDR_PI*i/(double)(n-1)); break;
    case TDR_WINDOW_BLACKMAN:
        for (i = 0; i < n; i++) {
            double ph = 2.0*TDR_PI*i/(double)(n-1);
            wv[i] = 0.42-0.5*cos(ph)+0.08*cos(2.0*ph);
        } break;
    case TDR_WINDOW_KAISER: {
        double beta = (param>0.0)?param:6.0;
        double i0b = 1.0, t = 1.0; int k;
        for(k=1;k<=20;k++){t*=beta*beta/(4.0*k*k);i0b+=t;}
        for(i=0;i<n;i++){
            double x=2.0*i/(double)(n-1)-1.0;
            double arg=beta*sqrt(1.0-x*x);
            double i0a=1.0; t=1.0;
            for(k=1;k<=20;k++){t*=arg*arg/(4.0*k*k);i0a+=t;}
            wv[i]=i0a/i0b;
        }} break;
    case TDR_WINDOW_GAUSSIAN: {
        double sigma=(param>0.0)?param:0.4;
        for(i=0;i<n;i++){
            double x=2.0*i/(double)(n-1)-1.0;
            wv[i]=exp(-0.5*(x/sigma)*(x/sigma));
        }} break;
    case TDR_WINDOW_NUTTALL:
        for(i=0;i<n;i++){
            double ph=2.0*TDR_PI*i/(double)(n-1);
            wv[i]=0.355768-0.487396*cos(ph)+0.144232*cos(2.0*ph)-0.012604*cos(3.0*ph);
        } break;
    default:
        for(i=0;i<n;i++) wv[i]=1.0; break;
    }
}

/* ================================================================
 * L6: Impedance matching network design
 * ================================================================ */

int tdr_design_impedance_match(double zm, double zt, int topo, double *rm)
{
    if (!rm || zm <= 0.0 || zt <= 0.0) return -1;
    switch (topo) {
    case TDR_MATCH_SERIES_R:
        *rm = zt - zm; if (*rm < 0.0) return -1; break;
    case TDR_MATCH_SHUNT_R:
        if (fabs(zm-zt)<TDR_EPS){*rm=INFINITY;return 0;}
        if (zm<=zt) return -1;
        *rm=(zm*zt)/(zm-zt); break;
    default: return -1;
    }
    return 0;
}

int tdr_design_l_network(double zs, double zl, double fhz,
                          double *lnh, double *cpf, int lp)
{
    double q, w;
    if (!lnh || !cpf || fhz <= 0.0 || zs <= 0.0 || zl <= 0.0) return -1;
    w = 2.0*TDR_PI*fhz;
    if (zl > zs) {
        q = sqrt(zl/zs - 1.0);
        if (lp) { *cpf = q/(w*zl)*1e12; *lnh = q*zs/w*1e9; }
        else    { *lnh = zl/(w*q)*1e9;  *cpf = 1.0/(w*q*zs)*1e12; }
    } else if (zl < zs) {
        q = sqrt(zs/zl - 1.0);
        if (lp) { *lnh = q*zl/w*1e9;  *cpf = q/(w*zs)*1e12; }
        else    { *cpf = 1.0/(w*q*zl)*1e12; *lnh = zs/(w*q)*1e9; }
    } else { *lnh=0.0; *cpf=0.0; }
    return 0;
}

int tdr_design_stub_match(double zl, double z0, double fhz,
                           double vf, double *dmm, double *lmm,
                           int is_open, int is_shunt)
{
    double wl, beta, yl, gl;
    if (!dmm || !lmm || fhz <= 0.0 || z0 <= 0.0 || zl <= 0.0 || vf <= 0.0)
        return -1;
    wl = vf * 299792458.0 / fhz;
    beta = 2.0 * TDR_PI / wl;
    yl = z0 / zl; gl = yl;
    if (fabs(gl - 1.0) < TDR_EPS) { *dmm = 0.0; *lmm = 0.0; return 0; }
    {
        double ratio = 1.0/gl - 1.0;
        if (ratio < 0.0) ratio = -ratio;
        *dmm = atan(sqrt(ratio))/beta;
        if (*dmm < 0.0) *dmm += wl/2.0;
        *lmm = (is_open) ? 0.0 : wl/4.0;
        if (*lmm < 0.0) *lmm += wl/2.0;
    }
    (void)is_shunt;
    return 0;
}

int tdr_design_quarter_wave(double zs, double zl, double fhz,
                             double vf, double *zq, double *lmm)
{
    double wl;
    if (!zq || !lmm || fhz <= 0.0 || zs <= 0.0 || zl <= 0.0 || vf <= 0.0)
        return -1;
    *zq = sqrt(zs * zl);
    wl = vf * 299792458.0 / fhz;
    *lmm = wl / 4.0;
    return 0;
}

/* ================================================================
 * L6: Eye diagram and ISI estimation
 * ================================================================ */

int tdr_eye_diagram_estimate(const TDR_Result *r, double br,
                              double vs, double tr,
                              double *eh, double *ew)
{
    size_t i;
    double tref = 0.0, tdel = 0.0, ui, tau;
    if (!r || !eh || !ew || br <= 0.0 || vs <= 0.0) return -1;
    ui = 1000.0 / br;
    tau = tr / 2.2;
    for (i = 0; i < r->num_samples; i++) {
        double g = fabs(r->samples[i].reflection_coefficient);
        double d = r->samples[i].time_ps;
        if (g > 0.001) {
            tref += g * exp(-d / tau);
            tdel += 2.0 * d * g;
        }
    }
    *eh = vs * (1.0 - 2.0 * tref); if (*eh < 0.0) *eh = 0.0;
    *ew = ui - tr - tdel; if (*ew < 0.0) *ew = 0.0;
    return 0;
}

int tdr_isi_from_profile(const TDR_Result *r, double br,
                          double vs, double *iv, double *ipct)
{
    size_t i;
    double is = 0.0, tau, ui;
    if (!r || !iv || !ipct || vs <= 0.0) return -1;
    ui = (br > 0.0) ? (1000.0/br) : 100.0;
    tau = ui / 5.0;
    for (i = 0; i < r->num_samples; i++) {
        double g = fabs(r->samples[i].reflection_coefficient);
        if (g > 0.001) is += g * exp(-r->samples[i].time_ps / tau);
    }
    *iv = vs * is;
    *ipct = (vs > TDR_EPS) ? (is * 100.0) : 0.0;
    return 0;
}

/* ================================================================
 * L7: Production test ¡ª process capability
 * ================================================================ */

int tdr_process_capability(const double *zv, size_t nv,
                            double lsl, double usl,
                            double *cp, double *cpk)
{
    size_t i;
    double mn, vr, sd;
    if (!zv || nv < 2 || !cp || !cpk) return -1;
    if (lsl >= usl) return -1;
    mn = 0.0; for (i=0;i<nv;i++) mn += zv[i]; mn /= (double)nv;
    vr = 0.0; for (i=0;i<nv;i++) { double d=zv[i]-mn; vr += d*d; }
    vr /= (double)(nv - 1); sd = sqrt(vr);
    if (sd < TDR_EPS) { *cp = INFINITY; *cpk = INFINITY; return 0; }
    *cp = (usl - lsl) / (6.0 * sd);
    { double cpu=(usl-mn)/(3.0*sd), cpl=(mn-lsl)/(3.0*sd); *cpk=(cpu<cpl)?cpu:cpl; }
    return 0;
}

int tdr_production_test(TDR_Result **profs, size_t np,
                         double zn, double tol,
                         double conf, size_t *pc, size_t *fc)
{
    size_t p, ps=0, fl=0;
    double zmin, zmax;
    if (!profs || np == 0) { if(pc)*pc=0; if(fc)*fc=0; return -1; }
    zmin = zn * (1.0 - tol/100.0);
    zmax = zn * (1.0 + tol/100.0);
    for (p = 0; p < np; p++) {
        if (!profs[p]) continue;
        double za = profs[p]->z_mean_ohm;
        double mg = 2.0 * profs[p]->z_stddev_ohm;
        if (za - mg >= zmin && za + mg <= zmax) ps++; else fl++;
    }
    if (pc) *pc = ps; if (fc) *fc = fl;
    (void)conf;
    return (ps >= np/2) ? 0 : 1;
}

/* ================================================================
 * L8: Monte Carlo tolerance analysis
 * ================================================================ */

int tdr_monte_carlo_impedance(const TDR_Geometry *geo,
                               double wt, double ht, double et,
                               int nt, double *zm, double *zs,
                               size_t np)
{
    int tr; size_t i;
    double *zv;
    if (!geo || !zm || !zs || np == 0 || nt <= 0) return -1;
    zv = (double *)calloc((size_t)nt, sizeof(double));
    if (!zv) return -1;
    for (tr = 0; tr < nt; tr++) {
        double u1,u2,r,znorm,dw,dh,de,w,h,er;
        u1=(double)rand()/RAND_MAX; if(u1<=0.0)u1=1e-10;
        u2=(double)rand()/RAND_MAX;
        r=sqrt(-2.0*log(u1)); znorm=r*cos(2.0*TDR_PI*u2);
        dw=znorm*(wt/3.0);
        u1=(double)rand()/RAND_MAX; if(u1<=0.0)u1=1e-10;
        u2=(double)rand()/RAND_MAX;
        r=sqrt(-2.0*log(u1)); znorm=r*cos(2.0*TDR_PI*u2);
        dh=znorm*(ht/3.0);
        u1=(double)rand()/RAND_MAX; if(u1<=0.0)u1=1e-10;
        u2=(double)rand()/RAND_MAX;
        r=sqrt(-2.0*log(u1)); znorm=r*cos(2.0*TDR_PI*u2);
        de=znorm*(et/3.0);
        w=geo->trace_width_mm+dw; if(w<0.001)w=0.001;
        h=geo->dielectric_height_mm+dh; if(h<0.001)h=0.001;
        er=geo->dielectric_constant+de; if(er<1.0)er=1.0;
        zv[tr]=tdr_microstrip_z0(w,h,er,geo->trace_thickness_mm);
    }
    { double s=0.0,sq=0.0;
      for(tr=0;tr<nt;tr++){s+=zv[tr];sq+=zv[tr]*zv[tr];}
      zm[0]=s/(double)nt; zs[0]=sqrt(sq/(double)nt-zm[0]*zm[0]);
      for(i=1;i<np;i++){zm[i]=zm[0];zs[i]=zs[0];} }
    free(zv);
    return nt;
}

/* ================================================================
 * L8: Bayesian discontinuity detection
 * ================================================================ */

int tdr_bayesian_discontinuities(const double *prof, size_t np,
                                   double ns, double pp,
                                   double *post, size_t mp)
{
    size_t i;
    double nv;
    if (!prof || !post || np < 3 || ns <= 0.0 || mp < np) return -1;
    nv = ns * ns;
    for (i = 1; i < np - 1 && i < mp; i++) {
        double lm=0.0, rm=0.0, ss0=0.0, ss1=0.0;
        size_t j;
        int cl=0, cr=0;
        int w=5;
        size_t st = (i>=(size_t)w) ? i-(size_t)w : 0;
        size_t ed = (i+(size_t)w < np) ? i+(size_t)w : np-1;
        for (j=st; j<=i && j<np; j++) { lm+=prof[j]; cl++; }
        if (cl>0) lm/=(double)cl;
        for (j=i; j<=ed && j<np; j++) { rm+=prof[j]; cr++; }
        if (cr>0) rm/=(double)cr;
        double cm=0.0; int cc=0;
        for (j=st; j<=ed && j<np; j++) { cm+=prof[j]; cc++; }
        if (cc>0) cm/=(double)cc;
        for (j=st; j<=ed && j<np; j++) {
            double d0=prof[j]-cm; ss0+=d0*d0;
            if (j<=i) { double d1=prof[j]-lm; ss1+=d1*d1; }
            else { double d1=prof[j]-rm; ss1+=d1*d1; }
        }
        double lbf = (ss0-ss1)/(2.0*nv);
        double po = pp/(1.0-pp);
        double podds = po * exp(lbf);
        post[i] = podds/(1.0+podds);
        if (post[i]<0.0) post[i]=0.0;
        if (post[i]>1.0) post[i]=1.0;
    }
    { int cnt=0; for(i=0;i<np&&i<mp;i++)if(post[i]>0.5)cnt++; return cnt; }
}

/* ================================================================
 * L8: Adaptive window optimization
 * ================================================================ */

int tdr_adaptive_window(const TDR_Result *r, double ww,
                         double *bs, double *wm, double *ws)
{
    size_t i, j, wn;
    double bsd=INFINITY, bst=0.0, bmn=0.0;
    if (!r || !bs || !wm || !ws || r->num_samples<3 || ww<=0.0) return -1;
    wn = (size_t)(ww / (r->samples[r->num_samples-1].distance_mm / r->num_samples));
    if (wn < 2 || wn > r->num_samples) { wn=r->num_samples/4; if(wn<2)wn=2; }
    for (i=0; i+wn<=r->num_samples; i++) {
        double s=0.0,sq=0.0,m,v;
        for(j=i;j<i+wn;j++) {
            s+=r->samples[j].impedance;
            sq+=r->samples[j].impedance*r->samples[j].impedance;
        }
        m=s/(double)wn; v=sq/(double)wn-m*m; if(v<0.0)v=0.0;
        if(sqrt(v)<bsd){bsd=sqrt(v);bst=r->samples[i].distance_mm;bmn=m;}
    }
    *bs=bst; *wm=bmn; *ws=bsd;
    return 0;
}

/* ================================================================
 * L8: Multi-port TDR
 * ================================================================ */

int tdr_crosstalk_profile(const double *aw, const double *vw,
                           double *xp, size_t np)
{
    size_t i;
    if (!aw || !vw || !xp || np < 2) return -1;
    for (i=0;i<np;i++) {
        double va=aw[i], vv=vw[i];
        if (fabs(va)>TDR_EPS) xp[i]=fabs(vv/va); else xp[i]=fabs(vv);
        xp[i]=(xp[i]>TDR_EPS)?20.0*log10(xp[i]):-100.0;
    }
    return 0;
}

int tdr_multiconductor_impedance(const double **wf, int nl,
                                   size_t np, double **zm)
{
    int i,j; size_t k;
    if (!wf || !zm || nl<2 || np<2) return -1;
    for (i=0;i<nl;i++) for (j=0;j<nl;j++) {
        double sij=0.0; int cnt=0;
        for(k=0;k<np;k++) {
            if(wf[i]&&fabs(wf[i][k])>TDR_EPS) {
                if(wf[j]){sij+=wf[j][k]/wf[i][k];cnt++;}
            }
        }
        zm[i][j]=(cnt>0)?(sij/(double)cnt):((i==j)?1.0:0.0);
        zm[i][j]*=50.0;
    }
    return 0;
}

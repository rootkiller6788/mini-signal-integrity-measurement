/**
 * jitter_decomposition.h — Jitter Separation & Decomposition (L5-L6)
 *
 * Separates Total Jitter into RJ, DJ, PJ, DDJ, DCD, BUJ components.
 * Methods: tail-fit, spectral, autocorrelation, and hybrid.
 *
 * TJ = DJ + alpha(BER) * RJ   (Dual-Dirac model)
 * DJ = DDJ + PJ + BUJ
 * DDJ = ISI + DCD
 *
 * References: Fibre Channel MJSQ, Agilent App Note 1435,
 *             M.P. Li, "Jitter, Noise, and Signal Integrity at High-Speed" (2008)
 */
#ifndef JITTER_DECOMPOSITION_H
#define JITTER_DECOMPOSITION_H
#include "clock_jitter_types.h"
#include "jitter_measurement.h"

typedef enum {
    DECOMP_TAIL_FIT = 0,
    DECOMP_SPECTRAL = 1,
    DECOMP_AUTOCORR = 2,
    DECOMP_HYBRID = 3
} decomp_method_t;

/* Full jitter decomposition via tail-fit method (MJSQ standard) */
int jitter_decompose_tailfit(const double *tie_s, int n, ber_level_t ber,
                              jitter_decomposition_t *result);

/* Spectral decomposition: separates RJ (white floor) from PJ (tonal peaks) */
int jitter_decompose_spectral(const jitter_spectrum_t *spec, double fs,
                               jitter_decomposition_t *result);

/* Hybrid decomposition: tail-fit for RJ, spectral for PJ, pattern for DDJ */
int jitter_decompose_hybrid(const double *tie_s, int n, double fs,
                             ber_level_t ber, jitter_decomposition_t *result);

/* Extract periodic jitter (PJ) parameters from TIE data */
int jitter_extract_pj(const double *tie_s, int n, double fs,
                      double *pj_rms, double *pj_freq);

/* Extract data-dependent jitter (DDJ) using pattern correlation */
int jitter_extract_ddj(const double *tie_s, int n, int pattern_length,
                        double *ddj_pp);

/* Extract duty cycle distortion (DCD) from alternating edge timing */
int jitter_extract_dcd(const double *tie_s, int n, double nominal_period,
                        double *dcd_pp);

/* Extract bounded uncorrelated jitter (BUJ) as residual */
int jitter_extract_buj(const double *tie_s, int n,
                        const jitter_decomposition_t *partial, double *buj_pp);

/* Compute total jitter at specified BER from decomposition */
double jitter_total_jitter(const jitter_decomposition_t *decomp, ber_level_t ber);

/* Validate decomposition result; returns confidence 0-1 */
void jitter_decomp_validate(const jitter_decomposition_t *decomp, double *confidence);

/* Autocorrelation-based decomposition (identifies periodic components) */
int jitter_decomp_autocorr_method(const double *tie_s, int n, double fs,
                                   jitter_decomposition_t *result);

/* Separate RJ sigma and DJ pk-pk from histogram using Q-scale method */
void jitter_separate_rj_dj_histogram(const jitter_histogram_t *hist,
                                      double *rj_sigma, double *dj_pp);

/* Compute ISI from known bit pattern and edge times */
double jitter_isi_from_pattern(const double *edge_times, int n,
                                const int *bit_pattern, int pat_len, double ui);

#endif

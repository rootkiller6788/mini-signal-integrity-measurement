# Course Tree — mini-tdr-impedance-measurement

## Prerequisite Knowledge Dependencies

```
                     ┌─────────────────────────┐
                     │  mini-tdr-impedance-     │
                     │  measurement             │
                     └────────────┬────────────┘
                                  │
            ┌─────────────────────┼─────────────────────┐
            │                     │                     │
     ┌──────▼──────┐      ┌──────▼──────┐      ┌──────▼──────┐
     │ EM Wave     │      │ Signal      │      │ Circuit     │
     │ Theory      │      │ Processing  │      │ Analysis    │
     │ (module 7)  │      │ (module 6)  │      │ (module 1)  │
     └──────┬──────┘      └──────┬──────┘      └──────┬──────┘
            │                    │                    │
     ┌──────▼──────┐      ┌──────▼──────┐      ┌──────▼──────┐
     │ Transmission│      │ Fourier     │      │ Ohm's Law   │
     │ Line Theory │      │ Transform   │      │ Kirchhoff   │
     │ (Pozar ch2) │      │ FFT/IFFT    │      │ Impedance   │
     └─────────────┘      └─────────────┘      └─────────────┘
```

## Module Internal Dependency Tree

```
TDR Core (tdr_core.c/h)
├── Definitions: Gamma, VSWR, Return Loss, Mismatch Loss
├── Time-Distance Conversion
├── Z₀ Computation (Microstrip, Stripline, CPW)
├── Spatial Resolution & Bandwidth
└── Risetime Degradation
    │
    ├──► Impedance Profile (tdr_impedance_profile.c/h)
    │    ├── Direct Method (depends: core Gamma-Z conversion)
    │    ├── Layer Peeling (depends: core, multi-reflection model)
    │    ├── Iterative Deconvolution (depends: core, forward model)
    │    ├── Discontinuity Detection (depends: direct method)
    │    ├── Parasitic Extraction (depends: discontinuities)
    │    ├── Smoothing Filters (Gaussian, Median, Savitzky-Golay)
    │    └── Profile Post-Processing (resample, compare, statistics)
    │
    ├──► Calibration (tdr_calibration.c/h)
    │    ├── SOL Calibration (depends: core)
    │    ├── Reference Plane Adjustment
    │    ├── Waveform Normalization
    │    └── Fixture De-embedding (depends: peeling concept)
    │
    ├──► Differential TDR (tdr_differential.c/h)
    │    ├── Odd/Even Mode Theory (depends: core)
    │    ├── Differential Profile (depends: core + profile)
    │    ├── Intra-Pair Skew
    │    ├── Mode Conversion (SCD21)
    │    └── Compliance Testing (USB/HDMI/PCIe)
    │
    └──► Advanced (tdr_advanced.c/h)
         ├── FFT (self-contained radix-2)
         ├── S-Parameter ↔ TDR (depends: FFT, core)
         ├── Window Functions (7 types including Kaiser)
         ├── Time-Domain Gating (depends: windows, profile)
         ├── Impedance Matching Networks (depends: core)
         │   ├── L-Section
         │   ├── Single-Stub
         │   └── Quarter-Wave Transformer
         ├── Eye Diagram Estimation (depends: profile)
         ├── ISI from Profile (depends: profile)
         ├── Production Test Statistics (Cp/Cpk)
         ├── Monte Carlo Analysis (depends: core Z₀)
         ├── Bayesian Discontinuity Detection (standalone)
         ├── Adaptive Window Optimization (depends: profile)
         └── Multi-Port TDR (Crosstalk, Impedance Matrix)
```

## L9 Research Frontier Dependencies

```
AI-Assisted TDR Interpretation
├── Requires: ML classification framework
├── Input: Impedance profiles + labeled discontinuities
└── Status: Documented, not implemented

mm-Wave/Nanosecond TDR (224G PAM4)
├── Requires: High-frequency models (skin effect, roughness)
├── Requires: Sub-picosecond risetime models
└── Status: Referenced, hardware dependent

Quantum TDR
├── Requires: Quantum optics / entangled photon theory
├── Application: Ultra-sensitive fault detection
└── Status: Theoretical only, referenced in gap-report
```

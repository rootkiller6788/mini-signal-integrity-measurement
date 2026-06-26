# Course Tree — mini-s-parameter-si-extraction

## Prerequisites

```
mini-s-parameter-si-extraction
├── mini-signal-system-theory (L1-L3)
│   ├── Fourier/Laplace transforms
│   ├── Complex analysis
│   └── Convolution, correlation
├── mini-electromagnetic-wave (L1-L3)
│   ├── Maxwell's equations
│   ├── Transmission line theory
│   └── Boundary conditions
├── mini-circuit-analysis (L2)
│   ├── Nodal/mesh analysis
│   └── Two-port network theory
├── mini-digital-signal-process (L3)
│   ├── FFT/IFFT
│   └── Filter design
└── mini-communication-principle (L4-L5)
    ├── Eye diagrams
    ├── BER analysis
    └── Equalization
```

## Dependency Graph

```
Level 0 (Prerequisites):
  Complex numbers, linear algebra, basic EM theory

Level 1 (Definitions):
  S-parameter matrix → Z, Y, ABCD, T, H parameters
  Reflection coefficient → VSWR, VSWR → return loss
  Eye diagram → eye height, eye width, jitter

Level 2 (Core Concepts):
  Network parameter conversion → S-Z, S-Y, S-ABCD, S-T, S-H
  Mixed-mode S-parameters → SDD, SDC, SCD, SCC
  Calibration plane → de-embedding

Level 3 (Math Structures):
  Complex 2x2 matrix inversion → parameter conversion
  FFT/IFFT → TDR, pulse response
  Window functions → time-domain gating

Level 4 (Laws):
  Reciprocity → passivity → stability (K-factor)
  Telegrapher's equations → propagation → Z0
  BW*tr product → bandwidth estimation

Level 5 (Algorithms):
  Open-Short → OSL → TRL → 2x-Thru de-embedding
  IFFT TDR → layer peeling → discontinuity detection
  PDA → DER → statistical eye → COM

Level 6 (Problems):
  Touchstone I/O → analysis → SI report
  De-embedding → DUT extraction
  Eye diagram → jitter decomposition → bathtub

Level 7 (Applications):
  PCIe Gen3/4/5 → COM → mask check
  USB 3.x → eye analysis
  DDR5 → timing validation
  HDMI 2.1 → cable characterization

Level 8 (Advanced):
  Monte Carlo → worst-case analysis
  Bayesian → impedance estimation
  Time-varying → channel tracking

Level 9 (Research):
  AI de-embedding → neural fixture models
  6G RIS → reconfigurable S-matrices
  Quantum → quantum scattering
```

## Learning Path

1. **Start with**: s_parameter.h → reflection coefficient, VSWR, insertion loss
2. **Then**: network_params.h → S-Z-Y-ABCD-T-H conversions
3. **Deepen**: deembed.h → calibration and fixture removal
4. **Time domain**: tdr.h → IFFT-based TDR, impedance profiling
5. **Link analysis**: eye_diagram.h → statistical eye, jitter, BER
6. **Comprehensive**: si_metrics.h → full SI report generation
7. **Formal**: si_extraction.lean → Lean 4 formal verification
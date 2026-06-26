# mini-tdr-impedance-measurement

Time Domain Reflectometry (TDR) for Impedance Measurement — a complete C/Lean
library for analyzing transmission line impedance profiles, detecting
discontinuities, characterizing parasitics, and performing signal integrity
verification.

## Module Status: COMPLETE

| Metric | Value |
|--------|-------|
| **Status** | **COMPLETE** |
| Knowledge Score | 17/18 |
| include/ + src/ lines | 4352 |
| C source files | 5 |
| Header files | 5 |
| Lean 4 formalization | 1 |
| Unit tests | 62 (all PASS) |
| Examples | 3 |
| Compiler | gcc -std=c11 -Wall -Wextra |

## Knowledge Coverage Summary

| Level | Name | Status | Key Count |
|-------|------|--------|-----------|
| L1 | Definitions | **COMPLETE** | 17 definitions |
| L2 | Core Concepts | **COMPLETE** | 10 concepts |
| L3 | Math Structures | **COMPLETE** | 8 structures |
| L4 | Fundamental Laws | **COMPLETE** | 12 theorems |
| L5 | Algorithms/Methods | **COMPLETE** | 21 algorithms |
| L6 | Canonical Problems | **COMPLETE** | 9 problems |
| L7 | Applications | **COMPLETE** | 5 applications |
| L8 | Advanced Topics | **COMPLETE** | 7 topics |
| L9 | Research Frontiers | **PARTIAL** | 3 documented |

## Core Definitions (L1)

| Symbol | Name | Formula | Function |
|--------|------|---------|----------|
| Γ | Reflection Coefficient | Γ = (ZL−Z0)/(ZL+Z0) | `tdr_reflection_coefficient()` |
| Z₀ | Characteristic Impedance | Z₀ = √(L/C) | `tdr_z0_from_lc()` |
| VSWR | Voltage Standing Wave Ratio | (1+|Γ|)/(1−|Γ|) | `tdr_vswr()` |
| RL | Return Loss | −20·log₁₀|Γ| | `tdr_return_loss_db()` |
| ML | Mismatch Loss | −10·log₁₀(1−Γ²) | `tdr_mismatch_loss_db()` |
| vf | Velocity Factor | 1/√εr | `tdr_velocity_factor_from_epsr()` |
| Zdiff | Differential Impedance | 2·Zodd | `tdr_diff_z_from_odd()` |
| Zcm | Common-Mode Impedance | Zeven/2 | `tdr_cm_z_from_even()` |
| k | Coupling Coefficient | (Zeven−Zodd)/(Zeven+Zodd) | `tdr_coupling_coefficient()` |
| Δz | Spatial Resolution | vf·c·tr/2 | `tdr_spatial_resolution()` |

## Core Theorems (L4)

1. **Gamma Bounded**: For ZL ≥ 0, Z₀ > 0: −1 ≤ Γ ≤ 1
   - Verified: `test_reflection_coefficient()` (C), `gamma_bounded` (Lean)
2. **VSWR ≥ 1**: For |Γ| < 1: VSWR ≥ 1, equality iff Γ = 0
   - Verified: `test_vswr()` (C), `vswr_ge_one` (Lean)
3. **Power Conservation**: Transmitted power fraction = 1 − Γ²
   - Verified: `power_transmission_bound` (Lean)
4. **Return Loss Non-Negativity**: RL ≥ 0 dB for |Γ| ≤ 1
   - Verified: `test_return_loss()` (C), `return_loss_nonneg` (Lean)
5. **Velocity Factor Bounds**: 0 < vf ≤ 1 for εr ≥ 1
   - Verified: `test_velocity_factor()` (C), `velocity_factor_bounds_nat` (Lean)
6. **Differential Z Relation**: Zdiff = 2·Zodd, Zcm = Zeven/2
   - Verified: `test_differential()` (C), Lean theorems
7. **Spatial Resolution Positivity**: Δz > 0 for vf > 0, tr > 0
   - Verified: `spatial_resolution_pos` (Lean)
8. **Risetime Quadrature Addition**: tr²,out = tr²,in + tr²,sys
   - Verified: `test_risetime_degradation()` (C)
9. **Coupling Coefficient Bounds**: 0 ≤ k < 1 for Zeven ≥ Zodd
   - Verified: `coupling_nonneg` (Lean)
10. **Microstrip Impedance** (IPC-2141A): Narrow/wide trace formulas
    - Verified: `test_microstrip_z0()` (C)
11. **Stripline Impedance** (IPC-2141A): Symmetric stripline formula
    - Verified: `test_stripline_z0()` (C)
12. **Mismatch Loss**: ML = −10·log10(1−Γ²)
    - Verified: `test_mismatch_loss()` (C)

## Core Algorithms (L5)

| # | Algorithm | Function | Complexity |
|---|-----------|----------|------------|
| 1 | Direct Impedance Profile | `tdr_profile_direct_method()` | O(N) |
| 2 | Layer Peeling | `tdr_profile_peeling_method()` | O(N·M) |
| 3 | Iterative Deconvolution | `tdr_profile_iterative_method()` | O(K·N) |
| 4 | Discontinuity Detection | `tdr_detect_discontinuities()` | O(N) |
| 5 | Parasitic Extraction (HP Method) | `tdr_characterize_discontinuity()` | O(1) |
| 6 | Gaussian Smoothing | `tdr_smooth_gaussian()` | O(N·W) |
| 7 | Median Filtering | `tdr_smooth_median()` | O(N·W·logW) |
| 8 | Savitzky-Golay Filter | `tdr_smooth_savitzky_golay()` | O(N·W) |
| 9 | SOL Calibration | `tdr_cal_sol_compute()` | O(N) |
| 10 | FFT (Cooley-Tukey) | `tdr_fft()` | O(N·logN) |
| 11 | S→TDR Conversion (IEEE 370) | `tdr_s_to_tdr()` | O(N·logN) |
| 12 | Window Functions (7 types) | `tdr_compute_window()` | O(N) |

## Canonical Problems (L6)

1. **PCB Trace Impedance Measurement** → `examples/example_pcb_trace.c`
2. **Cable Fault Location** → `examples/example_cable_fault.c`
3. **RF Connector Characterization** → `examples/example_connector.c`
4. Impedance Matching Networks: L-section, stub, quarter-wave
5. Eye Diagram Estimation from TDR Profile
6. ISI Computation from Impedance Discontinuities

## Nine-School Course Mapping

| School | Key Courses | Topics Covered |
|--------|-----------|---------------|
| MIT | 6.003, 6.450, 6.630 | FFT, ISI, EM/Transmission Lines |
| Stanford | EE102A, EE359, EE247 | DSP filtering, matching networks, TDR |
| Berkeley | EE117, EE123, EE105 | EM, DSP, parasitic extraction |
| Illinois | ECE 310, 459, 451 | FFT, eye diagrams, microstrip |
| Michigan | EECS 351, 455, 411 | DSP, ISI, microwave matching |
| Georgia Tech | ECE 4270, 6601, 6350 | FFT, eye, CPW/stripline |
| TU Munich | SP, Comm, HF Eng. | FFT, channel, differential pairs |
| ETH Zurich | 227-0427, 0436, 0455 | FFT, ISI, TL theory |
| Tsinghua | Signals, Comm, EM, DSP | Fourier, channel, Z0, filtering |

## Building and Testing

```bash
make all          # Build static library libtdr.a
make test         # Build and run 62 unit tests
make examples     # Build 3 end-to-end examples
make check        # Run all: test + examples + bench
make clean        # Remove build artifacts
```

## File Structure

```
mini-tdr-impedance-measurement/
├── Makefile
├── README.md                          ← This file
├── include/
│   ├── tdr_core.h                     ← Core definitions & API (L1-L4)
│   ├── tdr_impedance_profile.h        ← Profile extraction & analysis (L5)
│   ├── tdr_calibration.h              ← SOL calibration & de-embedding (L5)
│   ├── tdr_differential.h             ← Differential pair TDR (L2, L4, L7)
│   └── tdr_advanced.h                 ← S↔TDR, gating, matching, MC (L5-L8)
├── src/
│   ├── tdr_core.c                     ← 613 lines, 22 functions
│   ├── tdr_impedance_profile.c        ← 809 lines, 14 functions
│   ├── tdr_calibration.c              ← 429 lines, 10 functions
│   ├── tdr_differential.c             ← 474 lines, 14 functions
│   ├── tdr_advanced.c                 ← 504 lines, 22 functions
│   └── tdr_formal.lean                ← Lean 4 formalization (L4 theorems)
├── tests/
│   └── test_tdr.c                     ← 62 unit tests, all PASS
├── examples/
│   ├── example_pcb_trace.c            ← PCB trace TDR measurement
│   ├── example_cable_fault.c          ← Cable fault location
│   └── example_connector.c            ← RF connector characterization
└── docs/
    ├── knowledge-graph.md             ← L1-L9 complete knowledge inventory
    ├── coverage-report.md             ← Coverage assessment per level
    ├── gap-report.md                  ← Identified gaps & priorities
    ├── course-alignment.md            ← Nine-school course mapping
    └── course-tree.md                 ← Prerequisite dependency tree
```

## References

- Paul, C.R., "Introduction to Electromagnetic Compatibility", Wiley, 2006
- Pozar, D.M., "Microwave Engineering", 4th Ed., Wiley, 2012
- Bogatin, E., "Signal and Power Integrity — Simplified", 2nd Ed., 2010
- Johnson, H., Graham, M., "High-Speed Digital Design", 1993
- Hall, S.H., Hall, G.W., McCall, J.A., "High-Speed Digital System Design", 2000
- Paul, C.R., "Analysis of Multiconductor Transmission Lines", 2nd Ed., 2008
- Wadell, B.C., "Transmission Line Design Handbook", 1991
- Dunsmore, J.P., "Handbook of Microwave Component Measurements", 2nd Ed., 2020
- IEEE 370-2020, "Electrical Characterization of PCB Interconnects up to 50 GHz"
- IPC-2141A, "Design Guide for High-Speed Controlled Impedance Circuit Boards"
- IPC-TM-650 §2.5.5.7, "Characteristic Impedance of Printed Circuit Boards"
- IPC-9151D, "Process Capability, Quality, and Relative Reliability (PCQR²)"
- ISO 22514-4, "Statistical Methods in Process Management — Capability"
- ISO 6722, "Road Vehicles — 60V and 600V Single-Core Cables"
- NASA-STD-8739.4, "Crimping, Interconnecting Cables, Harnesses, and Wiring"
- Tektronix 80E04 TDR Sampling Module User Manual
- Keysight Application Note 1304-6, "TDR Impedance Measurements"

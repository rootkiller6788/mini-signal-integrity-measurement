# Knowledge Graph — mini-tdr-impedance-measurement

## L1: Definitions (COMPLETE)
| # | Knowledge Item | C Implementation | Lean Formalization |
|---|---------------|-----------------|-------------------|
| 1 | Characteristic Impedance Z₀ | `tdr_z0_from_lc()`, `tdr_microstrip_z0()`, `tdr_stripline_z0()`, `tdr_coplanar_z0()` | `Impedance` structure, `TransmissionLine` |
| 2 | Reflection Coefficient Γ | `tdr_reflection_coefficient()` | `ReflectionCoefficient` structure, `gamma_bounded` theorem |
| 3 | VSWR | `tdr_vswr()` | `VSWR` structure, `vswr_ge_one` theorem |
| 4 | Return Loss (dB) | `tdr_return_loss_db()` | `return_loss_db` function, `return_loss_nonneg` theorem |
| 5 | Mismatch Loss (dB) | `tdr_mismatch_loss_db()` | `mismatch_loss` function |
| 6 | Transmission Coefficient T | `tdr_transmission_coefficient()` | — |
| 7 | Propagation Delay | `tdr_propagation_delay_ps_per_mm()` | `TransmissionLine` |
| 8 | Velocity Factor vf | `tdr_velocity_factor_from_epsr()` | `velocity_factor_bounds_nat` theorem |
| 9 | Effective Dielectric Constant εr,eff | `tdr_epsr_from_velocity_factor()`, `tdr_microstrip_effective_epsr()` | — |
| 10 | Differential Impedance Zdiff | `tdr_diff_z_from_odd()` | `diff_z_from_odd_pos` theorem |
| 11 | Common-Mode Impedance Zcm | `tdr_cm_z_from_even()` | `cm_z_from_even_pos` theorem |
| 12 | Coupling Coefficient k | `tdr_coupling_coefficient()` | `coupling_coefficient`, `coupling_nonneg` theorem |
| 13 | Spatial Resolution | `tdr_spatial_resolution()` | `spatial_resolution_pos` theorem |
| 14 | TDR Sample Point | `TDR_Sample` struct | `TDRSamplePoint` structure |
| 15 | Discontinuity Type | `TDR_Discontinuity` struct, `TDR_DISC_*` | — |
| 16 | S-Parameters | `TDR_SParams` struct | — |
| 17 | Transmission Line Geometry | `TDR_Geometry` struct | `GeometryType` inductive, `MicrostripGeometry`, `StriplineGeometry` |

## L2: Core Concepts (COMPLETE)
| # | Knowledge Item | C Implementation |
|---|---------------|-----------------|
| 1 | TDR Step Response Analysis | `tdr_profile_direct_method()` |
| 2 | Time-Distance Conversion | `tdr_time_to_distance()`, `tdr_distance_to_time()` |
| 3 | Reflection vs. Impedance Relationship | Γ ↔ Z duality in `tdr_core.c` |
| 4 | Risetime Degradation | `tdr_risetime_degradation()` |
| 5 | Bandwidth-Spatial Resolution Tradeoff | `tdr_required_bandwidth()` |
| 6 | Step-to-Impulse Conversion | `tdr_step_to_impulse()` |
| 7 | Impedance Profile Concept | `tdr_impedance_profile.h` |
| 8 | Differential Signaling Concept | `tdr_differential.h` |
| 9 | Calibration Concept | `tdr_calibration.h` |
| 10 | Time-Domain Gating Concept | `tdr_time_gating()` |

## L3: Mathematical Structures (COMPLETE)
| # | Knowledge Item | Implementation |
|---|---------------|---------------|
| 1 | Telegrapher's Equations → Z₀ Formula | `tdr_z0_from_lc()` |
| 2 | Gamma-Z Duality Algebra | `tdr_reflection_coefficient()` + `tdr_impedance_from_gamma()` |
| 3 | FFT/IFFT for S↔TDR Conversion | `tdr_fft()`, `tdr_s_to_tdr()`, `tdr_tdr_to_s()` |
| 4 | Derivative for Impulse Response | `tdr_step_to_impulse()` |
| 5 | Convolution for Filtering | `tdr_smooth_gaussian()` |
| 6 | Median Statistics | `tdr_smooth_median()` |
| 7 | Least-Squares Polynomial Fit | `tdr_smooth_savitzky_golay()` |
| 8 | K(k)/K(k') for CPW | `tdr_coplanar_z0()` (approximated) |

## L4: Fundamental Laws (COMPLETE)
| # | Theorem/Law | Code Verification | Lean Theorem |
|---|------------|------------------|-------------|
| 1 | Reflection Coefficient Law Γ = (ZL−Z₀)/(ZL+Z₀) | `test_reflection_coefficient()` | `gamma_bounded` |
| 2 | Inverse: ZL = Z₀(1+Γ)/(1−Γ) | `test_impedance_from_gamma()` | — |
| 3 | VSWR-Γ Relation | `test_vswr()` | `vswr_ge_one` |
| 4 | Return Loss = −20log₁₀|Γ| | `test_return_loss()` | `return_loss_nonneg` |
| 5 | Power Transmission = 1−Γ² | `test_mismatch_loss()` | `power_transmission_bound` |
| 6 | Velocity Factor vf = 1/√εr | `test_velocity_factor()` | `velocity_factor_bounds_nat` |
| 7 | Spatial Resolution Δz = vf·c·t/2 | `test_spatial_resolution()` | `spatial_resolution_pos` |
| 8 | Risetime: tr,out² = tr,in² + tr,sys² | `test_risetime_degradation()` | — |
| 9 | Zdiff = 2·Zodd, Zcm = Zeven/2 | `test_differential()` | `differential_impedance_relation` |
| 10 | k = (Zeven−Zodd)/(Zeven+Zodd) | `test_differential()` | `coupling_nonneg` |
| 11 | Microstrip Z₀ (IPC-2141A) | `test_microstrip_z0()` | — |
| 12 | Mismatch Loss ML = −10log10(1−Γ²) | `test_mismatch_loss()` | — |

## L5: Algorithms/Methods (COMPLETE)
| # | Algorithm | Implementation |
|---|----------|---------------|
| 1 | Direct Impedance Profile Extraction | `tdr_profile_direct_method()` |
| 2 | Layer Peeling Algorithm | `tdr_profile_peeling_method()` |
| 3 | Iterative Deconvolution (Van Cittert) | `tdr_profile_iterative_method()` |
| 4 | Discontinuity Detection (Derivative Threshold) | `tdr_detect_discontinuities()` |
| 5 | Parasitic Extraction (HP Method) | `tdr_characterize_discontinuity()` |
| 6 | Gaussian Smoothing | `tdr_smooth_gaussian()` |
| 7 | Median Filtering | `tdr_smooth_median()` |
| 8 | Savitzky-Golay Smoothing | `tdr_smooth_savitzky_golay()` |
| 9 | SOL Calibration (3-term Error Model) | `tdr_cal_sol_compute()` |
| 10 | Waveform Normalization | `tdr_normalize_waveform()` |
| 11 | Fixture De-embedding | `tdr_deembed_fixture()` |
| 12 | FFT/IFFT (Cooley-Tukey) | `tdr_fft()` |
| 13 | S→TDR Conversion (IEEE 370) | `tdr_s_to_tdr()` |
| 14 | TDR→S Conversion | `tdr_tdr_to_s()` |
| 15 | Window Functions (7 types) | `tdr_compute_window()` |
| 16 | Time-Domain Gating | `tdr_time_gating()` |
| 17 | Profile Uniform Resampling | `tdr_profile_uniform_resample()` |
| 18 | Profile Comparison | `tdr_profile_compare()` |
| 19 | Intra-Pair Skew Measurement | `tdr_diff_intra_pair_skew()` |
| 20 | Mode Conversion Computation | `tdr_diff_mode_conversion()` |
| 21 | Impedance Statistics | `tdr_profile_statistics()` |

## L6: Canonical Problems (COMPLETE)
| # | Problem | Example/Implementation |
|---|--------|----------------------|
| 1 | PCB Trace Impedance Measurement | `example_pcb_trace.c` |
| 2 | Cable Fault Location | `example_cable_fault.c` |
| 3 | RF Connector Characterization | `example_connector.c` |
| 4 | Impedance Matching (Series/Shunt) | `tdr_design_impedance_match()` |
| 5 | L-Section Matching Network | `tdr_design_l_network()` |
| 6 | Single-Stub Matching | `tdr_design_stub_match()` |
| 7 | Quarter-Wave Transformer | `tdr_design_quarter_wave()` |
| 8 | Eye Diagram Estimation from TDR | `tdr_eye_diagram_estimate()` |
| 9 | ISI from Impedance Profile | `tdr_isi_from_profile()` |

## L7: Applications (COMPLETE)
| # | Application | Implementation | Domain Keywords |
|---|-----------|---------------|----------------|
| 1 | Production Impedance Testing | `tdr_production_test()` | Toyota, ISO, IPC-9151D |
| 2 | Process Capability Cp/Cpk | `tdr_process_capability()` | ISO 22514-4 |
| 3 | Differential Compliance Testing | `tdr_diff_compliance_check()` | USB/HDMI/PCIe, Tesla |
| 4 | Cable Fault Locator (Field) | `example_cable_fault.c` | NASA, Boeing, F-35, Detroit |
| 5 | PCB Manufacturing QC | `example_pcb_trace.c` | IPC-TM-650, supplier |

## L8: Advanced Topics (COMPLETE)
| # | Topic | Implementation |
|---|------|---------------|
| 1 | Monte Carlo Tolerance Analysis | `tdr_monte_carlo_impedance()` |
| 2 | Bayesian Discontinuity Detection | `tdr_bayesian_discontinuities()` |
| 3 | Adaptive Window Optimization | `tdr_adaptive_window()` |
| 4 | Multi-Conductor Impedance Matrix | `tdr_multiconductor_impedance()` |
| 5 | Crosstalk TDR Profile | `tdr_crosstalk_profile()` |
| 6 | Kaiser Window (Bessel I₀) | `tdr_compute_window(TDR_WINDOW_KAISER)` |
| 7 | S-Parameter VNA→TDR Conversion | `tdr_s_to_tdr()` |

## L9: Research Frontiers (Partial)
| # | Topic | Status |
|---|------|--------|
| 1 | AI-Assisted TDR Interpretation | Documented in course-tree.md |
| 2 | mm-Wave/Nanosecond TDR | Referenced in gap-report.md |
| 3 | Quantum TDR Concepts | Referenced in gap-report.md |

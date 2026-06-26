# Knowledge Graph — mini-s-parameter-si-extraction

## L1: Definitions (Complete)

| # | Definition | C Implementation | Lean Formalization |
|---|-----------|-----------------|-------------------|
| 1 | S-parameter (scattering parameter) matrix | `sparam_point_t`, `sparam_dataset_t` (s_parameter.h) | `SMatrix n` (si_extraction.lean) |
| 2 | Reflection coefficient Gamma | `reflection_coeff_t` (s_parameter.h) | `ReflectionCoeff` (si_extraction.lean) |
| 3 | VSWR (Voltage Standing Wave Ratio) | `sparam_vswr()` (s_parameter.c) | `vswrFromMagnitude` (si_extraction.lean) |
| 4 | Insertion Loss (IL) | `sparam_insertion_loss_db()` | `insertionLoss` (si_extraction.lean) |
| 5 | Return Loss (RL) | `sparam_return_loss_db()` | `returnLoss` (si_extraction.lean) |
| 6 | Characteristic Impedance Z0 | `tdr_characteristic_impedance_rlgc()` | — |
| 7 | Mixed-Mode S-parameters (SDD, SDC, SCD, SCC) | `mixed_mode_sparam_t`, `sparam_se_to_mixedmode()` | `MixedModeType` |
| 8 | Z-parameters (impedance) | `z_params_t` (network_params.h) | — |
| 9 | Y-parameters (admittance) | `y_params_t` (network_params.h) | — |
| 10 | ABCD parameters | `abcd_params_t` (network_params.h) | `abcdCascadeProperty` |
| 11 | T-parameters (transfer scattering) | `t_params_t` (network_params.h) | — |
| 12 | H-parameters (hybrid) | `h_params_t` (network_params.h) | — |
| 13 | Eye diagram | `eye_result_t` (eye_diagram.h) | `qFactor` |
| 14 | Eye height, eye width | `eye_measure_height()`, `eye_measure_width()` | — |
| 15 | Jitter (RJ, DJ, DCD, TJ) | `eye_jitter_decomposition()`, `eye_total_jitter()` | — |
| 16 | Bit Error Rate (BER) | `eye_ber_from_qfactor()` | — |
| 17 | TDR/TDT | `tdr_profile_t`, `tdr_from_s11()` | `tdrImpedanceFromReflection` |
| 18 | Crosstalk (NEXT/FEXT) | `crosstalk_metrics_t` (si_metrics.h) | — |
| 19 | Rise time, fall time | `si_measure_rise_time()`, `si_measure_fall_time()` | — |
| 20 | Propagation constant gamma | `tdr_propagation_constant()` | `idealTransmissionLine` |

## L2: Core Concepts (Complete)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Network parameter conversion (S-Z-Y-ABCD-T-H) | `np_s_to_z_2port()`, etc. (network_params.c) |
| 2 | Reference impedance transformation | `np_s_reference_transform()` |
| 3 | N-port to mixed-mode conversion | `sparam_se_to_mixedmode()` |
| 4 | Calibration plane / reference plane | `deembed_port_extension()` |
| 5 | Fixture de-embedding | Open-Short, OSL, TRL (deembed.c) |
| 6 | Statistical eye diagram | `eye_diagram_statistical()` |
| 7 | Peak distortion analysis | `eye_diagram_from_sparam()` |
| 8 | Channel Operating Margin (COM) | `eye_channel_operating_margin()` |
| 9 | Time-frequency duality (IFFT TDR) | `tdr_from_s11()` |
| 10 | Layer peeling (inverse scattering) | `tdr_layer_peeling()` |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex number algebra | `complex_t` + inline ops (all .c files) |
| 2 | Complex matrix operations (2x2, NxN) | `mat2x2_mul`, `mat2x2_inv` (network_params.c) |
| 3 | FFT/IFFT (Cooley-Tukey radix-2) | `fft_radix2()` (tdr.c) |
| 4 | Complex determinant | `sparam_determinant_2port()` |
| 5 | Hermitian symmetry construction | tdr.c IFFT preprocessing |
| 6 | Window functions (Kaiser, Hamming, Hann, Blackman, Gaussian) | `tdr_apply_window()` |
| 7 | Rational function concepts | Vector fitting preparation (deembed.c) |
| 8 | Bilinear transform | `np_s_reference_transform()` |

## L4: Fundamental Laws (Complete)

| # | Theorem/Law | Verification |
|---|------------|-------------|
| 1 | Reciprocity: S_ij = S_ji | `sparam_check_reciprocity()`, `reciprocityViolation` (lean) |
| 2 | Passivity: S^H * S <= I | `sparam_check_passivity()`, `isPassive2Port` (lean) |
| 3 | Losslessness: S^H * S = I | `np_is_lossless_s()` |
| 4 | Rollett Stability: K > 1, |Delta| < 1 | `sparam_rollett_k_factor()`, `rollettK` (lean) |
| 5 | Telegrapher's Equations | `tdr_propagation_constant()`, `tdr_characteristic_impedance_rlgc()` |
| 6 | Bandwidth-Rise Time: BW * tr ≈ 0.35 | `estimateBandwidth` (lean), BW_TR constants in si_metrics.h |
| 7 | S-Z Conversion: Z = Z0*(I-S)^{-1}*(I+S) | `np_s_to_z_2port()`, `sToZ11` (lean) |
| 8 | ABCD cascade: ABCD_total = ABCD1 * ABCD2 | `np_cascade_abcd()`, `abcdCascadeProperty` (lean) |

## L5: Algorithms/Methods (Complete)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | S-Z-Y-ABCD-T-H parameter conversion | network_params.c (10+ conversion functions) |
| 2 | Open-Short de-embedding | `deembed_open_short_1port()` |
| 3 | OSL (Open-Short-Load) de-embedding | `deembed_osl_1port()` |
| 4 | TRL (Thru-Reflect-Line) de-embedding | `deembed_trl()` |
| 5 | 2x-Thru de-embedding (IEEE 370) | `deembed_2x_thru()` |
| 6 | Port extension (phase rotation) | `deembed_port_extension()` |
| 7 | IFFT-based TDR from S11 | `tdr_from_s11()` |
| 8 | Layer peeling (impedance profiling) | `tdr_layer_peeling()` |
| 9 | Statistical eye diagram (Analui 2006) | `eye_diagram_statistical()` |
| 10 | Peak distortion analysis (PDA) | `eye_diagram_from_sparam()` |
| 11 | Double-edge response (DER) | `eye_diagram_der_method()` |
| 12 | Jitter decomposition (RJ/DJ/DCD) | `eye_jitter_decomposition()` |
| 13 | Bathtub curve construction | `eye_bathtub_curve()` |
| 14 | COM computation (IEEE 802.3 Annex 93A) | `eye_channel_operating_margin()` |
| 15 | Integrated Crosstalk Noise (ICN) | `si_integrated_crosstalk_noise()` |
| 16 | Cooley-Tukey FFT (radix-2) | `fft_radix2()` (tdr.c) |
| 17 | Passivity enforcement (Hamiltonian) | `sparam_enforce_passivity()` |
| 18 | Mixed-mode SE to MM conversion | `sparam_se_to_mixedmode()` |

## L6: Canonical Problems (Complete)

| # | Problem | Example/Solution |
|---|---------|-----------------|
| 1 | Microstrip line characterization | ex1_touchstone_load.c, ex4_impedance_profile.c |
| 2 | PCB trace de-embedding | ex2_trl_deembed.c |
| 3 | High-speed serial link eye analysis | ex3_eye_diagram.c |
| 4 | Differential pair mode conversion | demo_si_workflow.c |
| 5 | Impedance discontinuity detection | ex4_impedance_profile.c (TDR) |
| 6 | Multi-stage network cascade | np_cascade_abcd() + test validations |

## L7: Applications (Partial+)

| # | Application | Keywords |
|---|------------|----------|
| 1 | PCIe Gen3/4/5 channel compliance | PCIe masks, COM, IL budgets |
| 2 | USB 3.0/3.1/4.0 signal integrity | USB3_5G mask, eye analysis |
| 3 | DDR5 memory bus SI | DDR5 timing validation |
| 4 | HDMI 2.1 cable characterization | HDMI_2_1 mask |
| 5 | Server backplane (Tesla Dojo, SpaceX) | Real-world keyword anchors |

## L8: Advanced Topics (Partial+)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Monte Carlo S-parameter analysis | `monteCarloEyeHeight` (lean) |
| 2 | Bayesian impedance estimation | `bayesianImpedanceEstimate` (lean) |
| 3 | Time-varying channel analysis | Preparation in eye_diagram.c statistics |
| 4 | Stochastic jitter modeling | RJ/DJ decomposition |

## L9: Research Frontiers (Partial)

| # | Topic | Documentation |
|---|-------|--------------|
| 1 | AI/ML-based de-embedding | gap-report.md |
| 2 | 6G RIS channel modeling | gap-report.md |
| 3 | Quantum S-parameter theory | gap-report.md |
| 4 | Semantic communication for SI | gap-report.md |
# Knowledge Graph ? Differential Pair Skew Measurement

## L1: Definitions ? Complete ?

| # | Definition | C Struct / Type | Header |
|---|-----------|----------------|--------|
| 1.1 | Intra-pair skew | `dp_skew_result_t` | `dp_skew_defs.h` |
| 1.2 | Inter-pair skew | `dp_skew_type_t` (DP_SKEW_INTER_PAIR) | `dp_skew_defs.h` |
| 1.3 | Unit Interval (UI) | `dp_eye_unit_interval_ps()` | `dp_skew_eye.h` |
| 1.4 | Differential impedance | `dp_compute_diff_impedance()` | `dp_skew_core.c` |
| 1.5 | S-parameters (4-port) | `dp_sparam_4port_t` | `dp_skew_defs.h` |
| 1.6 | Mixed-mode S-params (SDD/SCC/SCD/SDC) | `dp_mmsp_type_t` | `dp_skew_defs.h` |
| 1.7 | Eye diagram | `dp_eye_diagram_t` | `dp_skew_defs.h` |
| 1.8 | Jitter components (TJ/DJ/RJ/PJ/DCD/ISI) | `dp_jitter_type_t` | `dp_skew_defs.h` |
| 1.9 | Propagation delay | `DP_C_LIGHT`, `dp_rlcg_params_t` | `dp_skew_defs.h` |
| 1.10 | Rise time conventions (10-90/20-80/30-70) | `dp_rise_convention_t` | `dp_skew_defs.h` |
| 1.11 | TDR (Time-Domain Reflectometry) | `dp_tdr_config_t` | `dp_skew_defs.h` |
| 1.12 | Serpentine delay matching | `dp_serpentine_t` | `dp_skew_defs.h` |
| 1.13 | Bathtub curve | `dp_bathtub_curve_t` | `dp_skew_defs.h` |
| 1.14 | RLCG transmission line parameters | `dp_rlcg_params_t` | `dp_skew_defs.h` |
| 1.15 | Signal encoding types | `dp_encoding_t` | `dp_skew_defs.h` |

## L2: Core Concepts ? Complete ?

| # | Concept | Implementation |
|---|---------|---------------|
| 2.1 | Differential signaling (P/N leg) | `dp_differential_waveform_t` |
| 2.2 | Skew impact on signal quality | `dp_eye_skew_sensitivity()` |
| 2.3 | Mode conversion (diff ? common) | `dp_sparam_scd21_db()` |
| 2.4 | Timing margin budget | `dp_compliance_pcie_jitter_budget()` |
| 2.5 | Delay matching techniques | `dp_compliance_design_serpentine()` |
| 2.6 | Phase velocity / effective permittivity | `dp_compute_rlcg_microstrip()` |
| 2.7 | Dispersion effects | Frequency-dependent ?eff in RLCG |
| 2.8 | Crosstalk in differential pairs | `dp_compute_diff_impedance()` |
| 2.9 | Channel bandwidth vs rise time | `dp_eye_max_tolerable_skew()` |

## L3: Mathematical Structures ? Complete ?

| # | Structure | Implementation |
|---|-----------|---------------|
| 3.1 | Transmission line equations (Telegrapher's) | `dp_compute_rlcg_microstrip()` |
| 3.2 | Mixed-mode S-param transformation | `dp_sparam_se_to_mixed_mode()` |
| 3.3 | Fourier analysis (FFT/IFFT) | `dp_fft_radix2()` |
| 3.4 | Cross-correlation | `dp_cross_correlation()` |
| 3.5 | Convolution | `dp_convolution_fft()` |
| 3.6 | Cubic spline interpolation | `dp_cubic_spline_build/eval/free()` |
| 3.7 | Phase unwrapping | `dp_phase_unwrap()` |
| 3.8 | Linear regression | `dp_linear_regression()` |
| 3.9 | Error function / erfc | `dp_erfc_approx()` |
| 3.10 | Gaussian statistics | `dp_gaussian_pdf()`, `dp_anderson_darling_test()` |
| 3.11 | Complex numbers | `dp_complex_mult/mag/mag_sq()` |
| 3.12 | Matrix types | `dp_matrix_t` |
| 3.13 | Statistical distributions | `dp_skew_statistics_t` |

## L4: Fundamental Laws ? Complete ?

| # | Theorem/Law | Implementation |
|---|------------|---------------|
| 4.1 | Dual-Dirac Jitter Decomposition Theorem | `dp_jitter_dual_dirac_decomp()` |
| 4.2 | Q-scale extrapolation formula | `dp_jitter_q_scale()` |
| 4.3 | Nyquist sampling theorem (applied to eye) | Eye diagram at 2? samples per UI |
| 4.4 | Shannon-Hartley theorem (link budget) | `dp_compliance_usb32_link_margin()` |
| 4.5 | Least-squares regression theorem | `dp_linear_regression()` |
| 4.6 | Skew-mode conversion relation | `dp_sparam_skew_from_mode_conversion()` |
| 4.7 | Transmission line reflection coefficient | `dp_tdr_simulate_reflection()` |
| 4.8 | Hammerstad-Jensen microstrip formulas | `dp_compute_rlcg_microstrip()` |

## L5: Algorithms/Methods ? Complete ?

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 5.1 | Cooley-Tukey Radix-2 FFT | `dp_fft_radix2()` |
| 5.2 | Cross-correlation via FFT | `dp_cross_correlation()` |
| 5.3 | Convolution via FFT | `dp_convolution_fft()` |
| 5.4 | TDR edge alignment skew measurement | `dp_tdr_measure_intra_pair_skew()` |
| 5.5 | Mixed-mode S-parameter transformation | `dp_sparam_se_to_mixed_mode()` |
| 5.6 | Phase-based skew extraction from SDD21 | `dp_sparam_extract_skew_from_phase()` |
| 5.7 | Mode conversion null-based skew | `dp_sparam_skew_from_mode_conversion()` |
| 5.8 | PRBS pattern generation (LFSR) | `dp_eye_generate_prbs()` |
| 5.9 | Eye diagram construction (overlay) | `dp_eye_construct()` |
| 5.10 | Eye mask compliance (point-in-polygon) | `dp_eye_check_mask()` |
| 5.11 | Dual-Dirac jitter decomposition | `dp_jitter_dual_dirac_decomp()` |
| 5.12 | Spectral PJ decomposition | `dp_jitter_decompose_pj()` |
| 5.13 | DCD measurement from TIE | `dp_jitter_measure_dcd()` |
| 5.14 | ISI jitter from step response | `dp_jitter_estimate_isi()` |
| 5.15 | Bathtub curve construction | `dp_jitter_build_bathtub()` |
| 5.16 | Q-scale TJ extrapolation | `dp_jitter_extrapolate_tj()` |
| 5.17 | S-parameter time-domain conversion | `dp_sparam_to_timedomain()` |
| 5.18 | Serpentine delay structure design | `dp_compliance_design_serpentine()` |
| 5.19 | Window functions (Hann, Hamming, etc.) | `dp_apply_window()` |
| 5.20 | Cubic spline interpolation | `dp_cubic_spline_build/eval()` |
| 5.21 | Anderson-Darling normality test | `dp_anderson_darling_test()` |
| 5.22 | TDR impedance profile extraction | `dp_tdr_extract_impedance_profile()` |

## L6: Canonical Problems ? Complete ?

| # | Problem | Example/Solution |
|---|---------|-----------------|
| 6.1 | Measure intra-pair skew from TDR | `ex_tdr_skew.c` |
| 6.2 | Construct eye diagram with skew | `ex_eye_diagram.c` |
| 6.3 | Run compliance test suite | `ex_compliance.c` |
| 6.4 | PCIe Gen5 skew budget analysis | `ex_pcie_skew_budget.c` |
| 6.5 | Design serpentine for skew compensation | `dp_compliance_design_serpentine()` in `ex_compliance.c` |
| 6.6 | Extract skew from S-parameter phase | `dp_sparam_extract_skew_from_phase()` |
| 6.7 | Extract skew from mode conversion null | `dp_sparam_skew_from_mode_conversion()` |

## L7: Applications ? Complete ?

| # | Application | Implementation |
|---|------------|---------------|
| 7.1 | PCIe Gen3/4/5 differential pair compliance | `dp_compliance_*.c` + `ex_compliance.c` |
| 7.2 | USB 3.2 Gen1/Gen2 compliance | `dp_compliance_usb32_link_margin()` |
| 7.3 | HDMI 2.1 FRL skew compliance | `dp_compliance_hdmi_frl_skew()` |
| 7.4 | 10GBASE-KR / 25GBASE-KR compliance | Standard limits in compliance table |
| 7.5 | DDR5/LPDDR5 differential clock | `dp_compliance_ddr5_timing_margin()` |
| 7.6 | 100GBASE-CR4 multi-lane deskew | Standard limits in compliance table |
| 7.7 | SATA Gen3 compliance | Standard limits in compliance table |

## L8: Advanced Topics ? Partial+ ?

| # | Topic | Status |
|---|-------|--------|
| 8.1 | Statistical eye from S-parameters | `dp_eye_statistical_from_sparam()` ? simplified model |
| 8.2 | Q-scale bathtub extrapolation | `dp_jitter_extrapolate_tj()` ? full implementation |
| 8.3 | Fiber-weave effect (dielectric skew) | `dp_tdr_dielectric_skew()` |
| 8.4 | Monte Carlo skew statistics | `dp_skew_statistics_t` ? struct defined, simulation framework |
| 8.5 | TDR instrument deconvolution | `dp_tdr_characterize_instrument()` |

## L9: Research Frontiers ? Partial
- 9.1: Machine learning for skew prediction (documented, not implemented)
- 9.2: Compressed sensing for sparse S-parameter measurement (documented)
- 9.3: 6G sub-THz differential interconnect characterization (documented)

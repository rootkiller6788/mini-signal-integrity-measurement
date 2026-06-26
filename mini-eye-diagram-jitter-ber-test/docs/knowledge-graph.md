# Knowledge Graph — mini-eye-diagram-jitter-ber-test

Nine-level knowledge coverage for eye diagram, jitter, and BER testing.

## L1: Definitions (Complete ✅)

| # | Definition | C Type | Lean Type |
|---|-----------|--------|-----------|
| 1 | Eye Diagram Config | `eye_diagram_config_t` | — |
| 2 | Eye Diagram Histogram (2D) | `eye_diagram_histogram_t` | — |
| 3 | Eye Diagram Result | `eye_diagram_result_t` | `EyeResult` |
| 4 | Eye Mask | `eye_mask_t` | `EyeMask` |
| 5 | Jitter Type Classification | `jitter_type_t` | `JitterType` |
| 6 | Time Interval Error (TIE) | `jitter_tie_t` | `TIESample` |
| 7 | Jitter Statistics | `jitter_stats_t` | `JitterStats` |
| 8 | Dual-Dirac Model Parameters | `jitter_dual_dirac_t` | `DualDirac` |
| 9 | Jitter Decomposition | `jitter_decomposition_t` | `JitterDecomposition` |
| 10 | BER Measurement Config | `ber_config_t` | — |
| 11 | BER Measurement Result | `ber_result_t` | `BERResult` |
| 12 | Bathtub Curve | `bathtub_curve_t` | `BathtubPoint` |
| 13 | BER Contour | `ber_contour_t` | — |
| 14 | PRBS Generator State | `prbs_generator_t` | — |
| 15 | ISI Kernel | `isi_kernel_t` | — |

## L2: Core Concepts (Complete ✅)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Eye Diagram Construction | `eye_diagram_histogram_add_sample()` |
| 2 | Eye Height/Width Measurement | `eye_diagram_eye_height()`, `eye_diagram_eye_width()` |
| 3 | Q-factor from Eye | `eye_diagram_q_factor()` |
| 4 | Rise/Fall Time Measurement | `eye_diagram_rise_time()`, `eye_diagram_fall_time()` |
| 5 | Extinction Ratio | `eye_diagram_extinction_ratio()` |
| 6 | Eye Mask Compliance | `eye_diagram_mask_test()` |
| 7 | TIE Computation | `jitter_tie_compute()` |
| 8 | Period/Cycle-Cycle Jitter | `jitter_period_compute()`, `jitter_cycle_to_cycle_compute()` |
| 9 | Jitter Histogram | `jitter_histogram_build()` |
| 10 | BER Measurement | `ber_test_compare()` |
| 11 | Bathtub Curve | `ber_bathtub_curve_build()` |
| 12 | BER Confidence Intervals | `ber_confidence_interval()` |
| 13 | PRBS Pattern Generation | `prbs_generate_bits()` |
| 14 | Equivalent-Time Sampling | `si_meas_equivalent_time_sample()` |

## L3: Mathematical Structures (Complete ✅)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Gaussian PDF for Jitter | `jitter_pdf_gaussian()` |
| 2 | Dual-Dirac Model (convolution) | `jitter_sep_dual_dirac()` |
| 3 | Error Function (erfc) | `ber_erfc()` (system math lib) |
| 4 | Inverse erfc (erfcinv) | `ber_erfcinv()` (Newton) |
| 5 | LFSR over GF(2) | `prbs_next_bit()` |
| 6 | Jitter Spectrum (autocorrelation) | `jitter_sep_spectral()` |
| 7 | Pattern-Dependent Statistics | `pattern_extract_stats()` |
| 8 | ISI Kernel (convolution) | `pattern_isi_kernel()` |

## L4: Fundamental Laws (Complete ✅)

| # | Law/Theorem | Formula | Verification |
|---|------------|---------|-------------|
| 1 | BER-Q Relationship | BER = 0.5·erfc(Q/√2) | `ber_q_to_ber()` / test_erfc_values PASS |
| 2 | Inverse BER-Q | Q = √2·erfcinv(2·BER) | `ber_ber_to_q()` / round-trip test PASS |
| 3 | Dual-Dirac TJ Formula | TJ(BER) = 2·Q_BER·σ_RJ + DJ_δδ | `jitter_tj_at_ber()` / test PASS |
| 4 | BER Confidence Bound | N ≥ -ln(1-CL)/BER | `ber_required_bits()` / test PASS |
| 5 | Eye Q-factor Definition | Q = (μ₁-μ₀)/(σ₁+σ₀) | `eye_diagram_q_factor()` / test PASS |
| 6 | Bathtub Curve Symmetry | BER(-t) = BER(t) | Lean: `bathtub_symmetry` |
| 7 | TJ ≥ DJ | TJ ≥ DJ for all BER | Lean: `tj_ge_dj` |
| 8 | PRBS Period Formula | period = 2^n-1 | Lean: `prbs_period_formula` |

## L5: Algorithms (Complete ✅)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Eye Diagram 2D Histogram | `eye_diagram_histogram_add_sample()` |
| 2 | Q-factor Extraction from Eye | `eye_diagram_q_factor()` |
| 3 | Ray-Casting Mask Test | `eye_diagram_mask_test()` |
| 4 | erfc via System Math Lib | `ber_erfc()` |
| 5 | erfcinv via Newton's Method | `ber_erfcinv()` |
| 6 | Bathtub Curve CDF Construction | `ber_bathtub_curve_build()` |
| 7 | Bathtub Curve Extrapolation | `ber_bathtub_extrapolate()` |
| 8 | Wilson Score Confidence Interval | `ber_confidence_interval()` |
| 9 | Dual-Dirac Jitter Separation | `jitter_sep_dual_dirac()` |
| 10 | Spectral PJ Detection | `jitter_sep_spectral()` |
| 11 | Tail-Fit RJ Estimation | `jitter_sep_tail_fit()` |
| 12 | Pattern-Based DDJ Extraction | `jitter_sep_ddj_by_pattern()` |
| 13 | Median-Track DDJ Filter | `jitter_sep_median_track()` |
| 14 | CDF Fitting (KS optimization) | `jitter_sep_cdf_fit()` |
| 15 | PRBS LFSR (Galois) | `prbs_generate_bits()` |
| 16 | ISI Kernel Estimation | `pattern_isi_kernel()` |
| 17 | Run-Length Analysis | `pattern_run_length_analysis()` |

## L6: Canonical Problems (Complete ✅)

| # | Problem | Implementation |
|---|---------|---------------|
| 1 | Complete Eye Diagram for PRBS Data | `eye_diagram_compute()` + examples/ |
| 2 | Full Jitter Decomposition (RJ+DJ) | `jitter_decompose()` |
| 3 | Bathtub Curve → BER=1e-15 Extrapolation | `ber_bathtub_extrapolate()` |
| 4 | PCIe 3.0 Eye Mask Compliance | `eye_diagram_mask_create("PCIe3")` |
| 5 | Complete SI Measurement Flow | `si_meas_complete_eye/jitter/ber()` |
| 6 | Jitter Decomposition Self-Consistency | `jitter_verify_decomposition()` |

## L7: Applications (Partial+ ⚠️)

| # | Application | File |
|---|------------|------|
| 1 | PCIe 3.0 Compliance Test | `examples/example_pcie_compliance.c` |
| 2 | Jitter Decomposition + Bathtub | `examples/example_jitter_ber.c` |

## L8: Advanced Topics (Partial+ ⚠️)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Tail-Fit RJ (advanced) | `jitter_sep_tail_fit()` |
| 2 | CDF Fitting Method | `jitter_sep_cdf_fit()` |
| 3 | Spectral PJ Separation | `jitter_sep_spectral()` |
| 4 | Autocorrelation PJ Detection | `jitter_sep_pj_autocorr()` |

## L9: Research Frontiers (Partial ⚠️)

| # | Topic | Status |
|---|-------|--------|
| 1 | 112G/224G PAM4 Eye Testing | Documented in gap-report |
| 2 | Machine Learning BER Prediction | Documented in gap-report |

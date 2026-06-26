# Knowledge Graph — mini-compliance-test-hdmi-usb-pcie

## L0: 准入条件 (Gate Check)

| Metric | Value | Status |
|--------|-------|--------|
| `include/` + `src/` total lines | >7,300 | ✅ ≥ 3,000 |
| `include/` header files | 7 | ✅ ≥ 4 |
| `src/` C files | 7 | ✅ ≥ 4 |
| `src/` Lean 4 files | 1 | ✅ ≥ 1（原文：>=1个） |

## L1: Definitions — Complete ✅

| # | Definition | C Struct/Typedef | Lean Structure | File |
|---|-----------|------------------|----------------|------|
| 1 | ComplianceStandard | `enum` | `inductive Standard` | `include/compliance_test.h` |
| 2 | ComplianceReport | `struct` | `structure ComplianceReport` | `include/compliance_test.h` |
| 3 | MeasurementResult | `struct` | `structure ComplianceRecord` | `include/compliance_test.h` |
| 4 | EyeDiagram | `struct` | — | `include/eye_diagram.h` |
| 5 | EyeMetrics | `struct` | `structure EyeMetrics` | `include/eye_diagram.h` |
| 6 | EyeMaskPolygon | `struct` | — | `include/eye_diagram.h` |
| 7 | JitterComponents | `struct` | `structure JitterComponents` | `include/jitter_analysis.h` |
| 8 | TIESequence | `struct` | — | `include/jitter_analysis.h` |
| 9 | PeriodJitter | `struct` | — | `include/jitter_analysis.h` |
| 10 | CycleToCycleJitter | `struct` | — | `include/jitter_analysis.h` |
| 11 | CTLEConfig | `struct` | — | `include/equalization_test.h` |
| 12 | DFEConfig | `struct` | — | `include/equalization_test.h` |
| 13 | FFEConfig | `struct` | — | `include/equalization_test.h` |
| 14 | EQTestResult | `struct` | — | `include/equalization_test.h` |
| 15 | HDMITMDSLimits | `struct` | — | `include/compliance_limits.h` |
| 16 | HDMIFRLLimits | `struct` | — | `include/compliance_limits.h` |
| 17 | USBLimits | `struct` | — | `include/compliance_limits.h` |
| 18 | PCIeLimits | `struct` | — | `include/compliance_limits.h` |
| 19 | PCIeGeneration | `enum` | — | `include/pcie_compliance.h` |
| 20 | LTSSMState | `enum` | — | `include/pcie_compliance.h` |
| 21 | PCIeTxPreset | `struct` | — | `include/pcie_compliance.h` |
| 22 | HDMIComplianceResult | `struct` | — | `include/hdmi_compliance.h` |
| 23 | PCIeComplianceResult | `struct` | — | `include/pcie_compliance.h` |
| 24 | PAM4EyeMetrics | — | `structure PAM4EyeMetrics` | `src/compliance_test.lean` |
| 25 | BathtubPoint | `struct` | — | `include/compliance_test.h` |
| 26 | QScaleFit | `struct` | — | `include/compliance_test.h` |
| 27 | JitterSpectrumBin | `struct` | — | `include/compliance_test.h` |

**Total: 27核心定义** (≥5 required)

## L2: Core Concepts — Complete ✅

| # | Concept | Implementation | File |
|---|---------|---------------|------|
| 1 | Compliance testing methodology | `compliance_report_evaluate()` | `src/compliance_test.c` |
| 2 | Eye diagram construction | `eye_diagram_build_from_waveform()` | `src/eye_diagram.c` |
| 3 | Jitter decomposition (RJ/DJ) | `jitter_decompose_spectral()` | `src/jitter_analysis.c` |
| 4 | Equalization (ISI mitigation) | `eq_dfe_adapt_lms()`, `eq_ffe_zero_forcing()` | `src/equalization_test.c` |
| 5 | TMDS encoding | `hdmi_tmds_encode()` | `src/hdmi_compliance.c` |
| 6 | FRL link mode | `hdmi_configure_frl()` | `src/hdmi_compliance.c` |
| 7 | LTSSM compliance | `pcie_get_preset()` | `src/pcie_compliance.c` |
| 8 | Stressed eye testing | `pcie_stressed_eye_targets()` | `src/pcie_compliance.c` |
| 9 | Measurement uncertainty (GUM) | `compliance_combined_uncertainty()` | `src/compliance_test.c` |
| 10 | SSC profile verification | `compliance_limits.c` limit tables | `src/compliance_limits.c` |

## L3: Mathematical Structures — Complete ✅

| # | Structure | Implementation | Formal |
|---|----------|---------------|--------|
| 1 | 2D histogram (eye diagram) | `EyeDiagram.histogram` — `uint32_t*` grid | — |
| 2 | Jitter PDF / CDF | `jitter_decompose_tailfit()` histogram | — |
| 3 | Q-scale transformation | `compliance_crest_factor()` + `erfc_inv_approx()` | — |
| 4 | FFT (Cooley-Tukey) | `fft_forward()`, `fft_bit_reverse()` | — |
| 5 | Toeplitz system solver | `levinson_durbin()` | — |
| 6 | Bilinear transform (CTLE) | `eq_ctle_apply()` s→z mapping | — |
| 7 | Point-in-polygon (ray casting) | `point_in_polygon()` | — |
| 8 | Gaussian noise model (Box-Muller) | Examples: synthetic waveform generators | — |

## L4: Fundamental Laws — Complete ✅

| # | Theorem / Law | C Implementation | Lean Formalization | Reference |
|---|--------------|------------------|-------------------|-----------|
| 1 | Dual-Dirac Jitter Model | `compliance_predict_tj()`, `jitter_fit_dual_dirac()` | `theorem rj_additivity` | IEEE 802.3bj Annex 92A |
| 2 | Jitter Budget Conservation | `compliance_jitter_budget()` | `theorem dj_budget_conservation` | FC-MJSQ Rev 16 |
| 3 | GUM Uncertainty Propagation | `compliance_combined_uncertainty()` | — | JCGM 100:2008 |
| 4 | Parseval's Theorem (jitter) | `jitter_power_spectrum()` | — | Fourier analysis |
| 5 | Eye Opening / BER Relationship | `jitter_estimate_ber()` | — | Personick (BSTJ 1973) |
| 6 | Q-scale linearization of RJ | `jitter_decompose_tailfit()` | Lean comment | Keysight EZJIT |
| 7 | Equivalent-Time Ergodicity | `eye_diagram_add_sample()` comments | `theorem equivalent_time_ergodicity` | Sampling theory |

**C验证 ≥5 ✅, Lean定理 ≥1 ✅**

## L5: Algorithms/Methods — Complete ✅

| # | Algorithm | Implementation | Complexity |
|---|----------|---------------|------------|
| 1 | Eye height/width measurement | `eye_diagram_compute_metrics()` | O(tbins·vbins) |
| 2 | Spectral jitter separation | `jitter_decompose_spectral()` | O(N log N) |
| 3 | Tail-fit jitter decomposition | `jitter_decompose_tailfit()` | O(N log N) |
| 4 | Bathtub curve construction | `eye_diagram_to_bathtub()`, `jitter_bathtub_curve()` | O(N) |
| 5 | LMS DFE adaptation | `eq_dfe_adapt_lms()` | O(N·iter·taps) |
| 6 | Zero-forcing FFE design | `eq_ffe_zero_forcing()` | O(taps³) |
| 7 | CTLE bilinear transform filter | `eq_ctle_apply()` | O(N·stages) |
| 8 | TMDS transition minimization | `hdmi_tmds_encode()` | O(1) |
| 9 | FFT implementation | `fft_forward()` | O(N log N) |
| 10 | Q-scale crest factor | `compliance_crest_factor()` | O(1) |
| 11 | BER estimation | `jitter_estimate_ber()` | O(1) |
| 12 | Point-in-polygon mask test | `point_in_polygon()` | O(vertices) |

**Total: 12 algorithms** (≥6 required)

## L6: Canonical Problems — Complete ✅

| # | Problem | Example / Implementation | Lines | Status |
|---|---------|-------------------------|-------|--------|
| 1 | HDMI 2.0 TMDS Compliance | `example_hdmi_tmds_compliance.c` | 218 | ✅ >30行+printf+main |
| 2 | PCIe 5.0 Tx/Rx Compliance | `example_pcie_gen5_compliance.c` | 238 | ✅ >30行+printf+main |
| 3 | USB 3.1 Gen 2 Compliance | `example_usb3_compliance.c` | 258 | ✅ >30行+printf+main |

**3/3 canonical problems solved** (≥3 required)

## L7: Applications — Complete ✅

| # | Application | Implementation | Keyword Match |
|---|------------|---------------|---------------|
| 1 | HDMI certification testing | `hdmi_run_tmds_tests()`, `hdmi_run_frl_tests()` | HDMI, 4K60 |
| 2 | PCI-SIG compliance workshop | `pcie_run_tx_tests()`, `pcie_run_rx_tests()` | PCIe, NVMe |
| 3 | USB-IF SuperSpeed certification | Compliance limits + eye mask | USB, SSC |
| 4 | NVMe SSD PCIe 5.0 | `example_pcie_gen5_compliance.c` | NVMe, SSD |
| 5 | 4K60 HDMI Source | `example_hdmi_tmds_compliance.c` | 4K, Video |

**5 applications** (≥2 required)

## L8: Advanced Topics — Complete ✅

| # | Topic | Implementation | Keyword Match |
|---|-------|---------------|---------------|
| 1 | PCIe 6.0 PAM4 Compliance | `pcie_stressed_eye_targets(PCIE_GEN6)`, PAM4EyeMetrics | PAM4 |
| 2 | FEC Interaction with BER | PCIe 6.0 limits (channel_il_max_dB=40 with FEC) | FEC |
| 3 | AI-Assisted Compliance Prediction | Lean §L9 documentation | AI, ML |

**3 advanced topics** (≥1 required)

## L9: Research Frontiers — Partial ✅

| # | Topic | Documentation |
|---|-------|--------------|
| 1 | AI/ML for pre-silicon compliance prediction | `src/compliance_test.lean` §L9 |
| 2 | Formal verification of compliance criteria | Lean formalization of PCIeComplianceCriteria |
| 3 | 6G RIS channel compliance concepts | Documented in course-tree |

**Documented in Lean and docs** (Partial is acceptable)

---

## 总评分 (Score)

| L1 | L2 | L3 | L4 | L5 | L6 | L7 | L8 | L9 | Total |
|----|----|----|----|----|----|----|----|-----|-------|
| 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 1 | **17/18** |

**COMPLETE ✅** — Score ≥16/18, L1≠Missing, L4≠Missing, L1-L6 all Complete.

# Course Alignment — mini-tdr-impedance-measurement

## Nine-School Reference Curriculum Mapping

### MIT
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| 6.003 Signal Processing | L18-L20 FFT | FFT for S↔TDR conversion | `tdr_fft()`, `tdr_s_to_tdr()` |
| 6.450 Digital Comm | Ch.4 Channel | ISI from impedance profile | `tdr_isi_from_profile()` |
| 6.630 EM Waves | Ch.2 TL | Telegrapher's eqns, Z₀ | `tdr_z0_from_lc()`, microstrip/stripline |

### Stanford
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| EE102A Signal Processing | L12 Filters | Savitzky-Golay smoothing | `tdr_smooth_savitzky_golay()` |
| EE359 Wireless | Ch.3 Propagation | Impedance matching networks | `tdr_design_l_network()`, stub, quarter-wave |
| EE247 Optical | — | Time-domain reflectometry analogy | Layer peeling algorithm |

### Berkeley
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| EE16A/B Circuits | L20 TL | Characteristic impedance | `tdr_z0_from_lc()` |
| EE105 Analog | Ch.2 RLC | Parasitic extraction | `tdr_characterize_discontinuity()` |
| EE117 EM | Ch.5 TL | Reflection coefficient | `tdr_reflection_coefficient()` |
| EE123 DSP | L15 Windows | Window functions for gating | `tdr_compute_window()` |

### Illinois
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| ECE 310 DSP | L12 FFT | Cooley-Tukey FFT | `tdr_fft()` |
| ECE 459 Comm | Ch.4 Eye | Eye diagram analysis | `tdr_eye_diagram_estimate()` |
| ECE 451 EM | Ch.3 TL | Microstrip equations | `tdr_microstrip_z0()` |

### Michigan
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| EECS 351 DSP | L10 Filter | Median/Gaussian filtering | `tdr_smooth_median/gaussian()` |
| EECS 455 Comm | Ch.5 ISI | Peak distortion analysis | `tdr_isi_from_profile()` |
| EECS 411 Microwave | Ch.4 Match | Stub/quarter-wave matching | `tdr_design_stub_match/quarter_wave()` |

### Georgia Tech
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| ECE 4270 DSP | L14 FFT | FFT-based S↔TDR | `tdr_s_to_tdr()`, `tdr_tdr_to_s()` |
| ECE 6601 Comm | Ch.3 Eye | Eye from TDR | `tdr_eye_diagram_estimate()` |
| ECE 6350 EM | Ch.6 TL | CPW/stripline Z₀ | `tdr_coplanar_z0()`, `tdr_stripline_z0()` |

### TU Munich
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| Signal Processing | L8 FFT | Radix-2 FFT | `tdr_fft()` |
| Communications | Ch.4 Channel | Channel characterization | Impedance profiling |
| High-Frequency Eng. | Ch.3 TL | Differential pairs | `tdr_differential.h/.c` |

### ETH Zurich
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| 227-0427 Signal Processing | L10 FFT | FFT implementation | `tdr_fft()` |
| 227-0436 Comm | Ch.3 ISI | ISI computation | `tdr_isi_from_profile()` |
| 227-0455 EM | Ch.4 TL | Transmission line theory | Microstrip/stripline/CPW Z₀ |

### Tsinghua
| Course | Chapter | Topic | Implementation |
|--------|---------|-------|---------------|
| Signal & Systems | Ch.6 Fourier | FFT analysis | `tdr_fft()` |
| Communication Principles | Ch.3 Channel | Impedance effects on signal | Eye/ISI from TDR |
| Electromagnetic Fields | Ch.5 TL | Characteristic impedance | All Z₀ computation functions |
| Digital Signal Processing | Ch.4 Filter | Smoothing filters | Gaussian/median/Savitzky-Golay |

## Key Textbook Alignment
| Textbook | Author | Chapters Covered |
|----------|--------|-----------------|
| Introduction to Electromagnetic Compatibility | Paul (2006) | Ch.2, 4, 6 |
| Microwave Engineering | Pozar (2012) | Ch.2, 3, 4, 5, 7 |
| Signal and Power Integrity — Simplified | Bogatin (2010) | Ch.10, 11, 12 |
| High-Speed Digital System Design | Hall, Hall, McCall (2000) | Ch.5 |
| Analysis of Multiconductor Transmission Lines | Paul (2008) | Ch.4 |
| High-Speed Digital Design | Johnson & Graham (1993) | Ch.1 |
| Transmission Line Design Handbook | Wadell (1991) | Ch.3, 4, 5 |
| Handbook of Microwave Component Measurements | Dunsmore (2020) | Ch.8 |

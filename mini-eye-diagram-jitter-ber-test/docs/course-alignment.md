# Course Alignment — mini-eye-diagram-jitter-ber-test

Nine-school graduate course mapping for eye diagram, jitter, and BER testing.

| School | Course | Relevant Topics | Module Coverage |
|--------|--------|----------------|-----------------|
| **MIT** | 6.450 Digital Communications | BER, Q-factor, error probability | `ber_test.c` — BER-Q conversion, confidence intervals |
| **Stanford** | EE359 Wireless Communications | Signal quality metrics, SNR/BER | `eye_diagram.c` — Q-factor, SNR from eye |
| **Berkeley** | EE123 Digital Signal Processing | Spectral estimation, jitter spectrum | `jitter_separation.c` — spectral PJ, autocorrelation |
| **Illinois** | ECE 459 Communications | Digital transmission, ISI | `pattern_analysis.c` — ISI kernel, DDJ |
| **Michigan** | EECS 455 Communications | Modulation quality, eye diagrams | `eye_diagram.c` — full eye analysis |
| **Georgia Tech** | ECE 6601 Communications | System-level BER testing | `si_measurement.c` — complete measurement flow |
| **TU Munich** | High-Frequency Engineering | Signal integrity, jitter | `jitter_analysis.c` — TIE, jitter decomposition |
| **ETH** | 227-0436 Communications | Channel measurement, BER | `ber_test.c` — bathtub curve, extrapolation |
| **Tsinghua** | 通信原理 (Communication Principles) | Digital baseband, eye patterns | All modules |

## Key Textbook Alignment

| Textbook | Author | Topics | Module Files |
|----------|--------|--------|-------------|
| Digital Communications | Proakis & Salehi (2008) | Chap 4: BER, Q-factor | `ber_test.c` |
| Jitter, Noise, and Signal Integrity | Li (2008) | Chaps 2-5: Jitter classification, Dual-Dirac | `jitter_analysis.c`, `jitter_separation.c` |
| Digital Communications Test & Measurement | Derickson & Muller (2008) | Chap 8: Eye diagrams, Chap 4: Q-factor | `eye_diagram.c`, `ber_test.c` |
| Fiber-Optic Communication Systems | Agrawal (2021) | Chap 5: BER, Q-factor, extinction ratio | `eye_diagram.c` |
| Microelectronic Circuits | Sedra & Smith (2020) | Chap 1: Rise/fall time, pulse parameters | `eye_diagram.c` |

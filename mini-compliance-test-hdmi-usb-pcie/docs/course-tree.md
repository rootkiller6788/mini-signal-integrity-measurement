# Course Dependency Tree — mini-compliance-test-hdmi-usb-pcie

## Prerequisites (本模块依赖的前置模块)

```
mini-compliance-test-hdmi-usb-pcie
├── 0. mini-signal-system-theory        (Fourier/Laplace, convolution)
├── 2. mini-analog-electronics          (CTLE circuit design)
├── 3. mini-digital-electronics         (NRZ/PAM4 signaling)
├── 5. mini-communication-principle     (BER, equalization theory)
├── 6. mini-digital-signal-process       (FFT, filter design)
├── 7. mini-electromagnetic-wave        (S-parameters, transmission lines)
├── 11. mini-wireless-mobile-comm        (ISI, multipath)
├── 18. mini-emc-signal-integrity        (Signal integrity fundamentals)
│   ├── mini-eye-diagram-jitter-ber-test (Eye diagram, jitter basics)
│   ├── mini-s-parameter-si-extraction   (S-parameter measurement)
│   ├── mini-tdr-impedance-measurement   (TDR impedance)
│   ├── mini-crosstalk-near-far-end      (Crosstalk analysis)
│   ├── mini-clock-jitter-phase-noise    (Clock jitter)
│   └── mini-power-integrity-pdn         (PDN impedance)
└── 19. mini-electronic-mfg-test         (Test methodology)
```

## Dependents (依赖本模块的后续模块)

```
(Advanced signal integrity, compliance automation)
```

## Conceptual Dependency Map

```
Signal Theory ──→ Jitter Analysis ──→ Compliance Testing
    │                                      │
    ├── Fourier Transform ──→ Spectral RJ/PJ separation
    ├── Convolution      ──→ FFE/DFE equalizer design
    ├── Probability      ──→ PDF/CDF fitting, Dual-Dirac
    └── Sampling Theory  ──→ Equivalent-time eye diagram

EM Theory ──→ Channel Modeling ──→ Compliance Testing
    │
    ├── S-Parameters ──→ Channel insertion loss limits
    └── TDR/Z₀      ──→ Impedance compliance

Communications ──→ BER Theory ──→ Compliance Testing
    │
    ├── ISI Theory    ──→ Eye diagram analysis
    ├── Equalization  ──→ CTLE/DFE/FFE compliance
    └── Error Control ──→ FEC (PCIe 6.0, HDMI FRL)
```

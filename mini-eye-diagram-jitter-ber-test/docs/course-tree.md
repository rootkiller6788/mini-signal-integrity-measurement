# Course Dependency Tree — mini-eye-diagram-jitter-ber-test

Prerequisite knowledge and dependencies for this module.

## Prerequisites

```
mini-eye-diagram-jitter-ber-test
├── Probability & Statistics
│   ├── Gaussian (Normal) Distribution
│   ├── Confidence Intervals
│   ├── CDF and PDF
│   └── Kolmogorov-Smirnov Test
├── Signals & Systems
│   ├── Time/Frequency Domain
│   ├── Autocorrelation
│   └── FFT (for spectral jitter analysis)
├── Digital Communications
│   ├── Baseband Signaling (NRZ)
│   ├── Bit Error Rate (BER)
│   ├── Inter-Symbol Interference (ISI)
│   └── PRBS Patterns (LFSR)
├── Measurement Theory
│   ├── Sampling Theory (Nyquist)
│   ├── Equivalent-Time Sampling
│   └── Trigger Jitter
└── Signal Integrity
    ├── Eye Diagrams
    ├── Jitter Classification
    ├── Mask Testing
    └── Dual-Dirac Model
```

## Dependents (modules that need this knowledge)

```
mini-eye-diagram-jitter-ber-test
└──→ mini-compliance-test-hdmi-usb-pcie
└──→ mini-crosstalk-near-far-end-measure
└──→ mini-power-integrity-pdn-impedance
└──→ mini-s-parameter-si-extraction
└──→ mini-tdr-impedance-measurement
```

## Knowledge Flow

1. **Probability** → BER confidence, jitter PDF, erf/erfc
2. **Digital Comm** → NRZ signaling, PRBS, ISI
3. **Measurement** → Sampling, trigger, equivalent-time
4. **Signal Integrity** → Eye diagram, jitter, bathtub curve
5. **Advanced** → Dual-Dirac, jitter separation, extrapolation

## L9 Research Frontiers

- 112G/224G PAM4 SerDes testing
- Machine learning for BER prediction
- Quantum-limited optical BER testing

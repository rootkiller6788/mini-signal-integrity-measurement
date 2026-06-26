# Course Tree — Clock Jitter & Phase Noise Measurement

## Prerequisites

```
Signal Processing (Fourier/FFT)
  └── Communications Theory (BER, SNR)
        └── Clock Jitter Measurement
              ├── Time-Domain Methods
              │     ├── Period/TIE/C2C (ITU-T G.810)
              │     ├── Histogram (Scott's rule)
              │     ├── Tail-fit (MJSQ)
              │     └── Bathtub curve
              ├── Frequency-Domain Methods
              │     ├── Leeson equation (1966)
              │     ├── Hajimiri-Lee model (1998)
              │     └── Phase noise to jitter
              ├── Stability Analysis
              │     ├── Allan variance (1966)
              │     └── Modified Allan/Hadamard
              └── System Applications
                    ├── PLL noise modeling
                    ├── Interface compliance
                    └── Jitter budget analysis
```

## Dependencies

- **Signal Processing**: FFT, filtering, spectral analysis
- **Probability/Statistics**: Gaussian, erfc, hypothesis testing
- **Circuit Theory**: Oscillator Q, thermal noise
- **Control Theory**: PLL transfer functions, stability

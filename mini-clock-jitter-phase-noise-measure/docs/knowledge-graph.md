# Knowledge Graph — Clock Jitter & Phase Noise Measurement

## L1: Definitions
- **Jitter types**: Period, Cycle-to-Cycle, TIE, N-Period, Half-Period, Long-Term, Phase, Timing, Periodic
- **Jitter components**: TJ, RJ, DJ, PJ, DDJ, DCD, BUJ, ISI, SJ
- **Phase noise**: SSB L(f), DSB S_phi(f), AM/PM, Residual, Additive, Absolute
- **Slope regions**: Random Walk FM (f^-4), Flicker FM (f^-3), White FM (f^-2), Flicker PM (f^-1), White PM (f^0)
- **Oscillator types**: XO, TCXO, OCXO, VCXO, SAW, LC VCO, Ring, RC, MEMS, Rubidium
- **Measurement instruments**: Real-time scope, Sampling scope, PN Analyzer, Spectrum Analyzer, TIA, BERT, VNA

## L2: Core Concepts
- Jitter/phase noise duality (time/frequency domain)
- Dual-Dirac jitter model
- Phase noise integration to RMS jitter
- Leeson's oscillator phase noise model
- PLL noise transfer (low-pass ref, high-pass VCO)
- Jitter amplification in PLLs
- Bathtub curve and BER extrapolation
- Jitter spectrum analysis

## L3: Mathematical Structures
- FFT/Radix-2 Cooley-Tukey algorithm
- Erfc/Erfcinv approximations (Abramowitz & Stegun, Giles)
- Gaussian PDF for RJ
- Trapezoidal numerical integration
- Scott's rule for histogram bin width
- Log-log slope analysis for Allan variance
- Two-pass variance computation
- Sliding window accumulation

## L4: Fundamental Laws
- Leeson's equation (1966): oscillator phase noise
- Dual-Dirac jitter bound: TJ(BER) = DJ + alpha * RJ
- Parseval relation: RMS jitter from phase noise integration
- Wiener-Khinchin theorem for phase noise
- Crest factor monotonicity with BER
- Allan variance: stationarity and noise identification

## L5: Algorithms/Methods
- Period/TIE/C2C measurement algorithms
- FFT-based jitter spectrum computation
- Tail-fit Gaussian decomposition (MJSQ standard)
- Bathtub curve construction
- Q-scale extrapolation
- Phase noise power-law fitting
- Allan variance (standard, overlapping, modified, Hadamard)
- PLL noise prediction and optimization
- Spur identification
- Outlier removal

## L6: Canonical Problems
- PCIe Gen5/Gen6 reference clock jitter budget
- USB4/Thunderbolt clock jitter compliance
- 100GbE CAUI-4 jitter specification
- DDR5 clock jitter analysis
- JESD204B/C clocking requirements
- Oscillator phase noise characterization (OCXO, TCXO, LC VCO)
- PLL loop bandwidth optimization

## L7: Applications
- 16 interface standards (PCIe, USB, Ethernet, DDR5, HDMI, DisplayPort, etc.)
- 5G NR clock phase noise mask
- GPS disciplined oscillator stability
- High-speed serial link jitter budget
- Power supply induced jitter (PSIJ)
- Clock buffer cascading jitter peaking

## L8: Advanced Topics
- Bayesian jitter estimation
- Monte Carlo convergence analysis
- Time-varying phase noise
- Allan variance noise identification (6 noise types)
- Q-scale transformation
- Jitter correlation length analysis

## L9: Research Frontiers
- Quantum-limited phase noise measurement
- 6G THz communication clocking
- Semantic jitter analysis

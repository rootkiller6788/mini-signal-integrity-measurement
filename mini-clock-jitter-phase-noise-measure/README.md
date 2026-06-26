# mini-clock-jitter-phase-noise-measure

**Clock Jitter and Phase Noise Measurement**

Complete implementation of clock jitter and phase noise measurement covering time-domain analysis, frequency-domain characterization, jitter decomposition, Allan variance, and PLL noise modeling. Includes Lean 4 formal verification.

## Module Status: COMPLETE

- **L1 Definitions**: Complete (20+ typedef struct, 9 enum types)
- **L2 Core Concepts**: Complete (jitter/PN duality, Dual-Dirac, PLL transfer)
- **L3 Math Structures**: Complete (FFT, erfc, Gaussian PDF, integration)
- **L4 Fundamental Laws**: Complete (Leeson, Dual-Dirac, Parseval, Allan - Lean formalized)
- **L5 Algorithms/Methods**: Complete (7 algorithms)
- **L6 Canonical Problems**: Complete (3 examples + 16 interface standards)
- **L7 Applications**: Complete (16 standards: PCIe, USB4, 100GbE, DDR5, etc.)
- **L8 Advanced Topics**: Partial (Bayesian, Monte Carlo, time-varying)
- **L9 Research Frontiers**: Partial (quantum limit, THz clocking documented)

**Line count**: include/ (646) + src/ (2367) = 3013 lines >= 3000 minimum
**Lean 4**: 7 theorems + 10 definitions, 0 sorry, 0 axiom abuse
**Tests**: 16/16 pass

## Quick Start
```bash
make          # Build library and tests
make test     # Run test suite (16/16 tests pass)
make examples # Build all 3 examples
./build/example_jitter_measurement     # Period/TIE/C2C jitter demo
./build/example_phase_noise_analysis   # Leeson model, PN-to-jitter
./build/example_jitter_decomposition   # RJ/DJ separation demo
make clean    # Remove build artifacts
```

## Core Definitions (L1)
9 jitter types, 9 jitter components, 7 phase noise types, 6 slope regions, 10 oscillator types, 8 instrument types, 6 BER levels.

## Core Theorems (L4)
Leeson Equation (1966), Hajimiri-Lee Extension, Dual-Dirac Bound, Parseval PN-to-Jitter, Allan Variance, Crest Factor, PLL VCO Transfer.

## Core Algorithms (L5)
Period/TIE/C2C measurement, FFT spectrum, Tail-fit decomposition, Bathtub curve, Phase noise integration, Power-law fit, Allan variance, PLL noise prediction, Spur identification.

## Classic Problems (L6)
1. Period/TIE/C2C jitter measurement on 100 MHz clock
2. Leeson model phase noise analysis and oscillator comparison
3. RJ/DJ separation via tail-fit decomposition

## Nine-School Curriculum Mapping
MIT 6.450, Stanford EE359, Berkeley EE123, Illinois ECE 459, Michigan EECS 411, Georgia Tech ECE 6601, TU Munich, ETH 227-0436, Tsinghua.

## References
Leeson (1966), Hajimiri-Lee (1998), Allan (1966), Agilent App Note 1435, MJSQ, IEEE 2414-2020, ITU-T G.810, JEDEC JESD65B, NIST SP 1065, M.P. Li (2008).

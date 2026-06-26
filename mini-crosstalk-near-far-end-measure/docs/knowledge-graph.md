# Knowledge Graph - mini-crosstalk-near-far-end-measure

## L1: Definitions (Complete)
15 struct definitions covering NEXT, FEXT, PUL parameters, coupling coeffs,
mode impedances, S-parameter matrices, TDR waveforms, eye metrics, and
measurement configurations. See crosstalk_defs.h for all definitions.

## L2: Core Concepts (Complete)
10 concepts: capacitive/inductive coupling, even/odd mode propagation,
velocity mismatch, forward vs backward crosstalk, modal transformation,
differential TDR, mode conversion, time-frequency duality.

## L3: Mathematical Structures (Complete)
9 structures: Telegrapher equations, eigenvalue decomposition, S/T-param
conversion, ABCD cascade, impedance/admittance matrices, mixed-mode conversion.

## L4: Fundamental Laws (Complete)
7 theorems: Reciprocity (S_ij=S_ji), Passivity (sum|S|^2<=1), Superposition,
Homogeneous FEXT=0, Coupling coeff bounds, Z_even>Z_odd, Causality.

## L5: Algorithms (Complete)
17 algorithms: S4P simulation, ICN, PSNEXT/PSFEXT, FFT/IFFT, de-embedding,
TRL calibration, Touchstone I/O, interpolation, TDR processing.

## L6: Canonical Problems (Complete)
4 examples: microstrip sweep, PCIe budget, TDR crosstalk, differential crosstalk.

## L7: Applications (Complete)
3 applications: PCIe Gen1-6 limits, IEEE 802.3 limits, ICN per 802.3bj.

## L8: Advanced Topics (Partial)
Mixed-mode S-params implemented. Monte Carlo, Bayesian, PAM4 documented.

## L9: Research Frontiers (Partial)
112G PAM4, AI crosstalk cancellation, quantum interconnect crosstalk documented.

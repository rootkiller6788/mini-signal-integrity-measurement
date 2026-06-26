# Knowledge Graph — mini-power-integrity-pdn-impedance

## L1: Definitions ✅ Complete
- Zpdn: PDN impedance Z(f) = V(f)/I(f)
- Ztarget: Maximum allowable impedance Zt = dV/dI
- ESR: Equivalent Series Resistance
- ESL: Equivalent Series Inductance
- SRF: Self-Resonance Frequency = 1/(2*PI*sqrt(ESL*C))
- complex_z_t: Complex impedance (R + jX)
- plane_pair_t: Power-ground plane pair
- real_cap_t: Real capacitor RLC model
- vrm_model_t: Voltage Regulator Module model
- pdn_system_t: Complete PDN system model (19 struct members)
- decap_bank_t: Decoupling capacitor bank
- via_params_t: Via geometry for inductance calculation

## L2: Core Concepts ✅ Complete
- PDN impedance profile Z(f) from DC to GHz
- Target impedance methodology (Smith/Bogatin)
- Decoupling capacitor bank effect (ESL reduction by 1/N)
- Anti-resonance between parallel capacitors
- VRM feedback bandwidth and impedance transition
- Mounting inductance as limiting factor
- Plane capacitance and spreading inductance
- Self-resonance and impedance minimum

## L3: Math Structures ✅ Complete
- Complex impedance algebra: series, parallel, multiple-parallel
- Admittance method for N-branch parallel (numerically stable)
- RLC series/parallel resonance equations
- Capacitor anti-resonance frequency: f=1/(2*PI*sqrt(L1*C2))
- S-parameter to impedance conversion: Z=25*S21/(1-S21)
- Reflection coefficient: Gamma=(Z-Z0)/(Z+Z0)
- Log-frequency sweep for Bode plot

## L4: Fundamental Laws ✅ Complete
- Ohm's Law in impedance domain: V=IZ
- KVL/KCL for series/parallel combinations
- Ztarget = dV/dI (Smith's criterion)
- Maximum power transfer theorem (applied to PDN)
- DC bias derating law for MLCC capacitors
- SRF = 1/(2*PI*sqrt(ESL*C))
- Skin effect: R_ac ~ sqrt(f)

## L5: Algorithms/Methods ✅ Complete
- 2-port shunt-through VNA measurement algorithm
- Capacitor selection for PDN (greedy, cost-optimized, genetic)
- PDN impedance sweep computation
- Monte Carlo analysis with tolerances
- Resonance and anti-resonance detection
- RLC model extraction from measurement
- Frequency band partitioning for decoupling
- Sensitivity analysis dZ/dC

## L6: Canonical Problems ✅ Complete
- FPGA core PDN design (1.0V, 5A, 5% ripple)
- DDR4 memory PDN (VDD 1.2V, VTT 0.6V)
- Anti-resonance mitigation
- Impedance profile verification against Ztarget
- Voltage droop estimation from transient

## L7: Applications ⚠️ Partial
- FPGA power integrity (example_fpga_pdn.c)
- DDR4 memory power integrity (example_ddr4_pdn.c)
- PDN VNA measurement (example_measurement.c)
- FPGA vendor Ztarget recommendations
- DDR4 multi-rail Ztarget profile

## L8: Advanced Topics ⚠️ Partial
- Embedded capacitance materials and design
- EBG (Electromagnetic Band Gap) structures
- Monte Carlo PDN analysis with tolerances
- Bayesian optimization acquisition function
- TDR (Time Domain Reflectometry) for PDN
- Landside capacitor optimization
- Ferrite bead PDN filtering
- PDN-SI co-design tradeoff
- Cryogenic PDN for quantum computing

## L9: Research Frontiers ⚠️ Partial (documented)
- 3D-IC power delivery with TSVs
- Integrated Voltage Regulators (IVR)
- Wireless power transfer for 3D-IC
- Quantum computing PDN (<100 nV/rtHz)
- Optical power delivery concept
- Superconducting PDN
- GaN power stage PDN (<10 pH ESL)
- Neuromorphic computing event-driven PDN
- Chiplet PDN impedance estimation

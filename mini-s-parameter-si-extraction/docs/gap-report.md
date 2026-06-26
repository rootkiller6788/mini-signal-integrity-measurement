# Gap Report — mini-s-parameter-si-extraction

## Priority 1: Critical Gaps (Must Fix for COMPLETE)

None identified. All L1-L6 coverage is complete.

## Priority 2: Enhancement Areas

### L7 Applications — Currently Partial+
- [ ] Add a complete PCIe Gen5 end-to-end simulation example
- [ ] Add USB4/TBT3 SI analysis pipeline  
- [ ] Add DDR5 write/read eye with DFE equalization
- [ ] Add real measurement data ingestion (VNA .sNp + scope waveform)

### L8 Advanced Topics — Currently Partial+
- [ ] Implement full time-varying channel model
- [ ] Add MLE-based impedance estimation
- [ ] Add Lyapunov-based stability margin analysis for active circuits
- [ ] Implement adaptive equalization (LMS/RLS) for SI recovery
- [ ] Add Markov chain model for burst errors

### L9 Research Frontiers — Currently Partial
- [ ] AI/ML de-embedding: Neural network for fixture parameter extraction
- [ ] 6G RIS: Reconfigurable Intelligent Surface S-parameter model
- [ ] Quantum S-parameters: Quantum scattering matrix theory
- [ ] Semantic SI: Knowledge-enhanced signal integrity prediction
- [ ] Terahertz CMOS S-parameter extraction

## Priority 3: Documentation Gaps

- [ ] Add measurement uncertainty propagation analysis
- [ ] Add comparison of de-embedding methods with quantitative error analysis
- [ ] Add tutorial on VNA calibration for SI measurements

## Known Limitations

1. Touchstone reader supports .s1p through .s9p but assumes MA (magnitude-angle) format
2. N-port Z/S conversion limited to N=2 (full NxN inversion not implemented)
3. TDR layer peeling uses Born approximation (single scattering)
4. No support for differential probe de-embedding
5. ICN computation is simplified (full IEEE 802.3 Annex 93B not implemented)
6. COM computation is approximate (full 93A implementation would be ~2000 lines)
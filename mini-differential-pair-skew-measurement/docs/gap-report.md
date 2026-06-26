# Gap Report ? Differential Pair Skew Measurement

## Identified Gaps

### L8 ? Advanced Topics (1 gap)

| ID | Gap | Priority | Reason |
|----|-----|----------|--------|
| G8.1 | Full TDR instrument deconvolution | Medium | Current `dp_tdr_characterize_instrument()` measures instrument response parameters but does not perform full deconvolution. A Wiener deconvolution or frequency-domain division would be needed for complete instrument de-embedding. |

### L9 ? Research Frontiers (3 gaps, acceptable)

| ID | Gap | Priority | Reason |
|----|-----|----------|--------|
| G9.1 | ML-based skew prediction | Low | L9 is Partial by design per SKILL.md. Neural network models for predicting skew from PCB layout parameters would be a research contribution. |
| G9.2 | Compressed sensing for S-parameter measurement | Low | Sparse frequency sampling could reduce VNA measurement time. Requires implementation of basis pursuit or OMP. |
| G9.3 | Sub-THz (100 GHz+) differential interconnect | Low | Beyond current scope. Would require full-wave EM simulation correlation. |

## Resolved Gaps (from previous audit)

None ? this is the initial build.

## Action Items

### High Priority
- None ? all L1-L7 are Complete.

### Medium Priority
- **G8.1**: Add Wiener deconvolution for TDR instrument de-embedding
  - Function: `dp_tdr_deconvolve_instrument()`
  - Uses FFT-based deconvolution with noise regularization
  - Estimated effort: ~200 lines

### Low Priority
- **G9.1**: ML model for skew prediction (research project)
- **G9.2**: Compressed sensing S-parameter acquisition
- **G9.3**: 6G interconnect characterization

## Gap Summary

- Total gaps: 4
- Critical gaps (L1-L7): **0**
- Acceptable gaps (L8-L9): 4
- Module status: **READY FOR COMPLETE declaration**

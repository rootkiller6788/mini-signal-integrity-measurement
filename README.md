# Mini Signal Integrity Measurement

A collection of **from-scratch, zero-dependency C implementations** of high-speed digital signal integrity (SI) and power integrity (PI) measurement algorithms. Each module maps to MIT, Stanford, and Berkeley graduate-level courses, translating oscilloscopes, VNAs, and TDR instrument workflows into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-clock-jitter-phase-noise-measure](mini-clock-jitter-phase-noise-measure/) | Allan variance, phase noise, jitter types (period, cycle-to-cycle, TIE), oscillator stability, noise-type identification | MIT 6.776, Stanford EE314, Berkeley EE242 |
| [mini-compliance-test-hdmi-usb-pcie](mini-compliance-test-hdmi-usb-pcie/) | HDMI/USB/PCIe physical-layer compliance, eye masks, pass/fail criteria, specification limits, link budget | Stanford EE359, Berkeley EE105, ETH 227-0436 |
| [mini-crosstalk-near-far-end-measure](mini-crosstalk-near-far-end-measure/) | NEXT, FEXT, coupled transmission lines, even/odd mode decomposition, modal analysis, multiconductor TL theory | MIT 6.630, Berkeley EE117, TU Munich HF Engineering |
| [mini-differential-pair-skew-measurement](mini-differential-pair-skew-measurement/) | Intra-pair/inter-pair skew, differential impedance, mode conversion (SCD/SCS), PCIe/USB/HDMI/Ethernet/DDR5 compliance | Stanford EE273, MIT 6.776, Berkeley EE290 |
| [mini-eye-diagram-jitter-ber-test](mini-eye-diagram-jitter-ber-test/) | Eye diagram construction, jitter decomposition (TJ/RJ/DJ), BER extrapolation, bathtub curve, Q-factor | MIT 6.776, Stanford EE379, Berkeley EE225 |
| [mini-power-integrity-pdn-impedance](mini-power-integrity-pdn-impedance/) | PDN impedance profile, Z-target, decoupling capacitor selection, SSN analysis, voltage ripple, plane resonance | MIT 6.776, Stanford EE273, NC State PI Design |
| [mini-s-parameter-si-extraction](mini-s-parameter-si-extraction/) | S-parameter extraction, insertion/return loss, de-embedding (TRL, 2x-Thru, Open-Short), eye diagram from S-params | Stanford EE360, MIT 6.642, UC Irvine EECS 279 |
| [mini-tdr-impedance-measurement](mini-tdr-impedance-measurement/) | Time-Domain Reflectometry, impedance profiling, discontinuity location, SOL/TRL calibration, S-parameter conversion | MIT 6.630, Stanford EE273, Berkeley EE117 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Instrument-to-code mapping** — every module replicates a real T&M instrument workflow (VNA, TDR, real-time scope) in software
- **Industry-standards aligned** — algorithms reference IEEE 370-2020, IEEE 2414-2020, JEDEC JESD65B, PCIe Base Spec, and HDMI/USB compliance test specifications

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-clock-jitter-phase-noise-measure
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-signal-integrity-measurement/
├── mini-clock-jitter-phase-noise-measure/   # Allan variance, phase noise, jitter decomposition
├── mini-compliance-test-hdmi-usb-pcie/      # HDMI/USB/PCIe compliance testing framework
├── mini-crosstalk-near-far-end-measure/     # NEXT/FEXT, coupled transmission lines
├── mini-differential-pair-skew-measurement/ # Intra-pair skew, mode conversion, compliance
├── mini-eye-diagram-jitter-ber-test/        # Eye diagram, jitter decomposition, BER bathtub
├── mini-power-integrity-pdn-impedance/      # PDN impedance, Z-target, SSN, decoupling
├── mini-s-parameter-si-extraction/          # S-parameter extraction, de-embedding, eye from S-params
└── mini-tdr-impedance-measurement/          # TDR impedance profiling, calibration, discontinuity
```

## License

MIT

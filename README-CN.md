# Mini Signal Integrity Measurement（迷你信号完整性测量）

**从零开始、零依赖的 C 语言实现**，涵盖高速数字信号完整性（SI）与电源完整性（PI）测量算法。每个模块对应 MIT、Stanford 和 Berkeley 的研究生课程，将示波器、矢量网络分析仪（VNA）和时域反射计（TDR）等仪器的工作流程转化为可运行的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|-----------|--------|-------------|
| [mini-clock-jitter-phase-noise-measure](mini-clock-jitter-phase-noise-measure/) | Allan 方差、相位噪声、抖动类型（周期抖动、周期间抖动、TIE）、振荡器稳定性、噪声类型识别 | MIT 6.776, Stanford EE314, Berkeley EE242 |
| [mini-compliance-test-hdmi-usb-pcie](mini-compliance-test-hdmi-usb-pcie/) | HDMI/USB/PCIe 物理层合规性测试、眼图模板、通过/失败判定、规范限值、链路预算 | Stanford EE359, Berkeley EE105, ETH 227-0436 |
| [mini-crosstalk-near-far-end-measure](mini-crosstalk-near-far-end-measure/) | 近端/远端串扰（NEXT/FEXT）、耦合传输线、奇偶模分解、模态分析、多导体传输线理论 | MIT 6.630, Berkeley EE117, TU Munich 高频工程 |
| [mini-differential-pair-skew-measurement](mini-differential-pair-skew-measurement/) | 对内/对间偏移、差分阻抗、模式转换（SCD/SCS）、PCIe/USB/HDMI/以太网/DDR5 合规 | Stanford EE273, MIT 6.776, Berkeley EE290 |
| [mini-eye-diagram-jitter-ber-test](mini-eye-diagram-jitter-ber-test/) | 眼图构建、抖动分解（TJ/RJ/DJ）、BER 外推、浴盆曲线、Q 因子 | MIT 6.776, Stanford EE379, Berkeley EE225 |
| [mini-power-integrity-pdn-impedance](mini-power-integrity-pdn-impedance/) | PDN 阻抗曲线、Z-target、去耦电容选型、同步开关噪声（SSN）分析、电压纹波、平面谐振 | MIT 6.776, Stanford EE273, NC State 电源完整性设计 |
| [mini-s-parameter-si-extraction](mini-s-parameter-si-extraction/) | S 参数提取、插入损耗/回波损耗、去嵌（TRL、2x-Thru、Open-Short）、从 S 参数生成眼图 | Stanford EE360, MIT 6.642, UC Irvine EECS 279 |
| [mini-tdr-impedance-measurement](mini-tdr-impedance-measurement/) | 时域反射计（TDR）、阻抗剖面分析、不连续点定位、SOL/TRL 校准、S 参数转换 | MIT 6.630, Stanford EE273, Berkeley EE117 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **仪器到代码的映射** — 每个模块在软件中复现真实测试测量仪器的工作流程（VNA、TDR、实时示波器）
- **对齐工业标准** — 算法参考 IEEE 370-2020、IEEE 2414-2020、JEDEC JESD65B、PCIe Base Spec 以及 HDMI/USB 合规测试规范

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-clock-jitter-phase-noise-measure
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-signal-integrity-measurement/
├── mini-clock-jitter-phase-noise-measure/   # Allan 方差、相位噪声、抖动分解
├── mini-compliance-test-hdmi-usb-pcie/      # HDMI/USB/PCIe 合规性测试框架
├── mini-crosstalk-near-far-end-measure/     # NEXT/FEXT、耦合传输线
├── mini-differential-pair-skew-measurement/ # 对内偏移、模式转换、合规测试
├── mini-eye-diagram-jitter-ber-test/        # 眼图、抖动分解、BER 浴盆曲线
├── mini-power-integrity-pdn-impedance/      # PDN 阻抗、Z-target、SSN、去耦
├── mini-s-parameter-si-extraction/          # S 参数提取、去嵌、从 S 参数生成眼图
└── mini-tdr-impedance-measurement/          # TDR 阻抗剖面、校准、不连续点定位
```

## 许可证

MIT

/**
 * @file dp_skew_compliance.h
 * @brief Differential Pair Compliance Testing Against Industry Standards
 *
 * @module mini-differential-pair-skew-measurement
 * @knowledge L6 Canonical Problems, L7 Applications
 *
 * Implements compliance test procedures for differential pair skew
 * and related parameters against industry standards:
 *   - PCI Express (Gen3/4/5)
 *   - USB 3.2 (Gen1/Gen2)
 *   - HDMI 2.0/2.1
 *   - Ethernet (10GBASE-KR, 25GBASE-KR, 100GBASE-CR4)
 *   - DDR5 / LPDDR5
 *   - SATA Gen3
 *
 * @references
 *   - PCI Express Base Specification, Revision 5.0, 2019
 *   - USB 3.2 Specification, 2017
 *   - HDMI Specification 2.1, 2019
 *   - IEEE Std 802.3-2018, Clauses 72, 93, 136
 *   - JEDEC DDR5 SDRAM Standard, JESD79-5, 2020
 */

#ifndef DP_SKEW_COMPLIANCE_H
#define DP_SKEW_COMPLIANCE_H

#include "dp_skew_defs.h"

/**
 * @brief Get the standard-specific skew limit.
 *
 * Returns the maximum allowed intra-pair skew for a given standard.
 *
 * @param standard   Compliance standard identifier
 * @param skew_max_ps_out Output: maximum allowed skew in ps
 * @return 0 if standard recognized, -1 if unknown
 */
int dp_compliance_get_skew_limit(dp_compliance_std_t standard,
                                  double *skew_max_ps_out);

/**
 * @brief Get the standard-specific differential impedance limits.
 *
 * Returns [Z_min, Z_max] for differential impedance.
 *
 * @param standard     Compliance standard
 * @param z_min_out    Output: min impedance
 * @param z_max_out    Output: max impedance
 * @return 0 on success, -1 if unknown
 */
int dp_compliance_get_impedance_limits(dp_compliance_std_t standard,
                                        double *z_min_out, double *z_max_out);

/**
 * @brief Get the standard-specific insertion loss limit.
 *
 * Returns the maximum allowed insertion loss at the Nyquist frequency
 * (half the data rate). For multi-rate standards, the value corresponds
 * to the highest supported rate.
 *
 * @param standard           Compliance standard
 * @param max_loss_db_out    Output: max insertion loss in dB
 * @param nyquist_freq_out   Output: Nyquist frequency this applies to (GHz)
 * @return 0 on success
 */
int dp_compliance_get_loss_limit(dp_compliance_std_t standard,
                                  double *max_loss_db_out,
                                  double *nyquist_freq_out);

/**
 * @brief Get the standard-specific return loss limit.
 *
 * @param standard      Compliance standard
 * @param rl_min_db_out Output: minimum return loss (as positive dB)
 * @param freq_range_out Output: frequency range specifier (0=DC to Nyquist)
 * @return 0 on success
 */
int dp_compliance_get_return_loss_limit(dp_compliance_std_t standard,
                                         double *rl_min_db_out,
                                         int *freq_range_out);

/**
 * @brief Get the standard-specific mode conversion limit.
 *
 * Returns the maximum allowed SCD21 (differential-to-common-mode conversion)
 * at the specified frequency.
 *
 * @param standard         Compliance standard
 * @param max_scd_db_out   Output: max SCD21 magnitude in dB
 * @return 0 on success
 */
int dp_compliance_get_mode_conversion_limit(dp_compliance_std_t standard,
                                             double *max_scd_db_out);

/**
 * @brief Run full compliance test suite on a differential pair.
 *
 * Tests all relevant parameters against the specified standard:
 * 1. Intra-pair skew
 * 2. Differential impedance
 * 3. Insertion loss at Nyquist
 * 4. Return loss
 * 5. Mode conversion (if applicable)
 * 6. Eye diagram mask (if waveforms provided)
 *
 * @param standard        Target standard
 * @param skew_result     Measured skew (from TDR or VNA)
 * @param sparam          S-parameter matrix (can be NULL if VNA not used)
 * @param eye             Eye diagram (can be NULL if not measured)
 * @param report          Output compliance report
 * @return 0 on success, number of failures stored in report->failed_items
 */
int dp_compliance_run(dp_compliance_std_t standard,
                       const dp_skew_result_t *skew_result,
                       const dp_sparam_matrix_t *sparam,
                       const dp_eye_diagram_t *eye,
                       dp_compliance_report_t *report);

/**
 * @brief Compute the PCI Express Gen5 jitter budget for differential clock.
 *
 * PCIe Gen5 (32 GT/s) has a tight jitter budget. The differential reference
 * clock intra-pair skew contributes to the total jitter budget.
 *
 * Budget breakdown (typical, per PCIe spec):
 *   - Ref clock jitter: 0.5 ps RMS
 *   - Ref clock skew: 2.5 ps max
 *   - Channel ISI: ~0.15 UI (~4.7 ps at 32 GT/s)
 *   - Receiver DJ budget: 0.15 UI
 *   - Receiver RJ budget: 0.15 UI RMS
 *
 * @param skew_ps        Measured intra-pair skew of reference clock
 * @param budget_report  Output human-readable report string (caller alloc >=512 bytes)
 * @return 0 on success
 */
int dp_compliance_pcie_jitter_budget(double skew_ps, char *budget_report);

/**
 * @brief Compute the USB 3.2 Gen2 link margin considering skew.
 *
 * USB 3.2 Gen2 (10 Gbps) uses 128b/132b encoding with a raw bit rate
 * of 10 Gbps. The link budget includes loss, reflection, crosstalk,
 * and skew penalties.
 *
 * @param insertion_loss_db Measured insertion loss at 5 GHz
 * @param return_loss_db    Measured return loss at 5 GHz
 * @param skew_ps           Measured intra-pair skew
 * @param margin_db_out     Output: remaining link margin in dB
 * @return 0 on success
 */
int dp_compliance_usb32_link_margin(double insertion_loss_db,
                                     double return_loss_db,
                                     double skew_ps, double *margin_db_out);

/**
 * @brief Check HDMI 2.1 FRL (Fixed Rate Link) skew compliance.
 *
 * HDMI 2.1 FRL modes (up to 48 Gbps) have specific skew requirements
 * for the four differential data lanes. Inter-pair skew must be within
 * limits for proper deskew at the receiver.
 *
 * @param lane_skews_ps   Array of 4 intra-pair skews (one per lane)
 * @param inter_pair_skew Matrix of inter-pair skews (flattened upper tri of 4x4)
 * @param num_lanes       Number of active lanes (3 or 4)
 * @param report          Output compliance report
 * @return 0 on success
 */
int dp_compliance_hdmi_frl_skew(const double *lane_skews_ps,
                                 const double *inter_pair_skew,
                                 int num_lanes,
                                 dp_compliance_report_t *report);

/**
 * @brief Compute DDR5 differential clock skew budget.
 *
 * DDR5 uses a differential clock (CK_t/CK_c) at frequencies up to
 * 4.2 GHz (DDR5-8400). The differential clock skew must be tightly
 * controlled for proper write leveling and read DQS alignment.
 *
 * @param clock_freq_mhz   Clock frequency in MHz
 * @param skew_ps          Measured intra-pair clock skew
 * @param dq_skew_ps       DQ-DQS skew in ps
 * @param timing_margin_ps_out Output: remaining timing margin in ps
 * @return 0 on success
 */
int dp_compliance_ddr5_timing_margin(double clock_freq_mhz, double skew_ps,
                                      double dq_skew_ps,
                                      double *timing_margin_ps_out);

/**
 * @brief Calculate serpentine delay matching parameters for skew compensation.
 *
 * Given a measured skew, computes the required serpentine structure
 * parameters to add precise delay to the shorter leg.
 *
 * For FR-4 microstrip: 1 mm ? 7.08 ps delay
 * Serpentine adds: delay = (total_serpentine_length - direct_length) / (c ? vf)
 *
 * @param skew_to_compensate_ps  Skew that needs to be equalized (ps)
 * @param velocity_factor        Propagation velocity factor
 * @param serpentine             Output serpentine design (target_delay_ps set to input)
 * @return 0 on success
 */
int dp_compliance_design_serpentine(double skew_to_compensate_ps,
                                     double velocity_factor,
                                     dp_serpentine_t *serpentine);

/**
 * @brief Generate a human-readable compliance report string.
 *
 * Formats the compliance report into a multi-line string suitable
 * for display or log output.
 *
 * @param report   Compliance report
 * @param buffer   Output string buffer (caller-allocated, >=2048 bytes)
 * @param buf_size Size of buffer
 * @return Number of characters written (excluding null terminator), -1 if truncated
 */
int dp_compliance_format_report(const dp_compliance_report_t *report,
                                 char *buffer, size_t buf_size);

#endif /* DP_SKEW_COMPLIANCE_H */

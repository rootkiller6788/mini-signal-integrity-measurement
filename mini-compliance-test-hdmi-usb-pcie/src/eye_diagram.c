/**
 * @file eye_diagram.c
 * @brief Eye diagram construction and analysis implementation
 *
 * Implements eye diagram algorithms for high-speed serial compliance
 * testing. Includes histogram-based eye construction, metric
 * computation (height, width, Q-factor), mask testing, and bathtub
 * curve extraction.
 *
 * Knowledge Coverage:
 *   L1 Definitions: EyeDiagram, EyeMetrics, EyeMask polygon
 *   L2 Core Concepts: Equivalent-time eye construction
 *   L3 Math Structures: 2D histogram statistics, point-in-polygon
 *   L5 Algorithms: Eye height/width via histogram slicing,
 *                 bathtub construction via CDF integration,
 *                 rise/fall time via 20%-80% threshold detection
 *
 * Reference: Keysight App Note 5989-5903EN
 * Course Mapping: Stanford EE359, Berkeley EE105
 */

#include "eye_diagram.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <float.h>

/* ==========================================================================
 * Eye diagram initialization and management
 * ========================================================================== */

int eye_diagram_init(
    EyeDiagram *eye,
    double bit_rate,
    uint32_t time_bins,
    uint32_t volt_bins,
    double volt_min,
    double volt_max,
    bool is_differential)
{
    if (eye == NULL) return -1;
    if (bit_rate <= 0.0) return -2;
    if (time_bins == 0 || volt_bins == 0) return -3;
    if (volt_max <= volt_min) return -4;

    memset(eye, 0, sizeof(EyeDiagram));

    eye->time_bins = time_bins;
    eye->volt_bins = volt_bins;
    /* Time range: cover slightly more than one UI to capture transitions */
    eye->time_min = -0.55;  /* Start before the left edge */
    eye->time_max =  0.55;  /* End after the right edge */
    eye->volt_min = volt_min;
    eye->volt_max = volt_max;
    eye->bit_rate = bit_rate;
    eye->ui_period = 1.0 / bit_rate;
    eye->is_differential = is_differential;
    eye->total_hits = 0;
    eye->ui_count = 0;
    eye->metrics_valid = false;

    /* Allocate 2D histogram */
    size_t hist_size = (size_t)time_bins * (size_t)volt_bins;
    eye->histogram = (uint32_t *)calloc(hist_size, sizeof(uint32_t));
    if (eye->histogram == NULL) {
        return -5;  /* Allocation failed */
    }

    return 0;
}

void eye_diagram_free(EyeDiagram *eye)
{
    if (eye == NULL) return;
    free(eye->histogram);
    eye->histogram = NULL;
    eye->time_bins = 0;
    eye->volt_bins = 0;
}

/* ==========================================================================
 * L5: Algorithms — Equivalent-time eye accumulation
 * ========================================================================== */

void eye_diagram_add_sample(
    EyeDiagram *eye,
    double time,
    double voltage)
{
    if (eye == NULL || eye->histogram == NULL) return;

    /* Wrap time into [-0.5, 0.5) UI range, then shift to [time_min, time_max] */
    double t_wrap = fmod(time * eye->bit_rate + 0.5, 1.0) - 0.5;

    /* Map wrapped time to bin index */
    double t_range = eye->time_max - eye->time_min;
    int t_bin = (int)((t_wrap - eye->time_min) / t_range * eye->time_bins);
    if (t_bin < 0 || t_bin >= (int)eye->time_bins) return;

    /* Map voltage to bin index */
    double v_range = eye->volt_max - eye->volt_min;
    int v_bin = (int)((voltage - eye->volt_min) / v_range * eye->volt_bins);
    if (v_bin < 0 || v_bin >= (int)eye->volt_bins) return;

    /* Increment histogram */
    size_t idx = (size_t)v_bin * eye->time_bins + (size_t)t_bin;
    eye->histogram[idx]++;
    eye->total_hits++;
}

void eye_diagram_add_samples(
    EyeDiagram *eye,
    const WaveformSample *samples,
    size_t count)
{
    if (eye == NULL || samples == NULL) return;
    for (size_t i = 0; i < count; i++) {
        eye_diagram_add_sample(eye, samples[i].time, samples[i].voltage);
    }
    eye->ui_count += count;
}

/* ==========================================================================
 * L5: Algorithms — Waveform-based eye construction
 * ========================================================================== */

int eye_diagram_build_from_waveform(
    EyeDiagram *eye,
    const double *waveform,
    size_t waveform_len,
    double sample_period,
    const double *edges,
    size_t edge_count)
{
    if (eye == NULL || waveform == NULL || edges == NULL) return -1;
    if (waveform_len == 0 || edge_count == 0 || sample_period <= 0.0) return -2;

    /* For each detected edge, slice the waveform at UI offsets */
    double ui = eye->ui_period;

    for (size_t e = 0; e < edge_count; e++) {
        double edge_time = edges[e];

        /* Slice from edge_time backward and forward by multiple UIs */
        for (int ui_offset = -4; ui_offset <= 4; ui_offset++) {
            double slice_center = edge_time + ui_offset * ui;
            double slice_start = slice_center - 0.5 * ui;
            double slice_end   = slice_center + 0.5 * ui;

            /* Map slice to waveform indices */
            int64_t idx_start = (int64_t)(slice_start / sample_period);
            int64_t idx_end   = (int64_t)(slice_end / sample_period);

            if (idx_start < 0) idx_start = 0;
            if (idx_end >= (int64_t)waveform_len) idx_end = (int64_t)waveform_len - 1;

            for (int64_t wi = idx_start; wi <= idx_end; wi++) {
                double t = wi * sample_period;
                double rel_time = t - slice_center;
                /* Accumulate into eye diagram */
                eye_diagram_add_sample(eye, rel_time, waveform[wi]);
            }
        }
        eye->ui_count += 9;  /* 9 UI slices per edge */
    }

    return 0;
}

/* ==========================================================================
 * L5: Algorithms — Eye metric computation
 * ========================================================================== */

int eye_diagram_compute_metrics(
    const EyeDiagram *eye,
    EyeMetrics *metrics)
{
    if (eye == NULL || metrics == NULL || eye->histogram == NULL) return -1;
    if (eye->total_hits < 1000) return -2;  /* Insufficient data */

    memset(metrics, 0, sizeof(EyeMetrics));

    uint32_t tbins = eye->time_bins;
    uint32_t vbins = eye->volt_bins;
    double t_min = eye->time_min;
    double t_max = eye->time_max;
    double v_min = eye->volt_min;
    double v_max = eye->volt_max;

    /* =====================================================================
     * Step 1: Identify logic levels by analyzing center region histograms
     * =====================================================================
     *
     * At the center of the eye (near time=0), the histogram has two clear
     * peaks: one for logic '0' and one for logic '1'. We find these by
     * projecting the center time slice into the voltage dimension.
     */

    /* Define "center" as inner 20% of the eye in time */
    int t_center_start = (int)(tbins * 0.40);
    int t_center_end   = (int)(tbins * 0.60);

    /* Accumulate voltage histogram in center region */
    double *v_hist = (double *)calloc(vbins, sizeof(double));
    if (v_hist == NULL) return -3;

    uint32_t center_hits = 0;
    for (int tb = t_center_start; tb <= t_center_end; tb++) {
        for (uint32_t vb = 0; vb < vbins; vb++) {
            size_t idx = (size_t)vb * tbins + (size_t)tb;
            v_hist[vb] += (double)eye->histogram[idx];
            center_hits += eye->histogram[idx];
        }
    }

    if (center_hits < 100) {
        free(v_hist);
        return -4;  /* Not enough center data */
    }

    /* Find the two peaks: upper (logic 1) and lower (logic 0).
     * Strategy: find threshold between them using Otsu-like method,
     * then compute means and RMS in each region. */

    /* Find valley (minimum) between the peaks */
    uint32_t peak_low_vbin = 0, peak_high_vbin = 0;
    double max_low = 0.0, max_high = 0.0;
    uint32_t mid_bin = vbins / 2;

    /* Find peak in lower half */
    for (uint32_t vb = 0; vb < mid_bin; vb++) {
        if (v_hist[vb] > max_low) {
            max_low = v_hist[vb];
            peak_low_vbin = vb;
        }
    }

    /* Find peak in upper half */
    for (uint32_t vb = mid_bin; vb < vbins; vb++) {
        if (v_hist[vb] > max_high) {
            max_high = v_hist[vb];
            peak_high_vbin = vb;
        }
    }

    /* Find valley between the two peaks */
    uint32_t valley_vbin = mid_bin;
    double min_valley = INFINITY;
    for (uint32_t vb = peak_low_vbin; vb <= peak_high_vbin; vb++) {
        if (v_hist[vb] < min_valley) {
            min_valley = v_hist[vb];
            valley_vbin = vb;
        }
    }

    /* Compute level means and RMS in regions ±20% from peaks */
    double sum_low = 0.0, sum_low2 = 0.0, count_low = 0.0;
    double sum_high = 0.0, sum_high2 = 0.0, count_high = 0.0;

    int low_win = (int)(vbins * 0.10);
    int high_win = (int)(vbins * 0.10);

    /* Integrate around low peak */
    for (int vb = (int)peak_low_vbin - low_win; vb <= (int)peak_low_vbin + low_win; vb++) {
        if (vb < 0 || vb >= (int)vbins) continue;
        double hits = v_hist[vb];
        double voltage = v_min + (v_max - v_min) * (vb + 0.5) / vbins;
        sum_low += hits * voltage;
        sum_low2 += hits * voltage * voltage;
        count_low += hits;
    }

    /* Integrate around high peak */
    for (int vb = (int)peak_high_vbin - high_win; vb <= (int)peak_high_vbin + high_win; vb++) {
        if (vb < 0 || vb >= (int)vbins) continue;
        double hits = v_hist[vb];
        double voltage = v_min + (v_max - v_min) * (vb + 0.5) / vbins;
        sum_high += hits * voltage;
        sum_high2 += hits * voltage * voltage;
        count_high += hits;
    }

    free(v_hist);

    if (count_low < 10.0 || count_high < 10.0) return -5;

    /* Level statistics */
    double mean_low = sum_low / count_low;
    double mean_high = sum_high / count_high;
    double rms_low = sqrt(sum_low2 / count_low - mean_low * mean_low);
    double rms_high = sqrt(sum_high2 / count_high - mean_high * mean_high);

    metrics->level_zero_mean = mean_low;
    metrics->level_zero_rms = rms_low;
    metrics->level_one_mean = mean_high;
    metrics->level_one_rms = rms_high;
    metrics->amplitude = mean_high - mean_low;

    /* =====================================================================
     * Step 2: Eye height — minimum vertical opening across all time bins
     * =====================================================================
     *
     * For each time column, compute the voltage difference between the
     * upper 10th percentile and lower 90th percentile of upper/lower
     * distributions. The eye height is the minimum of this over all
     * time bins in the center region.
     */

    double eye_height_min = INFINITY;
    double eye_height_time = 0.0;

    for (int tb = t_center_start; tb <= t_center_end; tb++) {
        /* Collect voltage distribution at this time */
        double upper_sum = 0.0, upper_sum2 = 0.0, upper_n = 0.0;
        double lower_sum = 0.0, lower_sum2 = 0.0, lower_n = 0.0;

        for (uint32_t vb = 0; vb < vbins; vb++) {
            size_t idx = (size_t)vb * tbins + (size_t)tb;
            double hits = (double)eye->histogram[idx];
            double voltage = v_min + (v_max - v_min) * (vb + 0.5) / vbins;

            if (vb < valley_vbin) {
                lower_sum += hits * voltage;
                lower_sum2 += hits * voltage * voltage;
                lower_n += hits;
            } else {
                upper_sum += hits * voltage;
                upper_sum2 += hits * voltage * voltage;
                upper_n += hits;
            }
        }

        if (lower_n < 2.0 || upper_n < 2.0) continue;

        double lower_mean_t = lower_sum / lower_n;
        double upper_mean_t = upper_sum / upper_n;
        double lower_std_t = sqrt(fmax(lower_sum2 / lower_n - lower_mean_t * lower_mean_t, 0.0));
        double upper_std_t = sqrt(fmax(upper_sum2 / upper_n - upper_mean_t * upper_mean_t, 0.0));

        /* Effective eye opening: mean separation minus noise penalties */
        double opening = (upper_mean_t - 3.0 * upper_std_t) - (lower_mean_t + 3.0 * lower_std_t);
        if (opening < eye_height_min) {
            eye_height_min = opening;
            eye_height_time = eye->time_min + (eye->time_max - eye->time_min)
                             * (tb + 0.5) / tbins;
        }
    }

    metrics->eye_height_V = (eye_height_min < 0.0) ? 0.0 : eye_height_min;
    metrics->optimal_sample_time = eye_height_time;

    /* Eye height at time=0 */
    int t0_bin = (int)((0.0 - t_min) / (t_max - t_min) * tbins);
    if (t0_bin < 0) t0_bin = 0;
    if (t0_bin >= (int)tbins) t0_bin = (int)tbins - 1;

    double upper_sum_t0 = 0.0, upper_n_t0 = 0.0;
    double lower_sum_t0 = 0.0, lower_n_t0 = 0.0;
    for (uint32_t vb = 0; vb < vbins; vb++) {
        size_t idx = (size_t)vb * tbins + (size_t)t0_bin;
        double hits = (double)eye->histogram[idx];
        double voltage = v_min + (v_max - v_min) * (vb + 0.5) / vbins;
        if (vb < valley_vbin) {
            lower_sum_t0 += hits * voltage;
            lower_n_t0 += hits;
        } else {
            upper_sum_t0 += hits * voltage;
            upper_n_t0 += hits;
        }
    }
    if (lower_n_t0 > 0.0 && upper_n_t0 > 0.0) {
        metrics->eye_height_at_zero = (upper_sum_t0 / upper_n_t0) - (lower_sum_t0 / lower_n_t0);
    }

    /* =====================================================================
     * Step 3: Eye width — minimum horizontal opening
     * =====================================================================
     *
     * For each voltage at the slicing level (midpoint between peaks),
     * compute the time span where the BER is below threshold.
     * Simplified: find the time range where histogram density exceeds
     * a noise-floor threshold.
     */

    double slice_V = (mean_high + mean_low) * 0.5;
    int slice_vbin = (int)((slice_V - v_min) / (v_max - v_min) * vbins);
    if (slice_vbin < 0) slice_vbin = 0;
    if (slice_vbin >= (int)vbins) slice_vbin = (int)vbins - 1;

    /* Find left and right edges of the eye opening at this voltage.
     * The eye opening is bounded by the crossing points where the
     * density transitions from low to high. */

    /* Find the peak time density near center */
    uint32_t center_tbin = tbins / 2;
    uint32_t max_dense_tbin = center_tbin;
    uint32_t max_density = 0;
    int t_search_start = (int)(tbins * 0.3);
    int t_search_end   = (int)(tbins * 0.7);
    for (int tb = t_search_start; tb <= t_search_end; tb++) {
        size_t idx = (size_t)slice_vbin * tbins + (size_t)tb;
        if (eye->histogram[idx] > max_density) {
            max_density = eye->histogram[idx];
            max_dense_tbin = (uint32_t)tb;
        }
    }

    if (max_density > 0) {
        uint32_t noise_floor = max_density / 20;  /* 5% of peak */
        if (noise_floor < 1) noise_floor = 1;

        /* Search left from center for first bin below noise floor */
        int left_tbin = (int)max_dense_tbin;
        while (left_tbin > 0) {
            size_t idx = (size_t)slice_vbin * tbins + (size_t)(left_tbin - 1);
            if (eye->histogram[idx] < noise_floor) break;
            left_tbin--;
        }

        /* Search right from center for first bin below noise floor */
        int right_tbin = (int)max_dense_tbin;
        while (right_tbin < (int)tbins - 1) {
            size_t idx = (size_t)slice_vbin * tbins + (size_t)(right_tbin + 1);
            if (eye->histogram[idx] < noise_floor) break;
            right_tbin++;
        }

        double time_left  = t_min + (t_max - t_min) * (left_tbin + 0.5) / tbins;
        double time_right = t_min + (t_max - t_min) * (right_tbin + 0.5) / tbins;
        metrics->eye_width_UI = time_right - time_left;
    }

    metrics->optimal_slice_level = slice_V;
    metrics->eye_width_at_zero = metrics->eye_width_UI;  /* Approx for zero volt center */

    /* =====================================================================
     * Step 4: Q-factor, extinction ratio, crossing percentage
     * =====================================================================
     */

    if (rms_low + rms_high > 0.0) {
        metrics->q_factor = (mean_high - mean_low) / (rms_low + rms_high);
    }
    if (mean_low > 1e-9) {
        metrics->extinction_ratio = mean_high / mean_low;
    }
    metrics->rms_noise = sqrt((rms_low * rms_low + rms_high * rms_high) * 0.5);

    /* Crossing percentage: where the averaged rising edge crosses the midpoint.
     * Find the time where the vertically averaged waveform crosses 50% */
    double *avg_waveform = (double *)calloc(tbins, sizeof(double));
    if (avg_waveform != NULL) {
        for (uint32_t tb = 0; tb < tbins; tb++) {
            double wsum = 0.0, whits = 0.0;
            for (uint32_t vb = 0; vb < vbins; vb++) {
                size_t idx = (size_t)vb * tbins + (size_t)tb;
                double voltage = v_min + (v_max - v_min) * (vb + 0.5) / vbins;
                wsum += eye->histogram[idx] * voltage;
                whits += eye->histogram[idx];
            }
            if (whits > 0.0) avg_waveform[tb] = wsum / whits;
            else avg_waveform[tb] = 0.0;
        }

        /* Find crossing time: first bin where avg > midpoint, scanning
           from negative time through positive time */
        double midpoint_V = (mean_high + mean_low) * 0.5;
        int cross_tbin = -1;
        for (uint32_t tb = 0; tb < tbins; tb++) {
            if (avg_waveform[tb] >= midpoint_V) {
                cross_tbin = (int)tb;
                break;
            }
        }

        if (cross_tbin > 0) {
            double cross_time = t_min + (t_max - t_min) * (cross_tbin + 0.5) / tbins;
            metrics->crossing_percentage = (cross_time - t_min) / (t_max - t_min) * 100.0;
        } else {
            metrics->crossing_percentage = 50.0;  /* Default at center */
        }
        free(avg_waveform);
    }

    /* =====================================================================
     * Step 5: Rise/fall time estimation (20%-80%)
     * =====================================================================
     *
     * Use the vertically-averaged waveform to find transition times. */

    metrics->rise_time_20_80 = 0.0;
    metrics->fall_time_20_80 = 0.0;

    /* Allocate another averaged waveform if we need it (we freed it above) */
    avg_waveform = (double *)calloc(tbins, sizeof(double));
    if (avg_waveform != NULL) {
        for (uint32_t tb = 0; tb < tbins; tb++) {
            double wsum = 0.0, whits = 0.0;
            for (uint32_t vb = 0; vb < vbins; vb++) {
                size_t idx = (size_t)vb * tbins + (size_t)tb;
                double voltage = v_min + (v_max - v_min) * (vb + 0.5) / vbins;
                wsum += eye->histogram[idx] * voltage;
                whits += eye->histogram[idx];
            }
            if (whits > 0.0) avg_waveform[tb] = wsum / whits;
            else avg_waveform[tb] = 0.0;
        }

        double v_20 = mean_low + 0.20 * (mean_high - mean_low);
        double v_80 = mean_low + 0.80 * (mean_high - mean_low);

        /* Find rising edge: scan from left to right for crossing 20% then 80% */
        double t20_rise = 0.0, t80_rise = 0.0;
        bool found_20 = false, found_80 = false;
        for (uint32_t tb = 0; tb < tbins; tb++) {
            double t = t_min + (t_max - t_min) * (tb + 0.5) / tbins;
            if (!found_20 && avg_waveform[tb] >= v_20) {
                t20_rise = t;
                found_20 = true;
            }
            if (found_20 && !found_80 && avg_waveform[tb] >= v_80) {
                t80_rise = t;
                found_80 = true;
                break;
            }
        }
        if (found_20 && found_80) {
            metrics->rise_time_20_80 = (t80_rise - t20_rise);
        }

        /* Find falling edge: scan from right to left for crossing 80% then 20% */
        double t80_fall = 0.0, t20_fall = 0.0;
        found_20 = false; found_80 = false;
        for (int tb_i = (int)tbins - 1; tb_i >= 0; tb_i--) {
            double t = t_min + (t_max - t_min) * (tb_i + 0.5) / tbins;
            if (!found_80 && avg_waveform[tb_i] <= v_80) {
                t80_fall = t;
                found_80 = true;
            }
            if (found_80 && !found_20 && avg_waveform[tb_i] <= v_20) {
                t20_fall = t;
                found_20 = true;
                break;
            }
        }
        if (found_20 && found_80) {
            metrics->fall_time_20_80 = (t20_fall - t80_fall);  /* Positive time */
        }

        free(avg_waveform);
    }

    /* =====================================================================
     * Step 6: Mask test defaults (no masks applied yet)
     * =====================================================================
     */

    metrics->mask_polygons_tested = 0;
    metrics->mask_polygons_passed = 0;
    metrics->mask_hits = 0;
    metrics->mask_pass = true;

    /* Mark metrics as valid */
    return 0;
}

/* ==========================================================================
 * L5: Algorithms — Point-in-polygon test for eye mask checking
 * ========================================================================== */

/**
 * Ray-casting point-in-polygon test.
 *
 * Determines whether a point (x,y) lies inside a closed polygon.
 * The algorithm casts a ray to the right (+x) and counts polygon
 * edge crossings. An odd count means "inside".
 *
 * @param x, y   Test point coordinates
 * @param vertices  Polygon vertex array
 * @param nvertices Number of vertices
 * @return         1 if inside, 0 if outside
 *
 * Complexity: O(n_vertices)
 * Reference: Sutherland, Sproull, Schumacker (1974)
 */
static int point_in_polygon(double x, double y,
                            const EyeMaskVertex *vertices, int nvertices)
{
    int crossings = 0;
    for (int i = 0; i < nvertices; i++) {
        int j = (i + 1) % nvertices;
        double xi = vertices[i].time_ui;
        double yi = vertices[i].voltage;
        double xj = vertices[j].time_ui;
        double yj = vertices[j].voltage;

        /* Check if the edge straddles the horizontal ray at y */
        if (((yi > y) != (yj > y)) &&
            (x < (xj - xi) * (y - yi) / (yj - yi) + xi)) {
            crossings++;
        }
    }
    return (crossings & 1);  /* Odd → inside */
}

int eye_diagram_check_mask(
    const EyeDiagram *eye,
    const EyeMaskPolygon *mask,
    int *hit_count)
{
    if (eye == NULL || mask == NULL || eye->histogram == NULL) return -1;

    int hits = 0;
    double t_min = eye->time_min;
    double t_max = eye->time_max;
    double v_min = eye->volt_min;
    double v_max = eye->volt_max;
    uint32_t tbins = eye->time_bins;
    uint32_t vbins = eye->volt_bins;

    /* Check each histogram bin center against the mask */
    for (uint32_t vb = 0; vb < vbins; vb++) {
        double v = v_min + (v_max - v_min) * (vb + 0.5) / vbins;
        for (uint32_t tb = 0; tb < tbins; tb++) {
            double t = t_min + (t_max - t_min) * (tb + 0.5) / tbins;
            size_t idx = (size_t)vb * tbins + (size_t)tb;
            if (eye->histogram[idx] > 0) {
                int inside = point_in_polygon(t, v, mask->vertices,
                                              (int)mask->vertex_count);
                if (inside) {
                    hits += (int)eye->histogram[idx];
                }
            }
        }
    }

    if (hit_count != NULL) *hit_count = hits;
    return (mask->is_forbidden && hits > 0) ? hits : 0;
}

/* ==========================================================================
 * L5: Algorithms — Slice extraction
 * ========================================================================== */

int eye_diagram_vertical_slice(
    const EyeDiagram *eye,
    double time_ui,
    uint32_t *slice,
    size_t slice_len)
{
    if (eye == NULL || slice == NULL || slice_len < eye->volt_bins) return -1;

    double t_min = eye->time_min;
    double t_max = eye->time_max;
    uint32_t tbins = eye->time_bins;
    int t_bin = (int)((time_ui - t_min) / (t_max - t_min) * tbins);

    if (t_bin < 0) t_bin = 0;
    if (t_bin >= (int)tbins) t_bin = (int)tbins - 1;

    for (uint32_t vb = 0; vb < eye->volt_bins; vb++) {
        size_t idx = (size_t)vb * tbins + (size_t)t_bin;
        slice[vb] = eye->histogram[idx];
    }

    return 0;
}

int eye_diagram_horizontal_slice(
    const EyeDiagram *eye,
    double voltage,
    uint32_t *slice,
    size_t slice_len)
{
    if (eye == NULL || slice == NULL || slice_len < eye->time_bins) return -1;

    double v_min = eye->volt_min;
    double v_max = eye->volt_max;
    uint32_t vbins = eye->volt_bins;
    uint32_t tbins = eye->time_bins;
    int v_bin = (int)((voltage - v_min) / (v_max - v_min) * vbins);

    if (v_bin < 0) v_bin = 0;
    if (v_bin >= (int)vbins) v_bin = (int)vbins - 1;

    for (uint32_t tb = 0; tb < tbins; tb++) {
        size_t idx = (size_t)v_bin * tbins + (size_t)tb;
        slice[tb] = eye->histogram[idx];
    }

    return 0;
}

/* ==========================================================================
 * L5: Algorithms — Bathtub curve from eye diagram
 * ========================================================================== */

int eye_diagram_to_bathtub(
    const EyeDiagram *eye,
    BathtubPoint *points,
    size_t max_points)
{
    if (eye == NULL || points == NULL || max_points == 0 || eye->histogram == NULL) return 0;

    uint32_t tbins = eye->time_bins;
    uint32_t vbins = eye->volt_bins;
    double t_min = eye->time_min;
    double t_max = eye->time_max;
    uint64_t total = eye->total_hits;

    if (total == 0) return 0;

    /* Integrate the horizontal histogram from the outside inward.
     *
     * BER at time offset Δt = probability that the waveform
     * strays beyond Δt from the center. This is computed as the
     * cumulative sum of the time-projected histogram from the
     * edges toward the center.
     */

    /* First, project the full eye into a 1D time histogram */
    uint64_t *time_projection = (uint64_t *)calloc(tbins, sizeof(uint64_t));
    if (time_projection == NULL) return 0;

    for (uint32_t vb = 0; vb < vbins; vb++) {
        for (uint32_t tb = 0; tb < tbins; tb++) {
            size_t idx = (size_t)vb * tbins + (size_t)tb;
            time_projection[tb] += eye->histogram[idx];
        }
    }

    /* Build bathtub curve by integrating from edges inward */
    uint64_t left_cumulative = 0;  /* Cumulative hits from left edge */
    uint64_t right_cumulative = 0; /* Cumulative hits from right edge */
    size_t npoints = 0;
    size_t half_bins = tbins / 2;

    for (size_t offset = 0; offset < half_bins && npoints < max_points; offset++) {
        /* Left side: bin at (center - offset) */
        int left_bin = (int)(half_bins) - (int)offset - 1;
        if (left_bin >= 0 && left_bin < (int)tbins) {
            left_cumulative += time_projection[left_bin];
        }

        /* Right side: bin at (center + offset) */
        int right_bin = (int)(half_bins) + (int)offset;
        if (right_bin >= 0 && right_bin < (int)tbins) {
            right_cumulative += time_projection[right_bin];
        }

        /* BER is the fraction of hits outside the sampling window */
        uint64_t total_outside = left_cumulative + right_cumulative;
        double ber_meas = (double)total_outside / (double)total;

        /* Clamp BER to realistic values */
        if (ber_meas > 0.5) ber_meas = 0.5;
        if (ber_meas < 1e-18) ber_meas = 1e-18;

        double time_offset = (t_max - t_min) * (offset + 0.5) / tbins;

        points[npoints].time_offset = time_offset;
        points[npoints].ber_measured = ber_meas;
        points[npoints].ber_fitted = ber_meas;  /* No fitting here */
        points[npoints].lower_bound = ber_meas * 0.5;
        points[npoints].upper_bound = ber_meas * 2.0;
        npoints++;
    }

    free(time_projection);
    return (int)npoints;
}

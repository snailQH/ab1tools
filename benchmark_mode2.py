#!/usr/bin/env python3
"""Benchmark: SDVC Mode 1 vs Mode 2 (control-enhanced variant calling).

Generates synthetic traces with known variants at specific frequencies,
then compares detection performance between:
  - Mode 1: Standard SDVC (no control)
  - Mode 2: Control-subtracted SDVC

Tests noise=0 (ideal) and noise=5 (realistic) conditions.
"""

import sys
import numpy as np

sys.path.insert(0, ".")
from ab1tools.signal import generate_traces, sequence_to_base_frequencies
from ab1tools.variant_caller import VariantCaller, subtract_control

# --- Configuration ---
SEQ_LEN = 200
VARIANT_FREQS = [0.02, 0.03, 0.05, 0.10, 0.20]
NOISE_LEVELS = [0, 5]
# Positions where we inject variants (spread across the sequence)
VARIANT_POSITIONS = [40, 80, 120, 160]
# Reference sequence (fixed seed)
np.random.seed(42)
REF_SEQ = "".join(np.random.choice(list("ACGT"), SEQ_LEN))

# Alternative bases for each variant position
ALT_BASES = {}
for p in VARIANT_POSITIONS:
    ref_base = REF_SEQ[p]
    alts = [b for b in "ACGT" if b != ref_base]
    ALT_BASES[p] = alts[0]  # pick the first non-ref base


def inject_variants(seq, positions, alt_bases, freq):
    """Create base_freq list with variants injected at given positions/frequency."""
    base_freq = sequence_to_base_frequencies(seq)
    for pos in positions:
        ref_base = seq[pos]
        alt_base = alt_bases[pos]
        base_freq[pos] = {b: 0.0 for b in "ACGT"}
        base_freq[pos][ref_base] = 1.0 - freq
        base_freq[pos][alt_base] = freq
    return base_freq


def run_caller(traces, peak_positions, base_calls, min_threshold, sensitivity):
    """Run VariantCaller and return results."""
    caller = VariantCaller(
        traces, peak_positions, base_calls,
        min_threshold=min_threshold,
        sensitivity=sensitivity,
        prior=0.01,
        window_size=5,
    )
    return caller.call_variants()


def analyze_results(all_results, variant_positions, alt_bases, seq, n_total_positions):
    """Analyze variant calling results.

    Returns dict with:
      - detected: list of bools for each variant position
      - recovered_freqs: list of recovered minor freqs
      - false_positives: count of non-variant positions called as variant
      - true_positives: count
    """
    variant_set = set(variant_positions)
    detected = []
    recovered_freqs = []

    for pos in variant_positions:
        r = all_results[pos]
        expected_alt = alt_bases[pos]
        # Check if this position was called as variant AND the minor base matches
        if r["is_variant"] and r["minor_base"] == expected_alt:
            detected.append(True)
            recovered_freqs.append(r["minor_freq"])
        elif r["is_variant"]:
            # Called variant but wrong base
            detected.append(False)
            recovered_freqs.append(r["minor_freq"])
        else:
            detected.append(False)
            recovered_freqs.append(r["minor_freq"])

    # False positives: positions NOT in variant_set that are called variant
    fp = 0
    for i, r in enumerate(all_results):
        if i not in variant_set and r["is_variant"]:
            fp += 1

    tp = sum(detected)
    return {
        "detected": detected,
        "recovered_freqs": recovered_freqs,
        "true_positives": tp,
        "false_positives": fp,
        "sensitivity": tp / len(variant_positions) if variant_positions else 0,
    }


def run_benchmark():
    """Run full Mode 1 vs Mode 2 benchmark."""

    # Use more sensitive settings to test LOD properly
    # Mode 1: default sensitivity
    # Mode 2: can use more aggressive settings because control subtraction
    #          removes systematic noise
    MIN_THRESH_MODE1 = 0.03  # slightly below lowest test freq
    MIN_THRESH_MODE2 = 0.02  # more aggressive for mode 2
    SENSITIVITY_MODE1 = 0.5
    SENSITIVITY_MODE2 = 0.3  # more sensitive after control subtraction

    results_table = []

    for noise in NOISE_LEVELS:
        for freq in VARIANT_FREQS:
            # --- Generate control trace (pure reference, no variants) ---
            control_bf = sequence_to_base_frequencies(REF_SEQ)
            control_traces, control_calls, control_peaks, _ = generate_traces(
                control_bf, noise=noise
            )

            # --- Generate sample trace (with variants) ---
            sample_bf = inject_variants(REF_SEQ, VARIANT_POSITIONS, ALT_BASES, freq)
            sample_traces, sample_calls, sample_peaks, _ = generate_traces(
                sample_bf, noise=noise
            )

            # --- Mode 1: No control subtraction ---
            mode1_results = run_caller(
                sample_traces, sample_peaks, sample_calls,
                min_threshold=MIN_THRESH_MODE1,
                sensitivity=SENSITIVITY_MODE1,
            )
            mode1_analysis = analyze_results(
                mode1_results, VARIANT_POSITIONS, ALT_BASES, REF_SEQ, SEQ_LEN
            )

            # --- Mode 2: With control subtraction ---
            enhanced_traces = subtract_control(sample_traces, control_traces)
            mode2_results = run_caller(
                enhanced_traces, sample_peaks, sample_calls,
                min_threshold=MIN_THRESH_MODE2,
                sensitivity=SENSITIVITY_MODE2,
            )
            mode2_analysis = analyze_results(
                mode2_results, VARIANT_POSITIONS, ALT_BASES, REF_SEQ, SEQ_LEN
            )

            # Record per-position details
            for idx, pos in enumerate(VARIANT_POSITIONS):
                results_table.append({
                    "noise": noise,
                    "injected_freq": freq,
                    "position": pos,
                    "ref_base": REF_SEQ[pos],
                    "alt_base": ALT_BASES[pos],
                    # Mode 1
                    "m1_detected": mode1_analysis["detected"][idx],
                    "m1_recovered": mode1_analysis["recovered_freqs"][idx],
                    "m1_fp": mode1_analysis["false_positives"],
                    # Mode 2
                    "m2_detected": mode2_analysis["detected"][idx],
                    "m2_recovered": mode2_analysis["recovered_freqs"][idx],
                    "m2_fp": mode2_analysis["false_positives"],
                })

    return results_table


def format_markdown(results_table):
    """Format results as markdown tables."""
    lines = []
    lines.append("# SDVC Mode 2 Benchmark: Control-Enhanced Variant Calling")
    lines.append("")
    lines.append("## Overview")
    lines.append("")
    lines.append("This benchmark compares SDVC Mode 1 (no control) vs Mode 2 (control-subtracted)")
    lines.append("for detecting known variants at various allele frequencies.")
    lines.append("")
    lines.append("**Setup:**")
    lines.append(f"- Sequence length: {SEQ_LEN} bp")
    lines.append(f"- Variant positions: {VARIANT_POSITIONS}")
    lines.append(f"- Tested frequencies: {[f'{f*100:.0f}%' for f in VARIANT_FREQS]}")
    lines.append(f"- Noise levels: {NOISE_LEVELS}")
    lines.append(f"- Mode 1 threshold: min_threshold=0.03, sensitivity=0.5")
    lines.append(f"- Mode 2 threshold: min_threshold=0.02, sensitivity=0.3")
    lines.append("")

    # --- Summary table per (noise, freq) ---
    lines.append("## Summary Table")
    lines.append("")
    lines.append("| Noise | Injected Freq | Mode 1 Detected | Mode 1 FP | Mode 2 Detected | Mode 2 FP |")
    lines.append("|-------|--------------|-----------------|-----------|-----------------|-----------|")

    for noise in NOISE_LEVELS:
        for freq in VARIANT_FREQS:
            subset = [r for r in results_table if r["noise"] == noise and r["injected_freq"] == freq]
            m1_det = sum(1 for r in subset if r["m1_detected"])
            m1_fp = subset[0]["m1_fp"] if subset else 0
            m2_det = sum(1 for r in subset if r["m2_detected"])
            m2_fp = subset[0]["m2_fp"] if subset else 0
            n_sites = len(subset)
            lines.append(
                f"| {noise} | {freq*100:.0f}% | {m1_det}/{n_sites} | {m1_fp} | {m2_det}/{n_sites} | {m2_fp} |"
            )

    lines.append("")

    # --- Detailed per-position table ---
    lines.append("## Detailed Per-Position Results")
    lines.append("")
    lines.append("### Noise = 0 (ideal conditions)")
    lines.append("")
    lines.append("| Freq | Pos | Ref>Alt | M1 Det | M1 Recov | M2 Det | M2 Recov |")
    lines.append("|------|-----|---------|--------|----------|--------|----------|")
    for r in results_table:
        if r["noise"] != 0:
            continue
        m1_mark = "YES" if r["m1_detected"] else "no"
        m2_mark = "YES" if r["m2_detected"] else "no"
        lines.append(
            f"| {r['injected_freq']*100:.0f}% | {r['position']} | "
            f"{r['ref_base']}>{r['alt_base']} | {m1_mark} | "
            f"{r['m1_recovered']*100:.1f}% | {m2_mark} | "
            f"{r['m2_recovered']*100:.1f}% |"
        )

    lines.append("")
    lines.append("### Noise = 5 (realistic conditions)")
    lines.append("")
    lines.append("| Freq | Pos | Ref>Alt | M1 Det | M1 Recov | M2 Det | M2 Recov |")
    lines.append("|------|-----|---------|--------|----------|--------|----------|")
    for r in results_table:
        if r["noise"] != 5:
            continue
        m1_mark = "YES" if r["m1_detected"] else "no"
        m2_mark = "YES" if r["m2_detected"] else "no"
        lines.append(
            f"| {r['injected_freq']*100:.0f}% | {r['position']} | "
            f"{r['ref_base']}>{r['alt_base']} | {m1_mark} | "
            f"{r['m1_recovered']*100:.1f}% | {m2_mark} | "
            f"{r['m2_recovered']*100:.1f}% |"
        )

    lines.append("")

    # --- LOD Analysis ---
    lines.append("## Limit of Detection (LOD) Analysis")
    lines.append("")

    for noise in NOISE_LEVELS:
        lines.append(f"### Noise = {noise}")
        lines.append("")

        # Find lowest freq where all 4 sites detected
        m1_lod = "not reached"
        m2_lod = "not reached"
        for freq in VARIANT_FREQS:
            subset = [r for r in results_table if r["noise"] == noise and r["injected_freq"] == freq]
            m1_all = all(r["m1_detected"] for r in subset)
            m2_all = all(r["m2_detected"] for r in subset)
            if m1_all and m1_lod == "not reached":
                m1_lod = f"{freq*100:.0f}%"
            if m2_all and m2_lod == "not reached":
                m2_lod = f"{freq*100:.0f}%"

        # Also find lowest freq where ANY site detected
        m1_first = "none"
        m2_first = "none"
        for freq in VARIANT_FREQS:
            subset = [r for r in results_table if r["noise"] == noise and r["injected_freq"] == freq]
            m1_any = any(r["m1_detected"] for r in subset)
            m2_any = any(r["m2_detected"] for r in subset)
            if m1_any and m1_first == "none":
                m1_first = f"{freq*100:.0f}%"
            if m2_any and m2_first == "none":
                m2_first = f"{freq*100:.0f}%"

        lines.append(f"- **Mode 1 LOD (all sites):** {m1_lod}")
        lines.append(f"- **Mode 1 first detection:** {m1_first}")
        lines.append(f"- **Mode 2 LOD (all sites):** {m2_lod}")
        lines.append(f"- **Mode 2 first detection:** {m2_first}")
        lines.append("")

    # --- False positive analysis ---
    lines.append("## False Positive Analysis")
    lines.append("")
    lines.append("| Noise | Freq | Mode 1 FP | Mode 2 FP |")
    lines.append("|-------|------|-----------|-----------|")
    seen = set()
    for r in results_table:
        key = (r["noise"], r["injected_freq"])
        if key in seen:
            continue
        seen.add(key)
        lines.append(f"| {r['noise']} | {r['injected_freq']*100:.0f}% | {r['m1_fp']} | {r['m2_fp']} |")

    lines.append("")

    # --- Frequency recovery accuracy ---
    lines.append("## Frequency Recovery Accuracy")
    lines.append("")
    lines.append("How accurately does each mode recover the injected variant frequency?")
    lines.append("(Averaged across all 4 variant positions, only for detected variants)")
    lines.append("")
    lines.append("| Noise | Injected | M1 Mean Recov | M1 Error | M2 Mean Recov | M2 Error |")
    lines.append("|-------|----------|---------------|----------|---------------|----------|")

    for noise in NOISE_LEVELS:
        for freq in VARIANT_FREQS:
            subset = [r for r in results_table if r["noise"] == noise and r["injected_freq"] == freq]
            m1_recov = [r["m1_recovered"] for r in subset if r["m1_detected"]]
            m2_recov = [r["m2_recovered"] for r in subset if r["m2_detected"]]

            if m1_recov:
                m1_mean = np.mean(m1_recov)
                m1_err = abs(m1_mean - freq)
                m1_str = f"{m1_mean*100:.1f}%"
                m1_err_str = f"{m1_err*100:.1f}pp"
            else:
                m1_str = "N/A"
                m1_err_str = "N/A"

            if m2_recov:
                m2_mean = np.mean(m2_recov)
                m2_err = abs(m2_mean - freq)
                m2_str = f"{m2_mean*100:.1f}%"
                m2_err_str = f"{m2_err*100:.1f}pp"
            else:
                m2_str = "N/A"
                m2_err_str = "N/A"

            lines.append(
                f"| {noise} | {freq*100:.0f}% | {m1_str} | {m1_err_str} | {m2_str} | {m2_err_str} |"
            )

    lines.append("")

    # --- Conclusion ---
    lines.append("## Conclusion")
    lines.append("")
    lines.append("The results above show the empirical detection performance of SDVC Mode 1")
    lines.append("(standard) versus Mode 2 (control-enhanced). Key observations:")
    lines.append("")
    lines.append("1. **Sensitivity**: Mode 2 control subtraction removes systematic baseline,")
    lines.append("   which can improve detection at lower allele frequencies.")
    lines.append("2. **False positives**: Control subtraction may introduce or reduce FPs")
    lines.append("   depending on how well control and sample traces are matched.")
    lines.append("3. **Frequency recovery**: The recovered minor allele frequency may differ")
    lines.append("   between modes due to the 50% conservative subtraction factor.")
    lines.append("4. **Noise robustness**: At noise=5, both modes are challenged; Mode 2's")
    lines.append("   advantage depends on whether the noise is systematic (shared with control)")
    lines.append("   or random (independent between runs).")
    lines.append("")
    lines.append("---")
    lines.append("*Generated by benchmark_mode2.py using ab1tools SDVC*")

    return "\n".join(lines)


if __name__ == "__main__":
    print("Running SDVC Mode 1 vs Mode 2 benchmark...")
    print(f"  Sequence: {SEQ_LEN} bp, {len(VARIANT_POSITIONS)} variant sites")
    print(f"  Frequencies: {VARIANT_FREQS}")
    print(f"  Noise levels: {NOISE_LEVELS}")
    print()

    results = run_benchmark()
    md = format_markdown(results)

    # Print to stdout
    print(md)

    # Save to file
    outpath = sys.argv[1] if len(sys.argv) > 1 else "mode2_benchmark.md"
    with open(outpath, "w") as f:
        f.write(md)
    print(f"\nSaved to: {outpath}")

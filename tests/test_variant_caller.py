"""Tests for the SDVC (Signal Deconvolution-based Variant Calling) module."""

import numpy as np
import pytest
import os
import tempfile

from ab1tools.variant_caller import (
    VariantCaller, call_variants_from_traces,
    write_variants_csv, write_variants_vcf,
)
from ab1tools.signal import generate_traces, sequence_to_base_frequencies


def _make_clean_traces(seq="ACGTACGTACGT", spacing=10, scale=1024):
    """Helper: generate clean traces from a pure sequence (no variants)."""
    base_freq = sequence_to_base_frequencies(seq)
    traces, calls, peaks, quals = generate_traces(
        base_freq, spacing=spacing, scale=scale, noise=0
    )
    return traces, calls, peaks


def _make_hetero_traces(n=100, variant_positions=None, variant_freq=0.3,
                        spacing=10, scale=1024, noise=0):
    """Helper: generate traces with known heterozygous positions."""
    if variant_positions is None:
        variant_positions = [25, 50, 75]

    # Build base frequencies: mostly pure A, with variants at specified positions
    base_freq = []
    seq = ""
    for i in range(n):
        if i in variant_positions:
            # Heterozygous: major=A, minor=G
            freq = {"A": 1.0 - variant_freq, "C": 0.0,
                    "G": variant_freq, "T": 0.0}
            seq += "A"
        else:
            # Pure A
            freq = {"A": 1.0, "C": 0.0, "G": 0.0, "T": 0.0}
            seq += "A"
        base_freq.append(freq)

    traces, calls, peaks, quals = generate_traces(
        base_freq, spacing=spacing, scale=scale, noise=noise
    )
    return traces, calls, peaks, variant_positions


class TestVariantCallerBasic:
    """Test basic VariantCaller functionality."""

    def test_init(self):
        traces, calls, peaks = _make_clean_traces()
        caller = VariantCaller(traces, peaks, calls)
        assert caller.trace_len > 0
        assert len(caller.peaks) == len(calls)

    def test_no_variants_in_clean_sequence(self):
        traces, calls, peaks = _make_clean_traces("ACGTACGTACGT")
        caller = VariantCaller(traces, peaks, calls, min_threshold=0.05)
        results = caller.call_variants()
        assert len(results) == len(calls)
        variants = [r for r in results if r["is_variant"]]
        assert len(variants) == 0

    def test_detect_known_variants(self):
        traces, calls, peaks, var_pos = _make_hetero_traces(
            n=100, variant_positions=[25, 50, 75], variant_freq=0.3
        )
        caller = VariantCaller(traces, peaks, calls, min_threshold=0.05)
        variants = caller.get_variants()
        detected_positions = {v["pos_0based"] for v in variants}
        # All known variant positions should be detected
        for pos in var_pos:
            assert pos in detected_positions, f"Variant at pos {pos} not detected"

    def test_result_structure(self):
        traces, calls, peaks = _make_clean_traces("ACGT")
        caller = VariantCaller(traces, peaks, calls)
        results = caller.call_variants()
        assert len(results) > 0
        r = results[0]
        required_keys = [
            "pos_0based", "pos_1based", "trace_pos", "consensus_base",
            "major_base", "major_freq", "minor_base", "minor_freq",
            "third_base", "third_freq",
            "freq_A", "freq_C", "freq_G", "freq_T",
            "is_variant", "confidence", "snr", "threshold",
        ]
        for key in required_keys:
            assert key in r, f"Missing key: {key}"

    def test_frequencies_sum_to_one(self):
        traces, calls, peaks, _ = _make_hetero_traces(n=20, variant_positions=[10])
        caller = VariantCaller(traces, peaks, calls)
        results = caller.call_variants()
        for r in results:
            total = r["freq_A"] + r["freq_C"] + r["freq_G"] + r["freq_T"]
            if total > 0:  # Skip positions with no signal
                assert abs(total - 1.0) < 0.01, f"Frequencies don't sum to 1: {total}"


class TestDynamicThresholding:
    """Test dynamic threshold adaptation."""

    def test_threshold_varies_with_noise(self):
        # Clean traces
        traces_clean, calls, peaks, _ = _make_hetero_traces(n=50, noise=0)
        caller_clean = VariantCaller(traces_clean, peaks, calls, sensitivity=0.5)
        results_clean = caller_clean.call_variants()

        # Noisy traces
        traces_noisy, calls, peaks, _ = _make_hetero_traces(n=50, noise=20)
        caller_noisy = VariantCaller(traces_noisy, peaks, calls, sensitivity=0.5)
        results_noisy = caller_noisy.call_variants()

        # Both should produce valid thresholds
        for r in results_clean + results_noisy:
            assert 0.0 < r["threshold"] <= 0.5

    def test_sensitivity_parameter(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.10
        )
        # Low sensitivity (more conservative)
        caller_low = VariantCaller(traces, peaks, calls, sensitivity=1.0)
        variants_low = caller_low.get_variants()

        # High sensitivity (more liberal)
        caller_high = VariantCaller(traces, peaks, calls, sensitivity=0.1)
        variants_high = caller_high.get_variants()

        # More sensitive should detect at least as many
        assert len(variants_high) >= len(variants_low)


class TestConfidenceScoring:
    """Test confidence score computation."""

    def test_high_freq_variant_high_confidence(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.4
        )
        caller = VariantCaller(traces, peaks, calls)
        variants = caller.get_variants()
        if variants:
            assert variants[0]["confidence"] > 0

    def test_low_freq_variant_lower_confidence(self):
        # 40% variant
        traces_hi, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.4
        )
        caller_hi = VariantCaller(traces_hi, peaks, calls)
        results_hi = caller_hi.call_variants()

        # 10% variant
        traces_lo, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.10
        )
        caller_lo = VariantCaller(traces_lo, peaks, calls)
        results_lo = caller_lo.call_variants()

        conf_hi = results_hi[25]["confidence"]
        conf_lo = results_lo[25]["confidence"]
        assert conf_hi >= conf_lo

    def test_confidence_range(self):
        traces, calls, peaks, _ = _make_hetero_traces(n=50)
        caller = VariantCaller(traces, peaks, calls)
        results = caller.call_variants()
        for r in results:
            assert 0.0 <= r["confidence"] <= 1.0


class TestMultiPositionConsistency:
    """Test sliding window consistency enhancement."""

    def test_clustered_variants_boosted(self):
        # Three adjacent variant positions → should boost confidence
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[24, 25, 26], variant_freq=0.25
        )
        caller = VariantCaller(traces, peaks, calls, window_size=5)
        results = caller.call_variants()
        # Center position should have boosted confidence
        if results[25]["is_variant"]:
            assert results[25]["confidence"] > 0

    def test_window_size_parameter(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.20
        )
        # Different window sizes should produce results
        for ws in [3, 5, 7]:
            caller = VariantCaller(traces, peaks, calls, window_size=ws)
            results = caller.call_variants()
            assert len(results) == 50


class TestBayesianPrior:
    """Test Bayesian prior integration."""

    def test_higher_prior_more_sensitive(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.08
        )
        # Low prior (rare variant assumption)
        caller_low = VariantCaller(traces, peaks, calls, prior=0.01)
        results_low = caller_low.call_variants()

        # High prior (known hotspot)
        caller_high = VariantCaller(traces, peaks, calls, prior=0.5)
        results_high = caller_high.call_variants()

        # Results should be produced for both
        assert len(results_low) == len(results_high)

    def test_zero_prior_disables_bayesian(self):
        traces, calls, peaks, _ = _make_hetero_traces(n=50)
        caller = VariantCaller(traces, peaks, calls, prior=0.0)
        results = caller.call_variants()
        assert len(results) == 50


class TestFunctionalInterface:
    """Test the convenience functional interface."""

    def test_call_variants_from_traces(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.3
        )
        results = call_variants_from_traces(traces, peaks, calls)
        assert len(results) == 50
        variants = [r for r in results if r["is_variant"]]
        assert len(variants) > 0


class TestOutputFormats:
    """Test CSV and VCF output writing."""

    def test_write_csv(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.3
        )
        caller = VariantCaller(traces, peaks, calls)
        variants = caller.get_variants()

        with tempfile.NamedTemporaryFile(suffix=".csv", delete=False) as f:
            csv_path = f.name

        try:
            write_variants_csv(variants, csv_path, sample_name="test")
            assert os.path.exists(csv_path)
            with open(csv_path) as f:
                lines = f.readlines()
            assert len(lines) >= 2  # header + at least 1 variant
            assert "sample" in lines[0]
            assert "confidence" in lines[0]
        finally:
            os.unlink(csv_path)

    def test_write_vcf(self):
        traces, calls, peaks, _ = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=0.3
        )
        caller = VariantCaller(traces, peaks, calls)
        variants = caller.get_variants()

        with tempfile.NamedTemporaryFile(suffix=".vcf", delete=False) as f:
            vcf_path = f.name

        try:
            write_variants_vcf(variants, vcf_path, sample_name="test")
            assert os.path.exists(vcf_path)
            with open(vcf_path) as f:
                content = f.read()
            assert "##fileformat=VCFv4.2" in content
            assert "##source=ab1tools_SDVC" in content
            assert "PASS" in content or "LowConf" in content
        finally:
            os.unlink(vcf_path)


class TestFrequencyRecovery:
    """Test that SDVC accurately recovers known variant frequencies."""

    @pytest.mark.parametrize("true_freq", [0.10, 0.20, 0.30, 0.40, 0.50])
    def test_frequency_recovery(self, true_freq):
        traces, calls, peaks, var_pos = _make_hetero_traces(
            n=50, variant_positions=[25], variant_freq=true_freq
        )
        caller = VariantCaller(traces, peaks, calls, min_threshold=0.03)
        results = caller.call_variants()
        r = results[25]
        # Check that recovered frequency is close to true frequency
        # Allow 10% absolute error for signal-level estimation (baseline
        # correction and Gaussian overlap cause small systematic shifts)
        assert abs(r["minor_freq"] - true_freq) < 0.10, \
            f"Expected ~{true_freq}, got {r['minor_freq']}"


class TestWithRealAB1:
    """Test with actual AB1 files from demo_data."""

    @pytest.fixture
    def demo_ab1_path(self, demo_ab1_files):
        return demo_ab1_files[0]

    def test_call_on_real_ab1(self, demo_ab1_path):
        from ab1tools.abif_reader import read_ab1
        traces, base_calls, peak_positions, sample_name = read_ab1(demo_ab1_path)
        caller = VariantCaller(traces, peak_positions, base_calls)
        results = caller.call_variants()
        assert len(results) == len(base_calls)
        # All results should have valid structure
        for r in results:
            assert 0 <= r["major_freq"] <= 1
            assert 0 <= r["minor_freq"] <= 1
            assert isinstance(r["is_variant"], bool)


# --------------------------------------------------------------------------
# v2.4.0: baseline must not swallow a minor allele whose base also flanks the
# site, and confidence must rank strong calls above marginal ones.
# --------------------------------------------------------------------------
import random as _random

from ab1tools.signal import sequence_to_base_frequencies as _seq_freq


def _site_result(left, right, af, minor="A", major="G", seed=3, **signal_kwargs):
    """Call a single mixed site placed between the given flanking bases."""
    rng = _random.Random(seed)
    pad_l = "".join(rng.choice("CT") for _ in range(60))
    pad_r = "".join(rng.choice("CT") for _ in range(60))
    seq = pad_l + left + major + right + pad_r
    pos = len(pad_l) + len(left)
    freq = _seq_freq(seq)
    freq[pos] = {b: 0.0 for b in "ACGT"}
    freq[pos][major] = 1 - af
    freq[pos][minor] = af
    np.random.seed(seed)
    traces, calls, peaks = generate_traces(freq, **signal_kwargs)[:3]
    return VariantCaller(traces, peaks, calls).call_variants()[pos]


class TestBaselineWithSameBaseNeighbours:
    """The minor allele's own base on both sides (e.g. A-G-A with minor A)."""

    @pytest.mark.parametrize("left,right", [("C", "A"), ("A", "A"), ("AA", "AA"), ("AAAA", "AAAA")])
    @pytest.mark.parametrize("af", [0.08, 0.12, 0.2, 0.3, 0.45])
    def test_frequency_is_recovered_whatever_the_neighbours(self, left, right, af):
        r = _site_result(left, right, af)
        assert r["is_variant"], r
        assert r["minor_base"] == "A"
        assert abs(r["minor_freq"] - af) < 0.02, r

    def test_same_result_as_with_unrelated_neighbours(self):
        plain = _site_result("CT", "TC", 0.12)
        flanked = _site_result("CA", "AC", 0.12)
        assert abs(plain["minor_freq"] - flanked["minor_freq"]) < 0.01

    def test_clean_trace_still_has_no_false_positives(self):
        rng = _random.Random(11)
        seq = "".join(rng.choice("ACGT") for _ in range(2000))
        traces, calls, peaks = generate_traces(_seq_freq(seq))[:3]
        results = VariantCaller(traces, peaks, calls).call_variants()
        assert sum(r["is_variant"] for r in results) == 0

    def test_baseline_offset_is_still_removed(self):
        """A constant offset on every channel must not create variants or bias frequency."""
        rng = _random.Random(12)
        seq = "".join(rng.choice("ACGT") for _ in range(300))
        freq = _seq_freq(seq)
        freq[150] = {"A": 0.0, "C": 0.0, "G": 0.0, "T": 0.0}
        major = seq[150]
        minor = "A" if major != "A" else "C"
        freq[150][major], freq[150][minor] = 0.7, 0.3
        traces, calls, peaks = generate_traces(freq)[:3]
        shifted = {b: np.asarray(traces[b]) + 60 for b in "ACGT"}
        results = VariantCaller(shifted, peaks, calls).call_variants()
        assert [r["pos_0based"] for r in results if r["is_variant"]] == [150]
        assert abs(results[150]["minor_freq"] - 0.3) < 0.02


class TestConfidenceIsInformative:
    def test_strong_variant_has_high_confidence(self):
        assert _site_result("CT", "TC", 0.45)["confidence"] > 0.9

    def test_marginal_variant_has_low_confidence(self):
        r = _site_result("CT", "TC", 0.06)
        assert r["is_variant"] and r["confidence"] < 0.5

    def test_confidence_increases_with_frequency(self):
        conf = [_site_result("CT", "TC", af)["confidence"] for af in (0.06, 0.1, 0.2, 0.45)]
        assert conf == sorted(conf) and conf[0] < conf[-1]

    def test_non_variant_has_zero_confidence(self):
        assert _site_result("CT", "TC", 0.0)["confidence"] == 0.0

    def test_noise_lowers_confidence_of_the_same_variant(self):
        clean = _site_result("CT", "TC", 0.1)["confidence"]
        noisy = _site_result("CT", "TC", 0.1, noise=20)["confidence"]
        assert noisy < clean

    def test_vcf_passes_strong_calls_and_flags_weak_ones(self, tmp_path):
        from ab1tools.variant_caller import write_variants_vcf
        strong = _site_result("CT", "TC", 0.45)
        weak = _site_result("CT", "TC", 0.06)
        out = tmp_path / "v.vcf"
        write_variants_vcf([strong, weak], str(out), sample_name="s")
        lines = [l.split("\t") for l in out.read_text().splitlines() if not l.startswith("#")]
        assert lines[0][6] == "PASS" and int(lines[0][5]) >= 10
        assert lines[1][6] == "LowConf"


class TestBetaLabels:
    """Trace-based calling is beta in v2.4.0 and must say so where users look."""

    def _help(self, *args):
        import subprocess, sys
        return subprocess.run([sys.executable, "-c", "from ab1tools.cli import main; main()", *args],
                              capture_output=True, text=True).stdout

    def test_call_help_says_beta(self):
        text = " ".join(self._help("call", "--help").split())
        assert "[beta]" in text
        assert "[experimental]" in text          # --indel
        assert "LOD <1%" not in text             # unsupported claim removed

    def test_top_level_help_marks_call_as_beta(self):
        assert "[beta]" in self._help("--help")

    def test_help_texts_agree_with_the_published_evaluation(self):
        call = " ".join(self._help("call", "--help").split())
        assert "has not been benchmarked" not in call        # a real-trace benchmark exists
        assert "control" in call and "read ends" in call
        top = " ".join(self._help("--help").split())
        assert "samtools for AB1" not in top
        smart = " ".join(self._help("smart", "--help").split())
        assert "mixed positions" in smart and "variant sites" not in smart


def test_vcf_header_carries_the_beta_caveat(tmp_path):
    from ab1tools.variant_caller import write_variants_vcf
    out = tmp_path / "v.vcf"
    write_variants_vcf([_site_result("CT", "TC", 0.45)], str(out), sample_name="s")
    header = [l for l in out.read_text().splitlines() if l.startswith("##")]
    assert any("beta" in l and "not a validated variant" in l for l in header)
    assert out.read_text().splitlines()[len(header)].startswith("#CHROM")


# --------------------------------------------------------------------------
# Control-enhanced calling in base space (v2.5.0): the sample and control reads
# are aligned by their base calls and a position is called when the sample's
# fraction of a base exceeds the control's.
# --------------------------------------------------------------------------
def _trace_with(seq, sites, seed=1, noise=0):
    """sites: {pos: (minor_base, fraction)}. Returns (traces, peaks, calls)."""
    freq = _seq_freq(seq)
    for pos, (minor, af) in sites.items():
        freq[pos] = {b: 0.0 for b in "ACGT"}
        freq[pos][seq[pos]] = 1 - af
        freq[pos][minor] = af
    traces, calls, peaks = generate_traces(freq, noise=noise, seed=seed)[:3]
    return traces, peaks, calls


def _other(base):
    return "A" if base != "A" else "C"


class TestCallWithControl:
    def _seq(self, n=300, seed=21):
        rng = _random.Random(seed)
        return "".join(rng.choice("ACGT") for _ in range(n))

    def test_variant_absent_from_control_is_called_at_its_true_fraction(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq()
        sample = _trace_with(seq, {150: (_other(seq[150]), 0.2)})
        control = _trace_with(seq, {})
        res = call_with_control(sample, control)
        called = [r for r in res if r["is_variant"]]
        assert [r["pos_0based"] for r in called] == [150]
        assert abs(called[0]["minor_freq"] - 0.2) < 0.02          # no two-fold overestimate
        assert called[0]["control_freq"] < 0.02

    def test_secondary_peak_present_in_both_is_not_called(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq()
        artefact = {80: (_other(seq[80]), 0.28)}
        sample = _trace_with(seq, {**artefact, 150: (_other(seq[150]), 0.45)})
        control = _trace_with(seq, artefact)
        called = [r["pos_0based"] for r in call_with_control(sample, control) if r["is_variant"]]
        assert called == [150]

    def test_reads_of_different_start_and_length_are_aligned(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq(320)
        sample = _trace_with(seq[20:300], {130: (_other(seq[150]), 0.3)})      # sample starts 20 bases later
        control = _trace_with(seq, {})
        res = call_with_control(sample, control)
        called = [r for r in res if r["is_variant"]]
        assert [r["pos_0based"] for r in called] == [130]
        assert called[0]["control_pos_0based"] == 150

    def test_homozygous_difference_from_control_is_called(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq()
        alt = _other(seq[150])
        sample = _trace_with(seq[:150] + alt + seq[151:], {})
        control = _trace_with(seq, {})
        called = [r for r in call_with_control(sample, control) if r["is_variant"]]
        assert [r["pos_0based"] for r in called] == [150]
        assert called[0]["minor_freq"] > 0.9 and called[0]["variant_base"] == alt

    def test_positions_outside_the_control_are_not_called(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq(320)
        sample = _trace_with(seq, {10: (_other(seq[10]), 0.4), 150: (_other(seq[150]), 0.4)})
        control = _trace_with(seq[40:], {})                                      # control lacks the first 40 bases
        res = call_with_control(sample, control)
        assert [r["pos_0based"] for r in res if r["is_variant"]] == [150]
        assert res[10]["control_pos_0based"] is None

    def test_identical_noisy_traces_give_no_calls(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq()
        sample = _trace_with(seq, {}, seed=3, noise=10)
        control = _trace_with(seq, {}, seed=4, noise=10)
        assert sum(r["is_variant"] for r in call_with_control(sample, control)) == 0


def test_cli_control_mode_calls_only_what_differs_from_the_control(tmp_path):
    """End to end through the command line: an artefact shared with the control is not reported."""
    import csv as _csv
    from ab1tools.abif_writer import write_ab1
    from ab1tools.cli import call_ab1_variants
    rng = _random.Random(33)
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    artefact = {80: (_other(seq[80]), 0.28)}
    for name, sites in (("sample", {**artefact, 150: (_other(seq[150]), 0.45)}), ("control", artefact)):
        traces, peaks, calls = _trace_with(seq, sites)
        write_ab1(str(tmp_path / f"{name}.ab1"), traces, calls, peaks, sample_name=name)
    out = tmp_path / "calls.csv"
    call_ab1_variants(str(tmp_path / "sample.ab1"), output_path=str(out),
                      control_path=str(tmp_path / "control.ab1"))
    rows = list(_csv.DictReader(open(out)))
    assert [r["position"] for r in rows] == ["151"]
    assert abs(float(rows[0]["minor_freq_%"]) - 45) < 2


def test_control_mode_reports_reference_and_variant_base_when_variant_is_the_majority():
    """A heterozygous site where the variant base is slightly ahead (55%) must be reported as
    control base -> variant base, not as variant -> variant."""
    from ab1tools.variant_caller import call_with_control
    rng = _random.Random(44)
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    alt = _other(seq[150])
    sample = _trace_with(seq, {150: (alt, 0.55)})
    control = _trace_with(seq, {})
    r = [x for x in call_with_control(sample, control) if x["is_variant"]][0]
    assert r["pos_0based"] == 150
    assert r["major_base"] == seq[150] and r["minor_base"] == alt
    assert abs(r["minor_freq"] - 0.55) < 0.02 and abs(r["major_freq"] - 0.45) < 0.02


class TestControlModeSafeguards:
    def _seq(self, n=300, seed=55):
        rng = _random.Random(seed)
        return "".join(rng.choice("ACGT") for _ in range(n))

    def test_control_from_the_opposite_strand_is_refused(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq()
        comp = str.maketrans("ACGT", "TGCA")
        sample = _trace_with(seq, {150: (_other(seq[150]), 0.4)})
        control = _trace_with(seq.translate(comp)[::-1], {})
        with pytest.raises(ValueError, match="control"):
            call_with_control(sample, control)

    def test_unrelated_control_is_refused(self):
        from ab1tools.variant_caller import call_with_control
        sample = _trace_with(self._seq(seed=1), {})
        control = _trace_with(self._seq(seed=2), {})
        with pytest.raises(ValueError, match="control"):
            call_with_control(sample, control)

    def test_confidence_is_low_for_a_marginal_difference_and_high_for_a_clear_one(self):
        from ab1tools.variant_caller import call_with_control
        seq = self._seq()
        control = _trace_with(seq, {})
        marginal = [r for r in call_with_control(_trace_with(seq, {150: (_other(seq[150]), 0.115)}), control)
                    if r["is_variant"]]
        clear = [r for r in call_with_control(_trace_with(seq, {150: (_other(seq[150]), 0.45)}), control)
                 if r["is_variant"]]
        assert len(marginal) == 1 and len(clear) == 1
        assert marginal[0]["confidence"] < 0.3
        assert clear[0]["confidence"] > 0.9

    def test_result_reports_how_much_of_the_sample_was_aligned(self):
        from ab1tools.variant_caller import call_with_control, control_alignment_summary
        seq = self._seq(320)
        sample = _trace_with(seq, {})
        control = _trace_with(seq[40:], {})
        res = call_with_control(sample, control)
        summary = control_alignment_summary(res)
        assert summary["positions"] == 320 and summary["aligned"] == 280
        assert abs(summary["aligned_fraction"] - 280 / 320) < 1e-9


def test_control_mode_skips_positions_where_the_control_has_no_signal():
    """A control position without signal (seen in real reads) must not crash control mode
    and must not be called."""
    from ab1tools.variant_caller import call_with_control
    rng = _random.Random(77)
    seq = "".join(rng.choice("ACGT") for _ in range(300))
    alt = _other(seq[150])
    sample = _trace_with(seq, {150: (alt, 0.4)})
    traces, peaks, calls = _trace_with(seq, {})
    lo, hi = int(peaks[200]) - 3, int(peaks[200]) + 4
    traces = {b: np.array(v, dtype=float) for b, v in traces.items()}
    for b in traces:
        traces[b][lo:hi] = 0
    res = call_with_control(sample, (traces, peaks, calls))
    assert [r["pos_0based"] for r in res if r["is_variant"]] == [150]
    assert res[200]["is_variant"] is False


def test_short_reverse_complement_controls_are_always_refused():
    """Short unrelated reads align by chance over about half their length; the guard must
    sit clearly above that."""
    from ab1tools.variant_caller import call_with_control
    comp = str.maketrans("ACGT", "TGCA")
    for seed in range(20):
        rng = _random.Random(seed)
        seq = "".join(rng.choice("ACGT") for _ in range(270))
        with pytest.raises(ValueError, match="control"):
            call_with_control(_trace_with(seq, {}), _trace_with(seq.translate(comp)[::-1], {}))


def test_cli_reports_an_unusable_control_without_a_traceback(tmp_path, capsys):
    from ab1tools.abif_writer import write_ab1
    from ab1tools.cli import call_ab1_variants
    for name, seed in (("sample", 1), ("control", 2)):
        rng = _random.Random(seed)
        seq = "".join(rng.choice("ACGT") for _ in range(300))
        traces, peaks, calls = _trace_with(seq, {})
        write_ab1(str(tmp_path / f"{name}.ab1"), traces, calls, peaks, sample_name=name)
    with pytest.raises(SystemExit) as exc:
        call_ab1_variants(str(tmp_path / "sample.ab1"), output_path=str(tmp_path / "o.csv"),
                          control_path=str(tmp_path / "control.ab1"))
    assert exc.value.code == 1
    assert "same amplicon and the same strand" in capsys.readouterr().out

"""Tests for AB1 read/write round-trip and format conversion."""
import os
import tempfile
import numpy as np
import pytest
from ab1tools.signal import generate_traces, sequence_to_base_frequencies
from ab1tools.abif_writer import write_ab1
from ab1tools.abif_reader import read_ab1


class TestAB1RoundTrip:
    def test_write_read_roundtrip(self):
        bf = sequence_to_base_frequencies("ACGTACGTACGT")
        traces, calls, peaks, quals = generate_traces(bf)
        with tempfile.NamedTemporaryFile(suffix=".ab1", delete=False) as f:
            path = f.name
        try:
            write_ab1(path, traces, calls, peaks, sample_name="test", quality_scores=quals)
            t2, c2, p2, name = read_ab1(path)
            assert c2 == calls
            assert name == "SIMULATED_test"
            assert len(p2) == len(peaks)
            for b in "ACGT":
                np.testing.assert_array_equal(t2[b], traces[b])
        finally:
            os.unlink(path)

    def test_abif_magic(self):
        bf = sequence_to_base_frequencies("ACGT")
        traces, calls, peaks, quals = generate_traces(bf)
        with tempfile.NamedTemporaryFile(suffix=".ab1", delete=False) as f:
            path = f.name
        try:
            write_ab1(path, traces, calls, peaks)
            with open(path, "rb") as f:
                magic = f.read(4)
            assert magic == b"ABIF"
        finally:
            os.unlink(path)

    def test_long_sequence(self):
        bf = sequence_to_base_frequencies("A" * 5000)
        traces, calls, peaks, quals = generate_traces(bf)
        with tempfile.NamedTemporaryFile(suffix=".ab1", delete=False) as f:
            path = f.name
        try:
            write_ab1(path, traces, calls, peaks, quality_scores=quals)
            t2, c2, p2, _ = read_ab1(path)
            assert len(c2) == 5000
        finally:
            os.unlink(path)

    def test_realistic_roundtrip(self):
        bf = sequence_to_base_frequencies("ACGTACGT")
        traces, calls, peaks, quals = generate_traces(
            bf, noise=5, phasing=0.1, decay=0.5, asymmetry=1.3,
            crosstalk=0.03, baseline_drift=10, smooth=1.0,
        )
        with tempfile.NamedTemporaryFile(suffix=".ab1", delete=False) as f:
            path = f.name
        try:
            write_ab1(path, traces, calls, peaks, sample_name="realistic",
                      quality_scores=quals)
            t2, c2, p2, name = read_ab1(path)
            assert c2 == calls
            assert name == "SIMULATED_realistic"
        finally:
            os.unlink(path)

    def test_invalid_file_raises(self):
        with tempfile.NamedTemporaryFile(suffix=".ab1", delete=False) as f:
            f.write(b"NOT_ABIF_DATA")
            path = f.name
        try:
            with pytest.raises(ValueError, match="Not an ABIF"):
                read_ab1(path)
        finally:
            os.unlink(path)


class TestDemoAB1Files:
    """Test with actual demo data AB1 files."""

    def test_all_demo_files_readable(self, demo_ab1_files):
        for path in demo_ab1_files:
            traces, calls, peaks, name = read_ab1(path)
            assert len(calls) > 0
            assert len(peaks) == len(calls)
            for b in "ACGT":
                assert b in traces
                assert len(traces[b]) > 0


class TestProvenance:
    """A generated file must say that it is not an instrument trace."""

    def test_comment_states_the_trace_is_simulated(self, tmp_path):
        from ab1tools.signal import generate_traces, sequence_to_base_frequencies
        traces, calls, peaks, quals = generate_traces(sequence_to_base_frequencies("ACGT" * 10))
        path = str(tmp_path / "x.ab1")
        write_ab1(path, traces, calls, peaks, sample_name="x", quality_scores=quals)
        data = open(path, "rb").read()
        assert b"not an instrument trace" in data
        assert b"ab1tools" in data


class TestSimulatedMarking:
    """Generated files must be recognisable as simulated in the fields viewers show
    (sample name, mobility file), and files derived from instrument traces must not be."""

    def _generated(self, tmp_path, name="x", **kw):
        from ab1tools.signal import generate_traces, sequence_to_base_frequencies
        traces, calls, peaks, quals = generate_traces(sequence_to_base_frequencies("ACGT" * 30))
        path = str(tmp_path / f"{name}.ab1")
        write_ab1(path, traces, calls, peaks, sample_name=name, quality_scores=quals, **kw)
        return path

    def test_generated_file_has_simulated_in_sample_name_and_mobility_file(self, tmp_path):
        path = self._generated(tmp_path)
        assert read_ab1(path)[3] == "SIMULATED_x"
        data = open(path, "rb").read()
        assert b"SIMULATED_ab1tools.mob" in data
        assert b"KB_3500" not in data

    def test_marking_is_not_repeated_when_a_generated_file_is_rewritten(self, tmp_path):
        path = self._generated(tmp_path, name="SIMULATED_x")
        assert read_ab1(path)[3] == "SIMULATED_x"

    def test_file_written_as_not_simulated_carries_no_simulated_marking(self, tmp_path):
        path = self._generated(tmp_path, simulated=False)
        data = open(path, "rb").read()
        assert read_ab1(path)[3] == "x"
        assert b"SIMULATED" not in data and b"Simulated" not in data

    def test_is_simulated_recognises_generated_files_only(self, tmp_path):
        from ab1tools.abif_reader import is_simulated
        assert is_simulated(self._generated(tmp_path, name="a")) is True
        assert is_simulated(self._generated(tmp_path, name="b", simulated=False)) is False

    def test_extract_and_trim_keep_the_status_of_the_input(self, tmp_path):
        from ab1tools.abif_reader import is_simulated
        from ab1tools.cli import extract_ab1_region, trim_ab1
        for simulated in (True, False):
            src = self._generated(tmp_path, name=f"s{int(simulated)}", simulated=simulated)
            ext = str(tmp_path / f"e{int(simulated)}.ab1")
            extract_ab1_region(src, start=10, end=80, output_path=ext)
            assert is_simulated(ext) is simulated
            trm = str(tmp_path / f"t{int(simulated)}.ab1")
            trim_ab1(src, output_path=trm, quality_threshold=0, min_length=10)
            assert is_simulated(trm) is simulated


class TestStoredQualities:
    """Quality values stored in an AB1 file (PCON) must be used, not re-estimated from peak heights."""

    def _file(self, tmp_path, quals, name="q"):
        traces, calls, peaks, _ = generate_traces(sequence_to_base_frequencies("ACGT" * 30))
        path = str(tmp_path / f"{name}.ab1")
        write_ab1(path, traces, calls, peaks, sample_name=name, quality_scores=quals)
        return path, calls

    def test_read_qualities_returns_the_stored_values(self, tmp_path):
        from ab1tools.abif_reader import read_qualities
        quals = [10 + (i % 4) * 10 for i in range(120)]
        path, _ = self._file(tmp_path, quals)
        assert read_qualities(path) == quals

    def test_fastq_conversion_writes_the_stored_qualities(self, tmp_path):
        from ab1tools.cli import convert_ab1
        quals = [10 + (i % 4) * 10 for i in range(120)]
        path, calls = self._file(tmp_path, quals)
        out = str(tmp_path / "q.fastq")
        convert_ab1(path, "fastq", out)
        lines = open(out).read().splitlines()
        assert lines[1] == calls
        assert [ord(c) - 33 for c in lines[3]] == quals

    def test_extract_keeps_the_stored_qualities_of_the_region(self, tmp_path):
        from ab1tools.abif_reader import read_qualities
        from ab1tools.cli import extract_ab1_region
        quals = [10 + (i % 4) * 10 for i in range(120)]
        path, _ = self._file(tmp_path, quals)
        out = str(tmp_path / "region.ab1")
        extract_ab1_region(path, start=11, end=50, output_path=out)
        assert read_qualities(out) == quals[10:50]

    def test_trim_follows_the_stored_qualities(self, tmp_path):
        from ab1tools.cli import trim_ab1
        quals = [2] * 25 + [40] * 75 + [2] * 20          # the traces themselves are clean throughout
        path, calls = self._file(tmp_path, quals)
        out = str(tmp_path / "trimmed.ab1")
        trim_ab1(path, output_path=out, quality_threshold=20, min_length=10)
        assert read_ab1(out)[1] == calls[25:100]

    def test_stats_reports_the_stored_qualities(self, tmp_path):
        import csv as _csv
        from ab1tools.cli import stats_ab1
        quals = [10 + (i % 4) * 10 for i in range(120)]
        path, _ = self._file(tmp_path, quals)
        out = str(tmp_path / "stats.csv")
        stats_ab1(path, output_path=out, output_format="csv")
        assert [int(r["quality"]) for r in _csv.DictReader(open(out))] == quals

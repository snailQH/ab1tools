"""Chromatogram figures: each row must show the bases its title names.

Instrument AB1 files have an uneven distance between peaks, and the traces ab1tools
generates start with a few points of padding. Rows, axis labels and highlights therefore
have to come from the stored peak positions, never from "base number x distance".
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from ab1tools import visualize
from ab1tools.signal import generate_traces, sequence_to_base_frequencies


def uneven_trace(n_bases=300, seed=7):
    """A trace like an instrument file: 40 points of lead-in, peak distance 8 to 16."""
    rng = np.random.default_rng(seed)
    gaps = rng.integers(8, 17, size=n_bases - 1)
    peaks = [40] + [int(p) for p in 40 + np.cumsum(gaps)]
    length = peaks[-1] + 40
    x = np.arange(length)
    calls = "".join(rng.choice(list("ACGT"), size=n_bases))
    traces = {b: np.zeros(length) for b in "ACGT"}
    for base, pos in zip(calls, peaks):
        traces[base] += 1000 * np.exp(-0.5 * ((x - pos) / 2.0) ** 2)
    return {b: t.astype(np.int16) for b, t in traces.items()}, calls, peaks


@pytest.fixture
def figures(monkeypatch):
    """Keep the figures a plotting call makes, so their axes can be inspected."""
    plt.close("all")
    monkeypatch.setattr(visualize.plt, "close", lambda *a, **k: None)
    yield lambda: [plt.figure(n) for n in plt.get_fignums()]
    matplotlib.pyplot.close("all")


def bases_shown(ax, peaks):
    lo, hi = ax.get_xlim()
    return [i for i, p in enumerate(peaks) if lo <= p < hi]


def test_rows_show_the_requested_bases_when_peak_distance_varies(tmp_path, figures):
    traces, calls, peaks = uneven_trace()
    visualize.plot_chromatogram(traces, calls, peaks, str(tmp_path / "r.png"),
                                bases_per_row=50, base_range=(60, 159))
    axes = figures()[0].axes
    assert [ax.get_title() for ax in axes] == ["Bases 61–110", "Bases 111–160"]
    assert bases_shown(axes[0], peaks) == list(range(60, 110))
    assert bases_shown(axes[1], peaks) == list(range(110, 160))


def test_axis_numbers_sit_on_the_peaks_they_name(tmp_path, figures):
    traces, calls, peaks = uneven_trace()
    visualize.plot_chromatogram(traces, calls, peaks, str(tmp_path / "r.png"),
                                bases_per_row=50, base_range=(60, 159))
    ax = figures()[0].axes[0]
    figures()[0].canvas.draw()
    labels = {t.get_text(): pos for t, pos in zip(ax.get_xticklabels(), ax.get_xticks())}
    assert labels == {str(n): peaks[n - 1] for n in (70, 80, 90, 100, 110)}


def test_last_row_reaches_the_end_of_the_read(tmp_path, figures):
    traces, calls, peaks = uneven_trace()
    visualize.plot_chromatogram(traces, calls, peaks, str(tmp_path / "r.png"),
                                bases_per_row=100)
    axes = figures()[0].axes
    assert bases_shown(axes[0], peaks) == list(range(0, 100))
    assert bases_shown(axes[-1], peaks) == list(range(200, 300))


def test_generated_trace_rows_start_before_the_first_peak(tmp_path, figures):
    seq = "ACGT" * 30
    traces, calls, peaks, _ = generate_traces(sequence_to_base_frequencies(seq))
    visualize.plot_chromatogram(traces, calls, peaks, str(tmp_path / "g.png"),
                                bases_per_row=60)
    axes = figures()[0].axes
    assert bases_shown(axes[0], peaks) == list(range(0, 60))
    assert bases_shown(axes[1], peaks) == list(range(60, 120))
    lo, hi = axes[1].get_xlim()
    assert hi > peaks[-1] + 2            # the last peak is drawn whole, not cut at its top


def span_of(patch):
    try:
        return patch.get_x(), patch.get_x() + patch.get_width()
    except AttributeError:               # matplotlib < 3.9 draws axvspan as a polygon
        xs = patch.get_xy()[:, 0]
        return xs.min(), xs.max()


def test_hetero_highlight_covers_the_peak_of_the_site(tmp_path, figures):
    traces, calls, peaks = uneven_trace()
    site = {"pos_0based": 150, "pos_1based": 151, "major_base": "A", "major_freq": 0.6,
            "minor_base": "G", "minor_freq": 0.4}
    visualize.plot_hetero_windows(traces, calls, peaks, [site], [(140, 160)],
                                  str(tmp_path / "h.png"))
    ax = figures()[0].axes[0]
    assert bases_shown(ax, peaks) == list(range(140, 161))
    spans = [span_of(p) for p in ax.patches]
    assert len(spans) == 1
    lo, hi = spans[0]
    assert peaks[149] < lo < peaks[150] < hi < peaks[151]


def test_hetero_highlight_is_centred_on_generated_peaks(tmp_path, figures):
    seq = "ACGT" * 30
    traces, calls, peaks, _ = generate_traces(sequence_to_base_frequencies(seq))
    site = {"pos_0based": 50, "pos_1based": 51, "major_base": "G", "major_freq": 0.7,
            "minor_base": "T", "minor_freq": 0.3}
    visualize.plot_hetero_windows(traces, calls, peaks, [site], [(40, 60)],
                                  str(tmp_path / "h.png"))
    lo, hi = span_of(figures()[0].axes[0].patches[0])
    assert (lo + hi) / 2 == pytest.approx(peaks[50], abs=0.5)

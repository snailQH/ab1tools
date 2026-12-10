"""Glue between the page and ab1tools, run inside Pyodide.

Every public function takes plain values and returns a JSON string:
{"ok": true, ...} or {"ok": false, "error": "<message for the user>"}.
Input files are in /work/in, results are written to /work/out.
"""
import contextlib
import io
import json
import os
import shutil
import sys
import types
import zipfile

os.environ["MPLBACKEND"] = "Agg"

# ab1tools imports pysam for BAM input, which is not offered here.
if "pysam" not in sys.modules:
    sys.modules["pysam"] = types.ModuleType("pysam")


def _plot_not_ready(*_args, **_kwargs):
    raise RuntimeError("The plotting library is still loading.")


# matplotlib is loaded after the page is usable; until then a stand-in keeps
# `import ab1tools.cli` from pulling it in.
_stub = types.ModuleType("ab1tools.visualize")
_stub.plot_chromatogram = _plot_not_ready
_stub.plot_hetero_windows = _plot_not_ready
sys.modules["ab1tools.visualize"] = _stub

import ab1tools  # noqa: E402
from ab1tools import cli  # noqa: E402
from ab1tools.abif_reader import is_simulated, read_ab1, read_qualities  # noqa: E402
from ab1tools.signal import read_sequences  # noqa: E402

IN_DIR = "/work/in"
OUT_DIR = "/work/out"
TMP_DIR = "/work/tmp"

MAX_RECORDS = 50          # sequences turned into AB1 in one run
MAX_BASES = 6000          # per sequence: AB1 peak positions are 16-bit (10 points per base)
MAX_PLOT_BASES = 1200     # bases in one figure request


class UserError(Exception):
    """An error whose message is shown to the user as it is."""


def _reset(*dirs):
    for d in dirs:
        shutil.rmtree(d, ignore_errors=True)
        os.makedirs(d, exist_ok=True)


def _answer(func):
    def wrapper(*args):
        log = io.StringIO()
        try:
            with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
                result = func(*args)
            return json.dumps({"ok": True, **result})
        except UserError as exc:
            return json.dumps({"ok": False, "error": str(exc)})
        except Exception as exc:  # shown with its type so it can be reported
            return json.dumps({"ok": False, "error": f"{type(exc).__name__}: {exc}"})
    return wrapper


def _kind(path):
    with open(path, "rb") as fh:
        head = fh.read(4096)
    if not head.strip():
        raise UserError("This file is empty.")
    if head[:4] == b"ABIF":
        return "ab1"
    first = head.lstrip()[:1]
    if first == b">":
        return "fasta"
    if first == b"@":
        return "fastq"
    if head.lstrip()[:5] == b"LOCUS":
        return "genbank"
    raise UserError(
        "This file is not an AB1 trace (no ABIF header) and not FASTA, FASTQ or GenBank "
        "text (it does not start with '>', '@' or 'LOCUS').")


_cache = {"path": None, "records": None}


def _records(path, kind=None):
    """[(sequence, id)] for a FASTA, FASTQ or GenBank file; parsed once per loaded file."""
    if _cache["path"] == path:
        return _cache["records"]
    kind = kind or _kind(path)
    try:
        if kind == "genbank":
            from Bio import SeqIO
            parsed = [(str(r.seq), r) for r in SeqIO.parse(path, "genbank")]
            if not parsed:
                raise ValueError("no records found")
        else:
            parsed = read_sequences(path)
    except Exception as exc:
        raise UserError(f"The sequence file could not be read: {exc}")
    stem = _safe(os.path.splitext(os.path.basename(path))[0])
    # no name, or a generic one that a pipeline gives every record
    missing = ("", ".", "<unknown id>", "<unknown name>", "unknown", "unnamed", "plasmid")

    def label(rec, i):
        for value in (rec.id, rec.name):
            if value and value.lower() not in missing:
                return value
        return stem if len(parsed) == 1 else f"{stem}_{i + 1}"

    records = [(seq, label(rec, i)) for i, (seq, rec) in enumerate(parsed)]
    _cache["path"], _cache["records"] = path, records
    return records


def _safe(text):
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in text) or "sequence"


def _pick(records, record):
    """The records an action works on: one (index) or all (negative index)."""
    record = int(record)
    if record < 0:
        return records
    if record >= len(records):
        raise UserError("That sequence is not in the file.")
    return [records[record]]


def _write_fasta(records, path):
    """FASTA with ids made unique and safe for file names. Returns the ids."""
    seen, ids = {}, []
    with open(path, "w") as fh:
        for seq, rid in records:
            rid = _safe(rid)
            seen[rid] = seen.get(rid, 0) + 1
            if seen[rid] > 1:
                rid = f"{rid}_{seen[rid]}"
            ids.append(rid)
            fh.write(f">{rid}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")
    return ids


def _stem(name):
    return _safe(os.path.splitext(os.path.basename(name))[0])


def enable_plot():
    """Swap the stand-in for the real plotting module once matplotlib is loaded."""
    import importlib
    sys.modules.pop("ab1tools.visualize", None)
    real = importlib.import_module("ab1tools.visualize")
    cli.plot_chromatogram = real.plot_chromatogram
    cli.plot_hetero_windows = real.plot_hetero_windows
    return json.dumps({"ok": True})


def versions():
    import numpy
    return json.dumps({"ab1tools": ab1tools.__version__, "numpy": numpy.__version__,
                       "python": sys.version.split()[0]})


MAX_LISTED = 5000         # sequences listed for the chooser


@_answer
def inspect(name):
    path = os.path.join(IN_DIR, name)
    _cache["path"] = None
    kind = _kind(path)
    if kind == "ab1":
        try:
            info = cli.view_ab1(path, as_json=True)
            _, calls, peaks, _ = read_ab1(path)
        except Exception as exc:
            raise UserError(f"This AB1 file could not be read: {exc}")
        quals = read_qualities(path)
        gaps = {b - a for a, b in zip(peaks[:len(calls)], peaks[1:len(calls)])}
        return {
            "kind": "ab1",
            "sample": info["sample_name"],
            "bases": info["sequence_length"],
            "trace_points": info["trace_length"],
            "gc": info["gc_content_%"],
            "composition": info["base_composition"],
            "simulated": bool(is_simulated(path)),
            # instrument traces never have exactly even peak spacing
            "even_spacing": len(calls) > 20 and len(gaps) == 1,
            "has_quality": quals is not None,
            "mean_quality": round(sum(quals) / len(quals), 1) if quals else None,
        }
    records = _records(path, kind)
    lengths = [len(seq) for seq, _ in records]
    return {
        "kind": kind,
        "records": len(records),
        "bases": lengths[0],
        "total_bases": sum(lengths),
        "longest": max(lengths),
        "first_id": records[0][1],
        "list": [[rid, len(seq)] for seq, rid in records[:MAX_LISTED]],
    }


def _sequence_to_ab1(records, out_dir, name=None):
    """One simulated AB1 per record. Returns the AB1 paths."""
    if len(records) > MAX_RECORDS:
        raise UserError(f"This file has {len(records):,} sequences. At most {MAX_RECORDS} can be "
                        "turned into AB1 files in one run; choose one sequence instead.")
    too_long = [rid for seq, rid in records if len(seq) > MAX_BASES]
    if too_long:
        raise UserError(f"Sequence '{too_long[0]}' is longer than {MAX_BASES:,} bases, the most "
                        "one AB1 file can hold. Choose that sequence on its own to write a "
                        "region of it.")
    fasta = os.path.join(TMP_DIR, "selected.fasta")
    _write_fasta(records, fasta)
    paths, _ = cli.convert_sequence(fasta, out_dir, sample_name=name, no_plot=True)
    return paths


@_answer
def convert(name, target, record, start, end):
    path = os.path.join(IN_DIR, name)
    kind = _kind(path)
    _reset(OUT_DIR, TMP_DIR)
    stem = _stem(name)
    if kind == "ab1":
        if target not in ("fasta", "fastq", "csv"):
            raise UserError("An AB1 file can be converted to FASTA, FASTQ or CSV.")
        out = os.path.join(OUT_DIR, f"{stem}.{target}")
        cli.convert_ab1(path, target, out)
        note = ""
        if target == "fastq":
            note = ("Quality values are the ones stored in the AB1 file."
                    if read_qualities(path) is not None else
                    "This AB1 file stores no quality values, so they were estimated from peak height.")
        with open(out) as fh:
            preview = fh.read(1200)
        return {"files": [os.path.basename(out)], "note": note, "preview": preview}

    records = _records(path, kind)
    chosen = _pick(records, record)
    one_of_many = len(chosen) == 1 and len(records) > 1
    label = _safe(chosen[0][1]) if one_of_many else stem
    if target == "fasta":
        if kind == "fasta":
            raise UserError("This file is already FASTA.")
        out = os.path.join(OUT_DIR, f"{label}.fasta")
        _write_fasta(chosen, out)
        with open(out) as fh:
            preview = fh.read(1200)
        return {"files": [os.path.basename(out)], "note": "", "preview": preview}
    if target != "ab1":
        raise UserError("A sequence file can be converted to AB1 or FASTA.")
    note = ("The traces in these AB1 files are simulated from the sequence. "
            "They are not a Sanger run, and each file is labelled SIMULATED.")
    if len(chosen) == 1 and len(chosen[0][0]) > MAX_BASES:
        # One AB1 file cannot hold the whole sequence: write the chosen region.
        seq, rid = chosen[0]
        n = len(seq)
        start = max(1, int(start or 1))
        end = min(n, int(end or n))
        if start > n or end < start:
            raise UserError(f"The region must lie within bases 1 to {n:,}.")
        if end - start + 1 > MAX_BASES:
            raise UserError(f"This sequence has {n:,} bases; one AB1 file can hold {MAX_BASES:,}. "
                            "Set First base and Last base to the region you need "
                            f"(you asked for {end - start + 1:,} bases).")
        label = f"{label}_bases_{start}-{end}"
        chosen = [(seq[start - 1:end], label)]
        note = (f"This AB1 holds bases {start:,} to {end:,} of {n:,}, the region set under "
                "First base and Last base; base 1 in the file is base "
                f"{start:,} of the sequence. " + note)
    paths = _sequence_to_ab1(chosen, TMP_DIR, label if len(chosen) == 1 else None)
    if len(paths) == 1:
        out = os.path.join(OUT_DIR, f"{label}_simulated.ab1")
        shutil.move(paths[0], out)
        return {"files": [os.path.basename(out)], "note": note, "preview": ""}
    out = os.path.join(OUT_DIR, f"{stem}_simulated_ab1.zip")
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
        for p in paths:
            base = os.path.splitext(os.path.basename(p))[0]
            zf.write(p, f"{base}_simulated.ab1")
    return {"files": [os.path.basename(out)], "note": note, "preview": "",
            "count": len(paths)}


def _draw(traces, base_calls, peaks, out, title, start0, end0, bases_per_row, dpi=150,
          offset=0):
    """Chromatogram pages for bases start0..end0 (0-based, inclusive). `offset` is added
    to the base numbers shown, for a trace that covers only part of a sequence.

    Rows are cut at the real peak positions, so the figure is right for instrument files,
    where the distance between peaks varies (as ab1tools `plot-ab1` does since 2.5.5; this
    function adds `offset` and keeps the scale of a short last row). Each row is drawn
    with ab1tools' own panel function, so the style is the same.
    """
    import matplotlib.pyplot as plt
    import numpy as np
    from ab1tools import visualize as viz

    n = len(base_calls)
    trace_len = len(traces["A"])
    gaps = np.diff(peaks) if n > 1 else np.array([10])
    step = float(np.median(gaps)) or 10.0

    def edge(i):
        """Trace position of the boundary before base i."""
        if i <= 0:
            return max(0, int(round(peaks[0] - step / 2)))
        if i >= n:
            return min(trace_len, int(round(peaks[-1] + step / 2)) + 1)
        return int(round((peaks[i - 1] + peaks[i]) / 2))

    rows = [(s, min(s + bases_per_row, end0 + 1)) for s in range(start0, end0 + 1, bases_per_row)]
    full_width = int(round(step * bases_per_row)) if len(rows) > 1 else None
    pages = [rows[i:i + 4] for i in range(0, len(rows), 4)]
    stem, ext = os.path.splitext(out)
    paths = []
    for p, page in enumerate(pages):
        fig, axes = plt.subplots(len(page), 1, figsize=(20, 3 * len(page)), squeeze=False)
        label = f" (page {p + 1}/{len(pages)})" if len(pages) > 1 else ""
        fig.suptitle(f"{title}{label}", fontsize=13, fontweight="bold", y=0.99)
        for r, (bs, be) in enumerate(page):
            ax = axes[r, 0]
            xlo, xhi = edge(bs), edge(be)
            viz._plot_trace_panel(ax, traces, base_calls, peaks, 1, xlo, xhi,
                                  f"Bases {bs + 1 + offset}\u2013{be + offset}", show_bases=True,
                                  linewidth=1.0, base_fontsize=6, show_pos_numbers=False)
            if full_width and xhi - xlo < full_width:
                ax.set_xlim(xlo, xlo + full_width)     # a short last row keeps the scale
            ticks = [i for i in range(bs, be) if (i + 1 + offset) % 10 == 0]
            ax.set_xticks([peaks[i] for i in ticks])
            ax.set_xticklabels([str(i + 1 + offset) for i in ticks], fontsize=8)
            if r == 0:
                ax.legend(loc="upper right", fontsize=7)
        axes[-1, 0].set_xlabel("Base position", fontsize=9)
        plt.tight_layout(rect=[0, 0, 1, 0.97])
        path = out if p == 0 else f"{stem}_p{p + 1}{ext}"
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        plt.close(fig)
        paths.append(path)
    return paths


def _range(start, end, n):
    start = max(1, int(start or 1))
    end = min(n, int(end or n))
    if start > n:
        raise UserError(f"The start position is beyond the last base ({n:,}).")
    if end < start:
        raise UserError("The end position must not be before the start position.")
    if end - start + 1 > MAX_PLOT_BASES:
        raise UserError(f"Please plot at most {MAX_PLOT_BASES:,} bases at a time "
                        f"(you asked for {end - start + 1:,}).")
    return start, end


@_answer
def plot(name, start, end, bases_per_row, record):
    path = os.path.join(IN_DIR, name)
    kind = _kind(path)
    _reset(OUT_DIR, TMP_DIR)
    bases_per_row = max(20, min(200, int(bases_per_row or 50)))
    if kind == "ab1":
        traces, base_calls, peaks, sample = read_ab1(path)
        peaks = [int(x) for x in peaks[:len(base_calls)]]
        base_calls = base_calls[:len(peaks)]
        n = len(base_calls)
        if n == 0:
            raise UserError("This file has no base calls to plot.")
        start, end = _range(start, end, n)
        out = os.path.join(OUT_DIR, f"{_stem(name)}_bases_{start}-{end}.png")
        pngs = _draw(traces, base_calls, peaks, out, f"{sample} \u2014 bases {start}\u2013{end}",
                     start - 1, end - 1, bases_per_row)
        simulated = bool(is_simulated(path))
    else:
        # Only the requested window is simulated, so a sequence of any length can be plotted.
        from ab1tools.signal import generate_traces, sequence_to_base_frequencies
        records = _records(path, kind)
        seq, rid = _pick(records, max(0, int(record)))[0]
        n = len(seq)
        if n == 0:
            raise UserError("This sequence is empty.")
        start, end = _range(start, end, n)
        traces, base_calls, peaks, _ = generate_traces(sequence_to_base_frequencies(seq[start - 1:end]))
        label = _safe(rid) if len(records) > 1 else _stem(name)
        out = os.path.join(OUT_DIR, f"{label}_simulated_bases_{start}-{end}.png")
        pngs = _draw(traces, base_calls, [int(x) for x in peaks], out,
                     f"SIMULATED_{label} \u2014 bases {start}\u2013{end}",
                     0, end - start, bases_per_row, offset=start - 1)
        simulated = True
    return {"files": [os.path.basename(p) for p in pngs], "start": start, "end": end,
            "bases": n, "simulated": simulated}

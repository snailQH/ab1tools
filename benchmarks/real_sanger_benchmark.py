"""Benchmark the trace-based SNP caller (SDVC) on instrument-derived Sanger
traces with known genotypes.

Data: Zenodo record 13756482 (CC BY 4.0), "Sanger sequencing of target and
off-target genomic regions for gene-edited iPSC clones with SETBP1 genetic
variants". Clonal iPSC lines carry a heterozygous knock-in SNV (HDR/WT) or are
wild type (WT/WT) at the edited site; the sample sheet gives the genotype and
the two allele sequences for every on-target trace.

    python benchmarks/real_sanger_benchmark.py \
        --data zenodo_13756482 --out results

Truth used:
  - at the edited site, HDR/WT clones are heterozygous (expected fraction
    about 50%) and WT/WT clones are homozygous;
  - every other position of an on-target trace is expected to be homozygous in
    a clonal line, so calls elsewhere are counted as false ("other calls").
    Germline heterozygous positions of the parental line would be an exception;
    none is apparent (recurrent other calls have fractions of 20-35% in
    wild-type and edited clones alike, not about 50%).

"Read core" skips the first 60 and last 30 base calls. In control mode every
trace is called against a wild-type trace of another clone for the same
amplicon and strand.

Writes real_sanger_sites_<tag>.csv (one row per on-target trace) and
real_sanger_summary_<tag>.csv (one row per caller setting).
"""
import argparse
import collections
import csv
import os

import numpy as np
import openpyxl
from Bio import SeqIO

from ab1tools.abif_reader import read_ab1
from ab1tools.variant_caller import VariantCaller, call_with_control

SHEET = "SETBP1 clones genetic variant sanger sequencing.xlsx"
COMP = str.maketrans("ACGT", "TGCA")
IUPAC_MIXED = set("RYKMSWBDHV")


def revcomp(s):
    return s.translate(COMP)[::-1]


def load_sheet(data):
    ws = openpyxl.load_workbook(os.path.join(data, SHEET), data_only=True).active
    out = []
    for clone, short, variant, hdr, wt, genotype, fname in ws.iter_rows(min_row=2, max_col=7, values_only=True):
        if not clone or not fname:
            continue
        hdr, wt = hdr.strip().upper(), wt.strip().upper()
        if len(wt) == len(hdr) + 1:            # the sheet's WT sequences carry one extra leading base
            wt = wt[1:]
        out.append({"clone": clone.strip(), "short": short.strip(), "variant": (variant or "").strip(),
                    "hdr": hdr, "wt": wt, "genotype": genotype.strip(), "file": fname.strip()})
    return out


def locate(calls, wt, hdr):
    """Find the edited site in a read. Returns (strand, 0-based read index, wt base, hdr base)
    in read orientation, or None. The site is the first difference between the allele
    sequences; it is anchored by the 12 bases on either side, which are identical in both."""
    for strand, w, h in (("+", wt, hdr), ("-", revcomp(wt), revcomp(hdr))):
        diffs = [i for i, (a, b) in enumerate(zip(w, h)) if a != b]
        for i in diffs:
            left, right = w[max(0, i - 12):i], w[i + 1:i + 13]
            k = calls.find(left)
            if len(left) >= 8 and k >= 0:
                return strand, k + len(left), w[i], h[i]
            k = calls.find(right)
            if len(right) >= 8 and k >= 1:
                return strand, k - 1, w[i], h[i]
    return None


def flank_quality(quals, i, half=10):
    lo, hi = max(0, i - half), min(len(quals), i + half + 1)
    values = quals[lo:i] + quals[i + 1:hi]
    return float(np.mean(values)) if values else 0.0


CORE = (60, 30)      # bases skipped at the start and end of a read when "core" is requested


def in_core(i, n, core):
    return (not core) or (CORE[0] <= i < n - CORE[1])


def evaluate(data, min_flank_q, min_conf, threshold, core=False):
    """Return per-trace rows for one caller setting."""
    rows = []
    for s in load_sheet(data):
        path = os.path.join(data, s["file"])
        if not os.path.exists(path):
            continue
        traces, calls, peaks, _ = read_ab1(path)
        quals = list(SeqIO.read(path, "abi").letter_annotations["phred_quality"])
        res = VariantCaller(traces, peaks, calls, min_threshold=threshold).call_variants()
        site = locate(calls, s["wt"], s["hdr"])

        def keep(r):
            return (r["is_variant"] and r["confidence"] >= min_conf
                    and in_core(r["pos_0based"], len(calls), core)
                    and flank_quality(quals, r["pos_0based"]) >= min_flank_q)
        called = [r for r in res if keep(r)]
        evaluable = [i for i in range(len(calls)) if in_core(i, len(calls), core)
                     and flank_quality(quals, i) >= min_flank_q]
        row = {"file": s["file"], "clone": s["short"], "genotype": s["genotype"], "variant": s["variant"],
               "read_length": len(calls), "evaluable_positions": len(evaluable),
               "site_found": "yes" if site else "no"}
        if site:
            strand, pos, wt_b, hdr_b = site
            r = res[pos]
            pair = {r["major_base"], r["minor_base"]}
            row.update({
                "strand": strand, "site_pos_1based": pos + 1, "wt_base": wt_b, "hdr_base": hdr_b,
                "basecall": calls[pos], "basecaller_mixed": "yes" if calls[pos] in IUPAC_MIXED else "no",
                "site_quality": quals[pos], "site_flank_quality": round(flank_quality(quals, pos), 1),
                "site_minor_fraction": r["minor_freq"], "site_alleles_match": "yes" if pair == {wt_b, hdr_b} else "no",
                "site_called": "yes" if keep(r) else "no", "site_confidence": r["confidence"],
                "other_calls": sum(1 for c in called if c["pos_0based"] != pos),
                "other_call_positions": ";".join(str(c["pos_1based"]) for c in called if c["pos_0based"] != pos)[:400],
            })
        else:
            row.update({"other_calls": len(called)})
        rows.append(row)
    return rows


def evaluate_control(data, min_difference, threshold=0.05, min_flank_q=0, core=False):
    """Control-enhanced mode: every trace is called against a wild-type trace of
    another clone for the same amplicon and strand."""
    loaded = []
    for s in load_sheet(data):
        path = os.path.join(data, s["file"])
        if not os.path.exists(path):
            continue
        traces, calls, peaks, _ = read_ab1(path)
        quals = list(SeqIO.read(path, "abi").letter_annotations["phred_quality"])
        site = locate(calls, s["wt"], s["hdr"])
        if site:
            loaded.append((s, traces, calls, peaks, quals, site))
    rows = []
    for s, traces, calls, peaks, quals, site in loaded:
        controls = [x for x in loaded if x[0]["hdr"] == s["hdr"] and x[5][0] == site[0]
                    and x[0]["genotype"].startswith("WT") and x[0]["file"] != s["file"]]
        if not controls:
            continue
        c = controls[0]
        res = call_with_control((traces, peaks, calls), (c[1], c[3], c[2]),
                                min_threshold=threshold, min_difference=min_difference)

        def keep(r):
            return (r["is_variant"] and in_core(r["pos_0based"], len(calls), core)
                    and flank_quality(quals, r["pos_0based"]) >= min_flank_q)
        strand, pos, wt_b, hdr_b = site
        r = res[pos]
        called = [x for x in res if keep(x)]
        evaluable = [x for x in res if x["control_pos_0based"] is not None
                     and in_core(x["pos_0based"], len(calls), core)
                     and flank_quality(quals, x["pos_0based"]) >= min_flank_q]
        rows.append({
            "file": s["file"], "clone": s["short"], "genotype": s["genotype"], "variant": s["variant"],
            "control_file": c[0]["file"], "read_length": len(calls),
            "evaluable_positions": len(evaluable), "site_found": "yes", "strand": strand,
            "site_pos_1based": pos + 1, "wt_base": wt_b, "hdr_base": hdr_b,
            "site_minor_fraction": r["minor_freq"], "site_control_fraction": r["control_freq"],
            "site_alleles_match": "yes" if r["variant_base"] == hdr_b else "no",
            "site_called": "yes" if keep(r) else "no", "site_confidence": r["confidence"],
            "other_calls": sum(1 for x in called if x["pos_0based"] != pos),
            "other_call_positions": ";".join(str(x["pos_1based"]) for x in called if x["pos_0based"] != pos)[:400],
        })
    return rows


def summarise(rows, label):
    found = [r for r in rows if r["site_found"] == "yes"]
    het = [r for r in found if r["genotype"].startswith("HDR")]
    wt = [r for r in found if r["genotype"].startswith("WT")]
    tp = sum(r["site_called"] == "yes" and r["site_alleles_match"] == "yes" for r in het)
    fp_site = sum(r["site_called"] == "yes" for r in wt)
    other = sum(int(r["other_calls"]) for r in found)
    positions = sum(int(r["evaluable_positions"]) for r in found)
    fractions = [float(r["site_minor_fraction"]) for r in het if r["site_called"] == "yes"]
    return {"setting": label, "traces": len(rows), "site_located": len(found),
            "het_traces": len(het), "het_detected": tp,
            "sensitivity": round(tp / len(het), 3) if het else "",
            "wt_traces": len(wt), "wt_called_at_site": fp_site,
            "other_calls": other, "evaluable_positions": positions,
            "other_calls_per_kb": round(1000 * other / positions, 2) if positions else "",
            "median_minor_fraction_at_het": round(float(np.median(fractions)), 3) if fractions else ""}


SETTINGS = [
    ("control-free, whole read", dict(min_flank_q=0, min_conf=0.0, threshold=0.05)),
    ("control-free, whole read, PASS only", dict(min_flank_q=0, min_conf=0.5, threshold=0.05)),
    ("control-free, read core", dict(min_flank_q=0, min_conf=0.0, threshold=0.05, core=True)),
    ("control-free, read core, threshold 10%", dict(min_flank_q=0, min_conf=0.0, threshold=0.10, core=True)),
    ("control-free, read core, threshold 20%", dict(min_flank_q=0, min_conf=0.0, threshold=0.20, core=True)),
    ("control-free, read core, threshold 30%", dict(min_flank_q=0, min_conf=0.0, threshold=0.30, core=True)),
]
CONTROL_SETTINGS = [
    ("with control, whole read", dict(min_difference=0.10)),
    ("with control, read core", dict(min_difference=0.10, core=True)),
    ("with control, read core, difference 15%", dict(min_difference=0.15, core=True)),
    ("with control, read core, difference 20%", dict(min_difference=0.20, core=True)),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", default="zenodo13756482")
    args = ap.parse_args()
    summaries, per_setting = [], {}
    for label, kw in SETTINGS:
        rows = evaluate(args.data, **kw)
        per_setting[label] = rows
        summaries.append(summarise(rows, label))
    control_detail = None
    for label, kw in CONTROL_SETTINGS:
        rows = evaluate_control(args.data, **kw)
        if control_detail is None:
            control_detail = rows
        summaries.append(summarise(rows, label))
    os.makedirs(args.out, exist_ok=True)
    cfields = []
    for r in control_detail:
        for k in r:
            if k not in cfields:
                cfields.append(k)
    with open(os.path.join(args.out, f"real_sanger_sites_control_{args.tag}.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cfields)
        w.writeheader()
        w.writerows(control_detail)
    detail = per_setting["control-free, whole read"]
    fields = []
    for r in detail:
        for k in r:
            if k not in fields:
                fields.append(k)
    with open(os.path.join(args.out, f"real_sanger_sites_{args.tag}.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(detail)
    with open(os.path.join(args.out, f"real_sanger_summary_{args.tag}.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summaries[0]))
        w.writeheader()
        w.writerows(summaries)
    for r in control_detail:
        print({k: r.get(k) for k in ("file", "genotype", "control_file", "site_minor_fraction",
                                     "site_control_fraction", "site_alleles_match", "site_called",
                                     "other_calls", "other_call_positions")})
    print()
    for s in summaries:
        print(s)
    # recurrent positions across traces of the default run (possible germline heterozygous sites)
    rec = collections.Counter()
    for r in detail:
        for p in (r.get("other_call_positions") or "").split(";"):
            if p:
                rec[(r["variant"] or "wt-amplicon", p)] += 1
    print("\nmost recurrent other positions (amplicon variant label, read position, traces):",
          rec.most_common(8))


if __name__ == "__main__":
    main()

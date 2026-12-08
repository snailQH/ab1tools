"""Validation on the public demo set.

Tier 3 (real reads): concordance between pileup-based heterozygous sites
(`ab1tools smart`) and trace-based calls (`ab1tools call`, SDVC) on the AB1
files generated from the same samples.
Tiers 1 and 2: recovery of the known truth by both methods.

    python benchmarks/concordance.py --demo demo_data --work WORK --out OUT
"""
import argparse
import csv
import glob
import os
import subprocess
import sys


def concordance(smart_sites, sdvc_sites):
    """Both arguments are sets of (sample, pos_1based)."""
    if not smart_sites:
        raise ValueError("no mixed sites: concordance is undefined")
    both = smart_sites & sdvc_sites
    return {"n_smart": len(smart_sites), "n_sdvc": len(sdvc_sites), "n_both": len(both),
            "concordance": len(both) / len(smart_sites)}


def truth_recovery(truth_rows, calls, samples, real_read_samples=()):
    """truth_rows: dicts with sample, pos_1based, af_expected (strings from CSV).
    calls: {(sample, pos_1based): called minor frequency}.
    Returns one row per truth site, one per extra call, one summary per sample.

    An extra call in a simulated sample is a false positive. In a sample made
    of real reads (real_read_samples) it is a background site: the reads carry
    natural mixed positions of their own, so it cannot be scored as an error."""
    rows, truth_keys = [], set()
    per_sample = {s: {"n_truth": 0, "n_detected": 0, "n_extra": 0} for s in samples}
    for t in truth_rows:
        key = (t["sample"], int(t["pos_1based"]))
        truth_keys.add(key)
        hit = key in calls
        per_sample[t["sample"]]["n_truth"] += 1
        per_sample[t["sample"]]["n_detected"] += hit
        rows.append({"kind": "truth", "sample": t["sample"], "pos_1based": key[1],
                     "af_expected": t["af_expected"], "detected": "yes" if hit else "no",
                     "af_called": round(calls[key], 3) if hit else ""})
    for (sample, pos), af in sorted(calls.items()):
        if (sample, pos) not in truth_keys and sample in per_sample:
            per_sample[sample]["n_extra"] += 1
            kind = "background_site" if sample in real_read_samples else "false_positive"
            rows.append({"kind": kind, "sample": sample, "pos_1based": pos,
                         "af_expected": "", "detected": "", "af_called": round(af, 3)})
    for sample in samples:
        c = per_sample[sample]
        real = sample in real_read_samples
        rows.append({"kind": "sample_summary", "sample": sample, "n_truth": c["n_truth"],
                     "n_detected": c["n_detected"],
                     "n_false_positive": "" if real else c["n_extra"],
                     "n_background": c["n_extra"] if real else ""})
    return rows


def sites_table(smart, sdvc):
    """Every site called by either method, with the frequency each reported."""
    return [{"sample": s, "pos_1based": p,
             "af_smart": round(smart[(s, p)], 3) if (s, p) in smart else "",
             "af_sdvc": round(sdvc[(s, p)], 3) if (s, p) in sdvc else ""}
            for s, p in sorted(set(smart) | set(sdvc))]


# --------------------------------------------------------------------------- CLI

TIER3 = ["barcode06", "barcode07", "barcode08"]
TRUTH_SAMPLES = ["barcode01", "barcode02", "barcode03", "barcode04", "barcode05"]
SEMI_REAL = ["barcode04", "barcode05"]


def _ab1tools(*args):
    subprocess.run([sys.executable, "-c", "from ab1tools.cli import main; main()", *args],
                   check=True, capture_output=True)


def _read_sites(csv_path):
    """{(sample, pos_1based): minor frequency in [0, 1]} from an ab1tools site CSV."""
    with open(csv_path) as fh:
        return {(r["sample"], int(r["position"])): float(r["minor_freq_%"]) / 100
                for r in csv.DictReader(fh)}


def run(demo_dir, work_dir, out_dir, version, smart_min_freq=0.05, call_threshold=0.05):
    analysis = os.path.join(demo_dir, "input", "Analysis")
    smart_dir = os.path.join(work_dir, "smart")
    call_dir = os.path.join(work_dir, "call")
    os.makedirs(call_dir, exist_ok=True)
    _ab1tools("smart", analysis, "-o", smart_dir, "--no-plot", "--min-minor-freq", str(smart_min_freq))
    smart = _read_sites(os.path.join(smart_dir, "heterozygous_sites.csv"))
    sdvc = {}
    for ab1 in sorted(glob.glob(os.path.join(smart_dir, "*.ab1"))):
        sample = os.path.basename(ab1)[:-4]
        out_csv = os.path.join(call_dir, f"{sample}.variants.csv")
        if os.path.exists(out_csv):
            os.remove(out_csv)
        _ab1tools("call", ab1, "-o", out_csv, "--threshold", str(call_threshold))
        if os.path.exists(out_csv):
            for (_, pos), af in _read_sites(out_csv).items():
                sdvc[(sample, pos)] = af

    # tier 3: smart (pileup) vs SDVC (trace)
    rows, all_smart, all_sdvc = [], set(), set()
    for sample in TIER3:
        s = {k for k in smart if k[0] == sample}
        d = {k for k in sdvc if k[0] == sample}
        rows.append({"sample": sample, **concordance(s, d)})
        all_smart |= s
        all_sdvc |= d
    rows.append({"sample": "total", **concordance(all_smart, all_sdvc)})
    os.makedirs(out_dir, exist_ok=True)
    conc_path = os.path.join(out_dir, f"demo_concordance_v{version}.csv")
    with open(conc_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "n_smart", "n_sdvc", "n_both", "concordance"])
        w.writeheader()
        for r in rows:
            r["concordance"] = round(r["concordance"], 4)
            w.writerow(r)

    sites_path = os.path.join(out_dir, f"demo_sites_v{version}.csv")
    with open(sites_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["sample", "pos_1based", "af_smart", "af_sdvc"])
        w.writeheader()
        w.writerows(sites_table(smart, sdvc))

    # tiers 1 and 2: recovery of known truth, by both methods
    truth = []
    for tier in (1, 2):
        with open(os.path.join(demo_dir, "truth", f"tier{tier}_truth.csv")) as fh:
            truth += list(csv.DictReader(fh))
    kind = {(t["sample"], int(t["pos_1based"])): ("snp" if len(t["ref"]) == len(t["alt"]) else "indel")
            for t in truth}
    rec_path = os.path.join(out_dir, f"demo_truth_recovery_v{version}.csv")
    fields = ["method", "kind", "sample", "pos_1based", "variant_type", "af_expected", "detected",
              "af_called", "n_truth", "n_detected", "n_false_positive", "n_background"]
    with open(rec_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for method, calls in (("smart_pileup", smart), ("sdvc_trace", sdvc)):
            for r in truth_recovery(truth, calls, TRUTH_SAMPLES, SEMI_REAL):
                r["method"] = method
                if r["kind"] == "truth":
                    r["variant_type"] = kind[(r["sample"], r["pos_1based"])]
                w.writerow(r)
    return conc_path, rec_path, sites_path


def main():
    ap = argparse.ArgumentParser(description="Validation on the ab1tools demo set")
    ap.add_argument("--demo", required=True, help="demo_data directory")
    ap.add_argument("--work", required=True, help="scratch directory for AB1 and call files")
    ap.add_argument("--out", required=True, help="directory for the two result tables")
    ap.add_argument("--version", default="2.4.0")
    ap.add_argument("--smart-min-freq", type=float, default=0.05)
    ap.add_argument("--call-threshold", type=float, default=0.05)
    args = ap.parse_args()
    for path in run(args.demo, args.work, args.out, args.version, args.smart_min_freq, args.call_threshold):
        print(path)


if __name__ == "__main__":
    main()

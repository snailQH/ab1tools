"""Compare mixed positions in the real-read demo samples with the known
differences between the 16S rRNA operon copies of the same strain.

ZymoBIOMICS publishes every 16S copy of each strain in its community standard.
Where the copies of one strain differ, reads of that strain must show a mixed
position whose minor-allele fraction is about (copies with the minor base) /
(number of copies). This gives an external truth for the pileup-based
detection (`smart`) that does not come from ab1tools.

    python benchmarks/operon_truth.py --demo demo_data \
        --refs zymo_16S.fasta --out results

Writes demo_operon_truth_v<version>.csv (one row per expected site and one per
detected site without a copy difference) and prints a summary.
"""
import argparse
import collections
import csv
import os

import mappy
import pysam

SPECIES = {"barcode04": "Salmonella_enterica", "barcode06": "Salmonella_enterica",
           "barcode05": "Bacillus_subtilis", "barcode07": "Bacillus_subtilis"}
MIN_FREQ = 0.05           # smart mode's default threshold


def read_fasta(path):
    seqs, name = collections.OrderedDict(), None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def copy_bases(consensus, copy):
    """{consensus position (0-based): base of this operon copy} over aligned matches/mismatches."""
    aligner = mappy.Aligner(seq=consensus, preset="map-ont")
    hit = next((h for h in aligner.map(copy) if h.is_primary and h.strand == 1), None)
    if hit is None:
        return {}
    out, r, q = {}, hit.r_st, hit.q_st
    for length, op in hit.cigar:
        if op in (0, 7, 8):
            for k in range(length):
                out[r + k] = copy[q + k]
            r += length
            q += length
        elif op == 1:
            q += length
        elif op in (2, 3):
            r += length
    return out


def analyse(sample, species, demo, refs, spiked):
    cons_path = os.path.join(demo, "input", "Analysis", sample, "consensus", "consensus.fastq")
    with open(cons_path) as fh:
        fh.readline()
        consensus = fh.readline().strip().upper()
    copies = [seq for name, seq in refs.items() if name.startswith(species + "_16S")]
    per_copy = [copy_bases(consensus, c) for c in copies]
    bam = pysam.AlignmentFile(os.path.join(demo, "input", "Analysis", sample, "alignments",
                                           f"{sample}.aligned.sorted.bam"))
    cov = bam.count_coverage(sample, quality_threshold=0)          # A, C, G, T
    rows, expected_positions = [], set()
    for pos in range(len(consensus)):
        bases = [pc[pos] for pc in per_copy if pos in pc]
        depth = sum(cov[k][pos] for k in range(4))
        if depth == 0:
            continue
        freq = {b: cov[k][pos] / depth for k, b in enumerate("ACGT")}
        major = max(freq, key=freq.get)
        minor, minor_f = max(((b, f) for b, f in freq.items() if b != major), key=lambda t: t[1])
        counts = collections.Counter(bases)
        differs = len(bases) == len(copies) and len(counts) > 1
        if differs:
            expected_positions.add(pos)
            exp_major = counts.most_common(1)[0][0]
            exp_minor_frac = 1 - counts[exp_major] / len(copies)
            rows.append({"sample": sample, "species": species, "pos_1based": pos + 1,
                         "kind": "copy_difference", "copies": len(copies),
                         "copy_bases": "".join(f"{b}{n}" for b, n in sorted(counts.items())),
                         "expected_minor_fraction": round(exp_minor_frac, 3),
                         "observed_minor_fraction": round(minor_f, 3),
                         "observed_minor_base": minor, "depth": depth,
                         "detected_at_5pct": "yes" if minor_f >= MIN_FREQ else "no"})
        elif minor_f >= MIN_FREQ and (sample, pos + 1) not in spiked:
            rows.append({"sample": sample, "species": species, "pos_1based": pos + 1,
                         "kind": "detected_without_copy_difference", "copies": len(copies),
                         "copy_bases": "".join(f"{b}{n}" for b, n in sorted(counts.items())),
                         "expected_minor_fraction": 0.0, "observed_minor_fraction": round(minor_f, 3),
                         "observed_minor_base": minor, "depth": depth, "detected_at_5pct": "yes"})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--demo", required=True)
    ap.add_argument("--refs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--version", default="2.4.0")
    args = ap.parse_args()
    refs = read_fasta(args.refs)
    spiked = set()
    with open(os.path.join(args.demo, "truth", "tier2_truth.csv")) as fh:
        for r in csv.DictReader(fh):
            spiked.add((r["sample"], int(r["pos_1based"])))
    rows = []
    for sample, species in sorted(SPECIES.items()):
        rows += analyse(sample, species, args.demo, refs, spiked)
    out = os.path.join(args.out, f"demo_operon_truth_v{args.version}.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(out)
    for sample in sorted(SPECIES):
        exp = [r for r in rows if r["sample"] == sample and r["kind"] == "copy_difference"]
        extra = [r for r in rows if r["sample"] == sample and r["kind"] != "copy_difference"]
        hit = sum(r["detected_at_5pct"] == "yes" for r in exp)
        print(f"{sample}: copy-difference sites {len(exp)}, detected at >=5% {hit}; "
              f"detected sites without a copy difference {len(extra)}")
        for r in exp:
            print(f"   pos {r['pos_1based']:5d} copies {r['copy_bases']:8s} expected "
                  f"{r['expected_minor_fraction']:.3f} observed {r['observed_minor_fraction']:.3f}")


if __name__ == "__main__":
    main()

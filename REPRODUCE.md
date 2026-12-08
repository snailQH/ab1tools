# Reproducibility Guide

This document provides instructions for reproducing all benchmark results reported in the ab1tools paper.

## Environment Setup

**Python version:** >=3.9 (tested on 3.12)

**Install from source:**

```bash
git clone https://github.com/snailQH/ab1tools.git
cd ab1tools
pip install -e .
```

**Dependencies (minimum versions):**

| Package    | Minimum Version | Purpose                          |
|------------|-----------------|----------------------------------|
| pysam      | >= 0.21         | BAM/SAM/VCF file handling        |
| numpy      | >= 1.24         | Numerical computation, traces    |
| matplotlib | >= 3.7          | Chromatogram visualization       |
| biopython  | >= 1.81         | FASTA/FASTQ parsing (Bio.SeqIO) |

**Optional (for testing):**

```bash
pip install -e .[dev]   # adds pytest
```

## Reproducibility Notes

All signal generation in ab1tools is deterministic for identical inputs and parameters:

- **Noise generation** uses a fixed random seed: `numpy.random.default_rng(42)` (in `signal.py`, line 316). This means that for any given sequence and noise level, the exact same trace values are produced on every run.
- **Baseline drift** uses a separate fixed seed: `numpy.random.default_rng(123)` (in `signal.py`, line 328). The drift waveform (low-frequency sinusoidal with random phase/frequency) is therefore also deterministic.
- **No global numpy seed manipulation** -- the code uses explicit `default_rng()` instances, so it does not interfere with or depend on the global numpy random state.

**Default signal parameters:**

| Parameter | Default | Description                              |
|-----------|---------|------------------------------------------|
| SPACING   | 10      | Trace points between adjacent peaks      |
| SIGMA     | 2.0     | Gaussian peak width (std dev)            |
| SCALE     | 1024    | Maximum peak amplitude                   |
| NOISE     | 0       | Random noise level (0 = clean)           |
| PHASING   | 0.0     | Tailing/drag effect (0 = none)           |
| DECAY     | 0.0     | Signal decay factor (0 = uniform)        |
| ASYMMETRY | 1.0     | Peak asymmetry (1.0 = symmetric)         |
| CROSSTALK | 0.0     | Spectral crosstalk fraction (0 = none)   |
| BASELINE_DRIFT | 0.0 | Baseline drift amplitude (0 = none)    |
| SMOOTH    | 0.0     | Post-generation Gaussian smoothing       |

## Reproducing Benchmark Results

The snippets below exercise the trace-based caller on simulated traces. In v2.4.0 `call` is beta and
`call --indel` is experimental; see `README.md` section 1.1 for what has been validated. The demo
samples in `demo_data/` come with known variants in `demo_data/truth/`.

### SNP Detection (SDVC)

The Signal Deconvolution-based Variant Caller (SDVC) operates on 4-channel chromatogram traces. All benchmarks below use synthetic AB1 files with known ground-truth variants.

#### VAF Sweep (0--50% at noise=5)

Generate AB1 files with a single SNP at varying variant allele frequencies, then run SDVC:

```python
import numpy as np
from ab1tools.signal import sequence_to_base_frequencies, generate_traces
from ab1tools.variant_caller import VariantCaller

# Reference sequence (200 bp)
ref_seq = "ATCGATCGATCG" * 17  # 204 bp
ref_seq = ref_seq[:200]

# Inject a single SNP (A->G) at position 100 with varying VAF
vafs = [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50]

for vaf in vafs:
    base_freq = sequence_to_base_frequencies(ref_seq)
    # Modify position 100: reduce major base, add minor base
    major = ref_seq[100].upper()
    minor = "G" if major != "G" else "C"
    base_freq[100][major] = 1.0 - vaf
    base_freq[100][minor] = vaf

    traces, base_calls, peak_positions, qscores = generate_traces(
        base_freq, noise=5, spacing=10, sigma=2.0, scale=1024
    )

    caller = VariantCaller(traces, peak_positions, base_calls,
                           min_threshold=0.05, sensitivity=0.5)
    variants = caller.get_variants()

    detected = any(v["pos_0based"] == 100 for v in variants)
    print(f"VAF={vaf:.0%}: detected={detected}, "
          f"n_variants={len(variants)}")
```

#### Multi-SNP Detection

Inject multiple SNPs at known positions and verify all are detected:

```python
from ab1tools.signal import sequence_to_base_frequencies, generate_traces
from ab1tools.variant_caller import VariantCaller

ref_seq = "A" * 50 + "GCTAGCTAGCTA" * 20 + "T" * 50
ref_seq = ref_seq[:300]

base_freq = sequence_to_base_frequencies(ref_seq)

# Inject 5 SNPs at positions 80, 120, 160, 200, 240 with VAF=20%
snp_positions = [80, 120, 160, 200, 240]
for pos in snp_positions:
    major = ref_seq[pos].upper()
    minor = "T" if major != "T" else "C"
    base_freq[pos][major] = 0.80
    base_freq[pos][minor] = 0.20

traces, base_calls, peaks, qscores = generate_traces(
    base_freq, noise=5, spacing=10, sigma=2.0, scale=1024
)

caller = VariantCaller(traces, peaks, base_calls, min_threshold=0.05)
variants = caller.get_variants()

detected_positions = {v["pos_0based"] for v in variants}
for pos in snp_positions:
    print(f"Position {pos}: detected={pos in detected_positions}")
```

#### False Positive Test

Run SDVC on a clean (no-variant) trace to measure the false positive rate:

```python
from ab1tools.signal import sequence_to_base_frequencies, generate_traces
from ab1tools.variant_caller import VariantCaller

# Clean sequence with noise but no true variants
ref_seq = "ATCGATCGATCG" * 50
ref_seq = ref_seq[:500]

base_freq = sequence_to_base_frequencies(ref_seq)
traces, base_calls, peaks, qscores = generate_traces(
    base_freq, noise=5, spacing=10, sigma=2.0, scale=1024
)

caller = VariantCaller(traces, peaks, base_calls, min_threshold=0.05)
variants = caller.get_variants()

print(f"False positives: {len(variants)} / {len(base_calls)} positions")
print(f"FP rate: {len(variants) / len(base_calls):.4f}")
```

### Indel Detection

The `IndelDetector` uses trace decomposition to identify insertions and deletions by detecting aberrant signal break points and estimating indel size via correlation analysis.

#### Size Sweep (-1 to -20 bp)

Simulate heterozygous deletions of increasing size and test detection:

```python
from ab1tools.signal import sequence_to_base_frequencies, generate_traces
from ab1tools.variant_caller import IndelDetector

ref_seq = "ATCGATCGATCG" * 50
ref_seq = ref_seq[:500]

deletion_sizes = [1, 2, 3, 5, 10, 15, 20]

for del_size in deletion_sizes:
    # Simulate a heterozygous deletion at position 200
    # Allele 1: reference (500 bp)
    # Allele 2: reference with del_size bp deleted at pos 200
    allele1_freq = sequence_to_base_frequencies(ref_seq)
    deleted_seq = ref_seq[:200] + ref_seq[200 + del_size:]
    allele2_freq = sequence_to_base_frequencies(deleted_seq)

    # Mix the two alleles at 50:50
    mixed_freq = []
    for i in range(min(len(allele1_freq), len(allele2_freq))):
        freq = {}
        for b in "ACGT":
            freq[b] = 0.5 * allele1_freq[i].get(b, 0.0)
            if i < len(allele2_freq):
                freq[b] += 0.5 * allele2_freq[i].get(b, 0.0)
        mixed_freq.append(freq)

    traces, base_calls, peaks, qscores = generate_traces(
        mixed_freq, noise=5, spacing=10, sigma=2.0, scale=1024
    )

    detector = IndelDetector(traces, peaks, base_calls)
    indels = detector.detect_indels()

    if indels:
        best = max(indels, key=lambda x: x["confidence"])
        print(f"del_size={del_size:2d}: detected size={best['indel_size']}, "
              f"conf={best['confidence']:.3f}")
    else:
        print(f"del_size={del_size:2d}: not detected")
```

#### AF Sensitivity Test

Test detection at varying allelic fractions for a fixed deletion size:

```python
from ab1tools.signal import sequence_to_base_frequencies, generate_traces
from ab1tools.variant_caller import IndelDetector

ref_seq = "ATCGATCGATCG" * 50
ref_seq = ref_seq[:500]
del_size = 5
afs = [0.10, 0.20, 0.30, 0.40, 0.50]

for af in afs:
    allele1_freq = sequence_to_base_frequencies(ref_seq)
    deleted_seq = ref_seq[:200] + ref_seq[200 + del_size:]
    allele2_freq = sequence_to_base_frequencies(deleted_seq)

    mixed_freq = []
    for i in range(min(len(allele1_freq), len(allele2_freq))):
        freq = {}
        for b in "ACGT":
            freq[b] = (1 - af) * allele1_freq[i].get(b, 0.0)
            if i < len(allele2_freq):
                freq[b] += af * allele2_freq[i].get(b, 0.0)
        mixed_freq.append(freq)

    traces, base_calls, peaks, qscores = generate_traces(
        mixed_freq, noise=5, spacing=10, sigma=2.0, scale=1024
    )

    detector = IndelDetector(traces, peaks, base_calls)
    indels = detector.detect_indels()

    detected = len(indels) > 0
    print(f"AF={af:.0%}, del_size={del_size}: detected={detected}")
```

### End-to-End AB1 Generation and Variant Calling

Generate an AB1 file from a FASTA sequence and run SDVC on it:

```python
from ab1tools.signal import read_sequence, sequence_to_base_frequencies, generate_traces
from ab1tools.abif_writer import write_ab1
from ab1tools.abif_reader import read_ab1
from ab1tools.variant_caller import VariantCaller

# Step 1: Generate AB1 from sequence with a known variant
seq = "ATCGATCGATCG" * 30
seq = seq[:300]
base_freq = sequence_to_base_frequencies(seq)

# Inject variant at position 150 (A->C at 25% VAF)
base_freq[150]["A"] = 0.75
base_freq[150]["C"] = 0.25

traces, base_calls, peaks, qscores = generate_traces(
    base_freq, noise=5, spacing=10, sigma=2.0, scale=1024
)

# Step 2: Write AB1 file
write_ab1("test_variant.ab1", traces, base_calls, peaks,
          sample_name="test", quality_scores=qscores)

# Step 3: Read back and run SDVC
ab1_data = read_ab1("test_variant.ab1")
caller = VariantCaller(
    ab1_data["traces"], ab1_data["peak_positions"],
    ab1_data["base_calls"], min_threshold=0.05
)
variants = caller.get_variants()

for v in variants:
    print(f"Pos {v['pos_1based']}: {v['major_base']}>{v['minor_base']} "
          f"(minor_freq={v['minor_freq']:.3f}, conf={v['confidence']:.3f})")
```

## Running Tests

```bash
pip install -e .[dev]
pytest tests/ -v
```

## Docker

```bash
docker pull snailqh/ab1tools:latest
docker run snailqh/ab1tools:latest --help
```

Run SDVC inside the container:

```bash
docker run -v $(pwd)/data:/data snailqh/ab1tools:latest \
    sdvc /data/sample.ab1 -o /data/results/
```

## Version

This document corresponds to ab1tools v2.4.2 (same algorithms as v2.4.0).

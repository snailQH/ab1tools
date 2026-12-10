# ab1tools

**A command-line toolkit and web app bridging sequencing data and Sanger chromatogram (AB1) files.**

BAM has [samtools](https://github.com/samtools/samtools), VCF has [bcftools](https://github.com/samtools/bcftools), and BED has [bedtools](https://github.com/arq5x/bedtools2). ab1tools provides the corresponding command-line operations for AB1/ABIF chromatogram files, including writing them, and generates chromatograms from sequencing data. For single small files there is a [web app](web-app.md) that needs no installation.

---

## What ab1tools Does

ab1tools provides **12 subcommands** organized into 6 functional categories:

| Category | Commands | Purpose |
|----------|----------|---------|
| [**Generate**](generate-ab1-files.md) | `from-seq`, `single`, `batch` | Create AB1 chromatograms from NGS data or sequences |
| [**Visualize**](visualize-chromatograms.md) | `plot-ab1`, `smart` | Export publication-quality chromatogram PNGs |
| [**Analyze**](analyze-variants.md) | `call`, `smart`, `stats` | Variant detection (SDVC algorithm), quality metrics |
| [**Convert**](convert-formats.md) | `convert` | AB1 to FASTA, FASTQ, JSON, or CSV |
| [**Inspect**](inspect-ab1-files.md) | `view` | Display metadata, trace statistics, channel info |
| [**Process**](process-ab1-files.md) | `compare`, `trim`, `extract` | Compare, quality-trim, or extract sub-regions |

!!! note "Maturity (v2.5)"
    Generation, viewing, plotting, conversion, comparison, trimming, extraction and pileup-based
    mixed-site detection (`smart`) are stable. SNP calling from AB1 traces (`call`) is **beta**
    and indel detection (`call --indel`) is **experimental**: see
    [Analyze Variants](analyze-variants.md) for what has and has not been validated.

## Quick Start

```bash
# Install
pip install -e .

# Generate AB1 from a FASTA sequence
ab1tools from-seq my_sequence.fasta -o output/

# Generate AB1 from BAM alignment (any platform)
ab1tools single --bam aligned.bam --consensus consensus.fasta -o output/

# View AB1 metadata
ab1tools view output/my_sample.ab1

# Detect variants
ab1tools call output/my_sample.ab1

# Extract a region
ab1tools extract output/my_sample.ab1 --start 100 --end 500 -o region.ab1
```

## Platform Support

ab1tools works with **any sequencing platform** that produces BAM files:

- **Oxford Nanopore** (MinION, PromethION, Flongle)
- **PacBio** (Revio, Sequel II/IIe — HiFi reads)
- **Illumina** (MiSeq, NextSeq, NovaSeq, iSeq)
- **Ion Torrent** (S5, Genexus)
- **MGI/DNBSEQ**, **Element**, **Ultima**, and others

The `from-seq` and `convert` modes accept any FASTA/FASTQ regardless of source platform.

## Key Features

- **BAM to AB1 conversion** — realistic 4-channel traces from NGS pileup frequencies, with mixed peaks at variant sites
- **FASTA/FASTQ to AB1 conversion** — generate AB1 from standalone sequences, no BAM required
- **Variant detection** — mixed sites from the read pileup (`smart`), and SNP calling from AB1 traces with the SDVC algorithm (`call`, beta)
- **Publication-quality visualization** — scriptable chromatogram PNG export with region selection
- **Full format conversion** — AB1 to/from FASTA, FASTQ, JSON, CSV
- **Processing tools** — compare, quality-trim, and extract sub-regions from AB1 files

## Documentation

- [Installation and Setup](installation.md)
- [Web App](web-app.md): convert and plot in the browser, no installation
- [Generate AB1 Files](generate-ab1-files.md) — `from-seq`, `single`, `batch`
- [Visualize Chromatograms](visualize-chromatograms.md) — `plot-ab1`, `smart`
- [Analyze Variants (SDVC)](analyze-variants.md) — `call`, `stats`
- [Convert Formats](convert-formats.md) — `convert`
- [Inspect AB1 Files](inspect-ab1-files.md) — `view`
- [Process AB1 Files](process-ab1-files.md) — `compare`, `trim`, `extract`
- [Signal Parameters Guide](signal-parameters.md)
- [AB1 Format Reference](ab1-format-reference.md)
- [Use Cases and Workflows](use-cases.md)
- [FAQ](faq.md)

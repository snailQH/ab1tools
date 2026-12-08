# Inspect AB1 Files

## `view` — Display AB1 metadata and trace statistics

Quickly inspect the contents and quality of any AB1 file without opening a GUI viewer.

```bash
ab1tools view sample.ab1
```

### Example output

```
File:            sample.ab1
Sample:          barcode01
Sequence length: 1542 bp
Trace length:    15438 points
Peak spacing:    10
GC content:      54.4%
Base composition: A=389 C=352 G=487 T=314

Channel statistics:
  Chan     Mean     Max     Min      Std
     A    129.4    1024       0    276.4
     C    116.9    1024       0    265.2
     G    161.1    1024       0    299.9
     T    104.2    1024       0    253.1
```

### JSON output

```bash
ab1tools view sample.ab1 --json
```

Returns a JSON object suitable for programmatic parsing:

```json
{
  "file": "sample.ab1",
  "sample_name": "barcode01",
  "sequence_length": 1542,
  "trace_length": 15438,
  "peak_spacing": 10,
  "base_composition": {"A": 765, "C": 1125, "G": 1018, "T": 880, "N": 0},
  "gc_content_%": 56.6,
  "channel_stats": {
    "A": {"mean": 103.1, "max": 1024, "min": 0, "std": 251.7},
    ...
  }
}
```

### Use cases

- **Quick QC:** check file integrity, sequence length, GC content before detailed analysis
- **Batch inspection:** script `ab1tools view --json` across hundreds of files and parse results
- **Debug:** verify that ab1tools-generated AB1 files have correct trace data
- **File inventory:** catalog a directory of AB1 files with their properties
- **Analogous to:** `samtools view -H` for BAM header inspection

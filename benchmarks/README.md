# Benchmarks

Scripts behind the evaluation in the ab1tools manuscript. They need the package installed
(`pip install ab1tools`) plus `openpyxl`, `mappy` and `pysam` where noted.

| Script | What it does | Data |
|--------|--------------|------|
| `real_sanger_benchmark.py` | SDVC on Sanger traces of clonal cell lines with known genotypes, without and with a control read | Download every file of https://doi.org/10.5281/zenodo.13756482 into one folder (needs `openpyxl`) |
| `operon_truth.py` | Mixed positions in the read pileup against known differences between the 16S copies of a strain | `demo_data/` of this repository and the 16S sequences of the ZymoBIOMICS Microbial Community Standard (reference package from the manufacturer), concatenated into one FASTA with records named `<Genus_species>_16S_<n>` (needs `mappy`, `pysam`) |
| `concordance.py` | Round trip on the demo data: mixed positions from the pileup (`smart`) against calls from the generated AB1 (`call`), and recovery of the known variants | `demo_data/` of this repository |

```bash
python benchmarks/real_sanger_benchmark.py --data zenodo_13756482 --out results
python benchmarks/operon_truth.py --demo demo_data --refs zymo_16S.fasta --out results
python benchmarks/concordance.py --demo demo_data --work work --out results
```

Results reported for v2.5.0 on the Sanger data set (26 on-target traces):

| Setting | Heterozygous variants found | Wild-type sites called | Other calls per 1,000 bases |
|---------|-----------------------------|------------------------|-----------------------------|
| Control-free, defaults, whole read | 8 of 8 | 4 of 18 | 145 |
| Control-free, read core, threshold 20% | 8 of 8 | 0 of 18 | 7 |
| With control, whole read | 7 of 7 | 0 of 17 | 17 |
| With control, read core | 7 of 7 | 0 of 17 | 1.9 |

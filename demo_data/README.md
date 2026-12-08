# ab1tools demo data

Eight small Nanopore amplicon samples in the directory layout produced by
EPI2ME `wf-amplicon` (`Analysis/barcodeNN/alignments/*.bam` plus
`Analysis/barcodeNN/consensus/consensus.fastq`), so every `ab1tools` command
in the documentation can be run on them. No outputs are stored; recreate them with

```bash
ab1tools batch demo_data/input/Analysis -o out/
ab1tools smart demo_data/input/Analysis -o out_smart/
```

| Sample | Tier | Reads | Content |
|--------|------|-------|---------|
| barcode01 | 1 | 500 | simulated from NC_000913.3:4166659-4168200, 5 variant(s) |
| barcode02 | 1 | 300 | simulated from L09137.2, 4 variant(s) |
| barcode03 | 1 | 300 | simulated from J02459.1:20001-23000, 0 variant(s) |
| barcode04 | 2 | 500 | Salmonella enterica 16S reads, public run SRR23176515 (PRJNA925180), downsampled, 4 spiked SNP(s) |
| barcode05 | 2 | 500 | Bacillus subtilis 16S reads, public run SRR23176515 (PRJNA925180), downsampled, 3 spiked SNP(s) |
| barcode06 | 3 | 500 | Salmonella enterica 16S reads, public run SRR23176515 (PRJNA925180), downsampled |
| barcode07 | 3 | 500 | Bacillus subtilis 16S reads, public run SRR23176515 (PRJNA925180), downsampled |
| barcode08 | 3 | 500 | Escherichia coli 16S reads, public run SRR24960384 (PRJNA974480), downsampled |

## Tiers

1. **Simulated.** Reads simulated with Badread from public reference sequences,
   carrying variants at set allele fractions. Truth: `truth/tier1_truth.csv`.
2. **Semi-real.** Real public Nanopore reads in which SNPs were edited into a
   chosen fraction of reads. Truth: `truth/tier2_truth.csv`. These reads also
   carry natural mixed positions of their own, which are not in the truth file.
3. **Real.** Real public Nanopore reads, selected and downsampled as described
   below but otherwise unedited. Mixed positions arise naturally, mainly from
   differences between the 16S rRNA operon copies of one strain.

Truth columns: `sample, tier, pos_1based` (position on that sample's consensus),
`ref` (the consensus base), `alt`, `af_expected` (designed allele fraction) and
`af_observed` (fraction of the published reads that actually carry the variant).

## Sources and selection of the real reads

The real reads come from public full-length 16S amplicon runs of ZymoBIOMICS
mock communities:

- NCBI SRA run SRR23176515, BioProject PRJNA925180
- NCBI SRA run SRR24960384, BioProject PRJNA974480

From each run, reads were assigned to a species by mapping to the 16S reference
sequences of the ZymoBIOMICS Microbial Community Standard, and only reads closely
matching one 16S copy of the named species were kept, which removes chimeric
reads and reads of neighbouring species:

- SRR23176515: at least 98.5% identity
- SRR24960384: at least 97.0% identity

At most 500 of the remaining reads per sample were then drawn at random, and
read identifiers were regenerated. Because of this selection the samples are
cleaner than an unfiltered amplicon run. Alignments and consensus sequences were
rebuilt from the selected reads with minimap2 and `samtools consensus`.

Please cite the original data when reusing these reads: BioProject PRJNA925180
(Appl Environ Microbiol, doi:10.1128/aem.00605-23) and BioProject PRJNA974480
(PubMed Central PMC11462149).

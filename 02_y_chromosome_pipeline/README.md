# Y-chromosome candidate pipeline

Four methods call Y-linked candidates from short-read RNA-seq. Their calls are
combined by transcript ID and by position on EGII-3.2.1.

| Folder | Content | Strict candidate |
|---|---|---|
| `00_metadata/` | sample sheet, sample metadata, shared settings | |
| `01_coverage_enrichment/` | Method 1: male:female ratio on a female-only transcriptome | male-only (female mean normalised count below 1) |
| `02_sexdetector_snp/` | Method 2: FST, male heterozygosity and male-only genotypes from GATK calls | male-only genotypes, or FST and heterozygosity together |
| `03_expression_scatter/` | Method 3: Salmon expression on a combined transcriptome | tiers A and B (defined in `31_expression_candidates.R`) |
| `04_kmer_subtraction/` | Method 4: male-specific k-mers assembled into contigs | more than 50 Y-mers, at least 90% absent from females |
| `05_integration/` | combined, annotated and tiered candidates | |
| `06_pseudochrom_enrichment/` | candidates on RagTag scaffolds; writes `known_Y_sequences.fasta` | |

## Tiers

`tier` counts the methods (M1 to M3) in whose candidate files a locus or
transcript appears at all. `tier_strict` counts only strict candidates. The
final list, `05_integration/results/final_candidates_strict.tsv`, holds the loci
with strict support from M1, M2 and M3; M4 support is reported but not required.
It contains three loci.

## Results

| Path | Content |
|---|---|
| `01_coverage_enrichment/05_candidates/` | Method 1 shortlist and figures |
| `03_expression_scatter/results/plots/` | Method 3 figures |
| `04_kmer_subtraction/results/pub_plots/` | Method 4 summary figure |
| `05_integration/final_candidates/` | candidate list of each method, the input to integration |
| `05_integration/results/` | integrated tables and figures |

Integration also needs `results/ccap_mapping/` (BLAST and mapping output), which
is not included.

## Running

1. Write the sample sheet from `00_metadata/metadata.csv` and the FASTQ list:

```bash
bash 01_coverage_enrichment/00_scripts/making_sample_sheet.sh
```

2. Submit the pipeline:

```bash
bash run_y_chromosome_pipeline.sh
```

The RagTag stage of `01_pseudo_chromosomes/` must be complete. FAM18 coverage
validation and the Deschepper ideogram are in `03_tephritid_synteny/`.

# Dosage compensation

Exploratory comparison of male and female expression by chromosome on the
EGII-3.2.1 assembly. Run from the repository root, script 01 first:

```bash
Rscript 04_dosage_compensation/scripts/01_dosage_compensation_explore.R
```

| Script | Analysis | Output in `results/` |
|---|---|---|
| `01_dosage_compensation_explore.R` | male:female ratio per gene by chromosome | `mf_ratio_by_chromosome.png` |
| `02_soma_vs_germline_dosage.R` | the same, soma and germline separately, with *Cctra* and *Cctra2* | `mf_ratio_soma_vs_germline.png` |
| `03_x_autosome_ratio_and_sex_bias.R` | X against autosomes (Wilcoxon) and sex-biased genes per chromosome (Welch, BH) | `x_to_autosome_ratio.png`, `pct_sex_biased_genes_by_chromosome.png` |
| `04_chromosome_rotation_control.R` | each chromosome against the rest of the genome | `rotation_*.png` |
| `05_xdc_model_schematic.R` | predicted X expression under three compensation models; no input data | `xdc_model_schematic.{png,pdf,svg}` |

`soma_vs_germline_dosage_summary.md` tabulates the results of script 02.

R packages: dplyr, tidyr, readr, stringr, tibble, ggplot2, ggdist, ggrepel,
ggh4x, matrixStats, ragg, svglite.

## Data

| File in `data/` | Content |
|---|---|
| `long_read_genome_EGII_3.2.1/salmon.merged.gene_counts_length_scaled.tsv` | expression matrix read by scripts 01 to 04 |
| `metadata.csv` | tissue and sex of each sample |
| `egii_scaffold_chromosome_calls.tsv` | chromosome call per scaffold |
| `egii_gene_scaffold.tsv` | scaffold of each gene, built from the GFF |
| `GCA_905071925.1_EGII-3.2.1_genomic.gff.gz` | EGII-3.2.1 annotation |

The other count matrices and `markers_vs_EGII_3.2.1.tsv` are not read by these
scripts.

## Chromosome calls

| EGII-3.2.1 scaffold | Deschepper match | Aligned bp | Call | Marker evidence (mapq 60) |
|---|---|---|---|---|
| CAJHJT010000001.1 | ScaffoldCc_2 | 101.2 Mb | Proto Chr 1 (X) | four ceratotoxin genes |
| CAJHJT010000023.1 | ScaffoldCc_5 | 77.4 Mb | Proto Chr Y | MoY |
| CAJHJT010000034.1 | ScaffoldCc_3 | 72.8 Mb | Proto Chr 6 | *Cctra*, S15, S18, S19, Sod1 |
| CAJHJT010000045.1 | ScaffoldCc_4 | 70.2 Mb | Proto Chr 5 | 22 genes including *white*, *Sxl*, *Ccdor* |
| CAJHJT010000012.1 | ScaffoldCc_1 | 80.9 Mb | Proto Chr 3 | Hsp70 |
| CAJHJT010000056.1 | ScaffoldCc_6 | 64.3 Mb | Proto Chr 4 | Sod2 |

All other scaffolds are pooled as `other`. The sex comparisons have 3 male and 9
female samples in soma, and 3 testis and 12 oocyte samples in germline.

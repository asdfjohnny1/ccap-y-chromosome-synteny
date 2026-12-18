# Muller elements

Assigns each *C. capitata* chromosome a Muller element (A to F) from the best
tblastn hit of every *D. melanogaster* protein, for the Deschepper 2024 and
EGII-3.2.1 assemblies. An element is called when its gene count is at least 1.5
times the expected count with Fisher's exact p < 0.05, following
[Hemmer & Blackmon 2024](https://academic.oup.com/evlett/article/10/3/253/8516259).

| File | Purpose |
|---|---|
| `07_muller_elements.slurm` | BLAST databases, tblastn and the R steps |
| `build_muller_element_table.py` | element of each protein from its chromosome arm (X=A, 2L=B, 2R=C, 3L=D, 3R=E, 4=F) |
| `muller_element_analysis.R` | counts, test and composition plot per genome |
| `muller_paint_plot.R` | gene positions along each chromosome |
| `combine_muller_plots.R`, `combine_muller_paint_plots.R` | two-genome figures |

Chromosome labels come from `scaffold_chromosome_lookup.tsv`, written by
`02_ccap_full_synteny_pipeline.slurm`. Unlabelled scaffolds of at least 1 Mb are
shown as "Unassigned (Proto Chr 2?)". Run after that job:

```bash
sbatch 07_muller_elements.slurm
```

Outputs are written to `03_tephritid_synteny/muller_elements/`:
`dmel_gene_muller_element.tsv`, and per genome the hit counts
(`muller_element_hits_by_chromosome_*`), calls (`muller_element_calls_*`), best
and second-best hit per gene (`muller_element_gene_hit_diagnostic_*`), painting
positions and lengths, and figures in `plots/`.

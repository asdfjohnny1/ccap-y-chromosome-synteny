# Tephritid synteny

Cross-species comparison of tephritid genomes using literature marker genes and
whole-genome alignment, with supporting checks on chromosome identity.

## Scripts (`02_scripts/`)

| Script | Purpose |
|---|---|
| `00_setup_environments.sh` | creates the conda environments and installs NGenomeSyn |
| `01_download_tephritid_genomes.sh` | downloads genomes from NCBI, Zenodo and CNCB |
| `02_ccap_full_synteny_pipeline.slurm` | maps markers to three *C. capitata* assemblies, draws a marker ideogram and a three-genome ribbon plot |
| `03_synteny_analysis.slurm` | ribbon plot across the tephritid assemblies |
| `04_fam18_validation/` | FAM18 whole-genome coverage and read positions per scaffold |
| `05_moy_self_align.sh` | aligns the regions MoY maps to; `05_moy_dotplot.R` plots them |
| `06_deschepper_ideogram/` | candidates and known Y sequences on the Deschepper 2024 assembly |
| `07_muller_elements/` | Muller element of each chromosome |
| `08_BUSCO_Score/` | BUSCO completeness of the three *C. capitata* assemblies |
| `09_synteny_figure_layout.py` | re-lays out figure text for A4 width |
| `10_synteny_variants.py` | `neutral` (numbered groups), `hypothesis` (Proto Chr) and `rallis` (Proto Chr, X and Y from the Rallis et al. method) versions of the ribbon plots |
| `11_final_plots.sh` | collects the final figures and combines them with the MoY panels |
| `12_synteny_moy_patchwork.R` | synteny and MoY combined figure, used by `11` |

Citation tags used in `02_ccap_full_synteny_pipeline.slurm` are listed in
`02_scripts/REFERENCES.md`.

## Results

| Folder | Content |
|---|---|
| `01_markers/` | marker sequences and summary tables from an earlier run of script `02` |
| `chromosome_markers/` | marker mappings and MoY alignments |
| `ccap_synteny/plots/` | three-genome ribbon plots |
| `final_plots/` | final synteny, MoY and combined figures |
| `muller_elements/` | Muller element tables and figures |
| `02_scripts/08_BUSCO_Score/results/` | BUSCO summaries (written by the job to `busco/`) |

## Chromosome labels

Chromosome names are working assignments from marker genes and synteny, not from
a genetic map: on Deschepper 2024, `Cc_2` is Proto Chr 1 (X), `Cc_1` Chr 3,
`Cc_6` Chr 4, `Cc_4` Chr 5, `Cc_3` Chr 6 and `Cc_5` Y.

### Synteny plot based on the Rallis et al. method

The `rallis` figures (`final_plots/synteny_*_rallis.*`) take X and Y on Deschepper
2024 from the contig calls of `05_y_contig_expression/`, made with the R-CQ method
of Rallis et al. (2026, [doi 10.1111/1744-7917.70194](https://doi.org/10.1111/1744-7917.70194)).
EGII-3.2.1 scaffold `CAJHJT010000023.1` is an X/Y fusion. Split at its N-runs, its
X contigs found in Deschepper lie almost all on `Cc_5` (48.7 Mb) and its Y contigs
mostly on `Cc_7` (16.3 Mb), so `Cc_5` is Proto Chr X and `Cc_7` is Proto Chr Y. The
`hypothesis` figures have these two the other way round. The calls come from male
and female DNA reads mapped to EGII-3.2.1, not to Deschepper.

## Running

Run `02_y_chromosome_pipeline/` first, then from this folder:

```bash
bash run_tephritid_synteny_pipeline.sh
```

The final figures are rebuilt locally from `ccap_synteny/plots/` and the MoY
alignments:

```bash
bash 02_scripts/11_final_plots.sh
```

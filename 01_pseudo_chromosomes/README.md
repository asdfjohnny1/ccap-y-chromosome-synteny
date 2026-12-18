# Pseudo-chromosomes

Synteny-guided scaffolding of the long-read *C. capitata* assembly EGII-3.2.1
against related genomes.

| Script | Method |
|---|---|
| `01_ragtag_pipeline.sh` | RagTag scaffolding, merged scaffold assignments, grouping of scaffolds placed together |
| `02_dscaff_pipeline.sh` | dScaff against *B. dorsalis*, *D. melanogaster*, *C. capitata*, *C. quilicii* and *Z. cucurbitae* |

RagTag runs against Deschepper et al. 2024 *C. capitata*, *C. quilicii* and
*Z. cucurbitae*, *B. dorsalis* (`GCF_023373825.1`), *B. oleae*
(`GCF_042242935.1`) and a telomere-to-telomere *B. dorsalis* assembly. The
merged assignment table uses the first four, and `03_results/` was built from
those four.

## Results

`03_results/all_scaffolds/` uses every scaffold and `03_results/over10kb/`
scaffolds of at least 10 kb. Each holds the assignment table, its summary and
`cooccurrence_patterns/` (co-occurrence tables, heatmap and inferred groups).

## Running

Each script writes its step scripts under its project directory in
`$PROJECT_ROOT/projects/01_pseudo_chromosomes/` (`RagTag/` or `dScaff/`) and
runs them. Create `logs/` there, then submit from that directory:

```bash
sbatch 01_ragtag_pipeline.sh
```

Environments: `00_environment/ragtag_env.yml` and
`00_environment/dscaff_env.yml`.

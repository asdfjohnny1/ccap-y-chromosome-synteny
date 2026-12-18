# Expression on Y-linked contigs

Tests for RNA-seq signal on the Y-linked contigs of EGII-3.2.1, next to X-linked
contigs and autosomal contigs matched on usable length. The contigs and the
calling method (R-CQ) are those of Rallis et al. (2026, *Insect Science*
33(2):665-677, [doi 10.1111/1744-7917.70194](https://doi.org/10.1111/1744-7917.70194)).

## Setup

1. Set `PROJECT_ROOT` (the folder holding `Genomes/`, `Bulk_RNA/` and
   `Applications/`) and `ENV` in `00_metadata/config.sh`.
2. Set the `--mail-user` address in the `#SBATCH` lines of `scripts/*.slurm`.
3. Create the environment at the path given as `ENV`, from this folder:

```bash
mamba env create -p /path/to/your/envs/y_contig_expression_env -f ../00_environment/y_contig_expression_env.yml
```

Inputs, all set in `00_metadata/config.sh`:

| Input | Source |
|---|---|
| EGII-3.2.1 genome and GTF | NCBI `GCA_905071925.1`, the files used for the alignments |
| STAR alignments, one BAM per library | nf-core/rnaseq run on that genome (`ccap-rnaseq-organ-expression`) |
| `sample_sheet.tsv` (sex and tissue) | `02_y_chromosome_pipeline/00_metadata/` |
| `rallis2026_primers.tsv` | Table S8 of Rallis et al. |
| Male and female genomic reads | ENA `ERR4026336`, `ERR4026337`, downloaded by step 02 |

The sex of the two genomic runs is taken from their ENA file names
(`EGII_M_`, `EGII_F_`).

## Run

From this folder, on the cluster:

```bash
bash run_y_contig_expression_pipeline.sh
```

| Script | Does |
|---|---|
| `00_setup.sh` | folders, environment check, clones [R-CQ v1.0.0](https://github.com/DimRallis/R-CQ) |
| `01_split_contigs.slurm` | splits scaffolds at N-runs, checks the contigs |
| `02_download_dna.slurm` | downloads the genomic reads (needs internet access) |
| `03_gsnap_index.slurm` | indexes the contigs |
| `04_align_dna.slurm` | GSNAP, unique concordant pairs, per-base depth BigWigs |
| `05_rcq_calls.slurm` | R-CQ, then Y, X, autosomal calls and their checks |
| `06_intervals.slurm` | GenMap, matched autosomal contigs, intergenic background |
| `07_count_rna.slurm` | uniquely mapped pairs, introns and covered blocks per library |
| `08_summarise.slurm` | normalisation, sex comparison, figures |

Memory and time requests have not been tuned on real data.

Finished outputs are reused on a rerun. Delete `work/` after changing a contig,
DNA alignment, R-CQ or read-length setting.

## Checks

The run stops if either fails:

| Step | Check | Report |
|---|---|---|
| 01 | genome has 71 sequences and 471,266,829 bp; the primers recover all 8 named contigs; the normaliser contig `CAJHJT010000034.1.84` exists | `results/checks/split_check.tsv`, `primer_check.tsv` |
| 05 | the 8 PCR-validated contigs are called Y | `results/checks/calls_check.tsv` |

The split report covers runs of at least 100 N and of more than 100 N; contigs
are built with `MIN_N_RUN`. `contigs_per_scaffold.tsv` lists the contig counts.
`calls_check.tsv` also gives the numbers of Y and X contigs beside the published
R-CQ totals (104 and 126, Tables S1 and S7) and the class of the contig holding
*MoY*. Read it before using the results.

## Contig calls

R-CQ is run with 100 bp windows on contigs of at least 3 kb. A contig is Y if
ln(median R-CQ) is above 1, X if below -0.4, and autosomal otherwise. The depth
files are per-base depth, including uncovered positions, from uniquely mapped
concordant pairs.

The published method also uses a second caller (KAMY) and manual curation, so
these calls are not expected to match the published lists exactly. To use a
list instead, give `AUTHOR_CALLS` a file of `contig <tab> Y|X|A` lines with the
contig names of this stage. Unlisted contigs of at least 3 kb count as
autosomal, and steps 02 to 04 are skipped.

## Counting and normalisation

- Pairs: primary, properly paired, MAPQ 255 (unique in STAR). Each pair counts
  once, in the contig holding the start of its leftmost mate.
- Usable length: start positions whose 150-mer occurs once in the genome, has no
  N and lies within the contig. This is single-read uniqueness, so it
  approximates what a read pair can reach.
- Density: non-duplicate pairs per usable kb per million non-duplicate
  autosomal pairs. Duplicate-inclusive values are in `contig_by_library.tsv`.
- Introns: GT-AG, GC-AG or AT-AC, with at least 10 aligned bases on each side,
  in non-duplicate pairs.
- Background: pairs in autosomal sequence outside annotated genes, as a measure
  of genomic DNA and spurious alignment in each library.

## Categories

`contig_summary.tsv` gives each target contig one category. The thresholds are
settings in `config.sh`, not values from the paper.

| Category | Rule |
|---|---|
| `low_usable_length` | under 1,000 usable bp |
| `no_signal` | fewer than 2 male libraries with 3 or more pairs, and not `female_only` |
| `female_only` | as above for males, but 2 or more female libraries pass |
| `both_sexes` | female mean density at least 0.2 of the male mean |
| `male_spliced` | male-biased, with an intron seen in 2 or more male libraries (3 or more pairs) and in no female library |
| `male_unspliced` | male-biased without such an intron |

When reading them:

- Single-exon genes produce no introns, so `male_unspliced` covers both
  unspliced transcripts and genomic DNA. Compare
  `male_fold_over_intergenic`.
- Abdomen is the only tissue with both sexes (`male_AB_mean`,
  `female_AB_mean`). Embryo libraries have no recorded sex and are reported
  separately.
- A contig-wide density dilutes a small expressed gene on a long contig.
  `y_block_summary.tsv` lists the covered blocks on Y contigs.
- Experiment 2 abdomen libraries `RN34` to `RN36` are contaminated and excluded.

## Results

| File in `results/` | Contents |
|---|---|
| `contig_calls.tsv` | every contig with its R-CQ median and class |
| `target_contigs.tsv` | Y, X and matched autosomal intervals with usable length |
| `contig_by_library.tsv` | counts and densities per contig and library |
| `contig_summary.tsv` | densities by sex, detection, category |
| `class_summary.tsv` | median density and share of zero contigs per class and sex |
| `junction_summary.tsv` | introns with support by sex |
| `y_block_summary.tsv` | covered blocks on Y contigs with support by sex |
| `figures/` | density by class, male against female, position along `CAJHJT010000023.1` |

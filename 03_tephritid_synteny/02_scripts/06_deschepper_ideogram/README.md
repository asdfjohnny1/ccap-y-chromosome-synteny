# Deschepper ideogram

`deschepper_ideogram.slurm` maps the known Y sequences and the strict candidates
to the Deschepper et al. 2024 assembly and draws one ideogram with all tiers and
one without tier 3. Output is written to `deschepper_mapping/`.

It needs the genome from `01_download_tephritid_genomes.sh`,
`known_Y_sequences.fasta` from the pseudo-chromosome enrichment stage and the
integration results.

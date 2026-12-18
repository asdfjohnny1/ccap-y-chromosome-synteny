# Soma and germline male:female ratios

Results of `scripts/02_soma_vs_germline_dosage.R`; plot in
`results/mf_ratio_soma_vs_germline.png`.

Soma is abdomen, the only tissue with both sexes. Germline compares testis with
young and old oocytes, so it also differs in organ and cell composition. Each
gene's ratio is `log2((mean male + 1) / (mean female + 1))`.

## Median log2(M:F) by chromosome

| Chromosome | Soma median | Soma genes | Germline median | Germline genes |
|---|---|---|---|---|
| Proto Chr 1 (X) | -0.43 | 3759 | 0.01 | 3886 |
| Proto Chr 3 | -0.38 | 2698 | 0.15 | 2828 |
| Proto Chr 4 | -0.41 | 2955 | 0.14 | 3049 |
| Proto Chr 5 | 0.42 | 5 | 1.53 | 4 |
| Proto Chr 6 | -0.42 | 2923 | 0.17 | 3025 |
| Proto Chr Y | -0.12 | 466 | -0.12 | 478 |
| other | -0.34 | 57 | 0.61 | 63 |

## Sex-determination genes

| Gene | ID | Chromosome | Soma log2(M:F) | Germline log2(M:F) |
|---|---|---|---|---|
| *Cctra* | CCAP1982_LOCUS13225 | Proto Chr 6 | -1.85 | 0.15 |
| *Cctra2* | CCAP1982_LOCUS19978 | Proto Chr 4 | -1.90 | -0.61 |

MoY maps to CAJHJT010000023.1:14,105,517-14,117,937, where the annotation has no
gene, so it is absent from the count matrix.

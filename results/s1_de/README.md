# s1_de

## `pseudobulk/` — Sub 2 DE rerun and the §6.3 DE features

Command: `.venv/bin/python -m src.s1_de.pseudobulk` (PyDESeq2 0.7.0, ~2 min on a laptop). Run 28 Nov 2026.

Settings (PLAN §4 S1): pseudobulk per donor × label, ≥ 10 cells; ≥ 10 donors per arm; design
`~ n_genes_mean + sex + age_binned_10 + chip_version + condition` (n_genes_mean z-scored; all
runs kept every term, see `runs.csv`); CD_inflamed vs Healthy; apeglm-shrunk LFC on the
all-donor run; Discovery and Replication run separately for the replication check. Genes need
≥ 5 counts in ≥ 10 donors to be tested.

| Label | Donors (infl v healthy) | Genes tested | padj < 0.05 | Replicate in both cohorts |
|---|---|---|---|---|
| Fibroblasts | 48 v 104 | 12,825 | 601 | 29 |
| Macrophages CD163-lo | 60 v 177 | 8,319 | 586 | 76 |
| Macrophages CD163-hi | 57 v 148 | 13,667 | 2,819 | 460 |
| Macrophages ITGA4+ | 60 v 93 | 14,187 | 1,645 | 85 |
| CXCL9/10+ macrophages, S100A8/9+ and SOD2+ monocytes | 6, 9, 4 healthy | skipped (< 10 healthy donors; S2 covers them) | | |

`de_features.csv`: one row per atlas gene (33,538). `de_lfc_fibro`, `de_p_fibro` (−log10 padj,
capped at 10); `de_lfc_myeloid`, `de_p_myeloid` from the macrophage subtype with the highest
|shrunk LFC| × min(10, −log10 padj), named in `de_myeloid_subtype`. Untested genes have LFC 0 and
p 0 (`de_tested_<subtype>` = 0). Also `replicates_<subtype>` and `direction_agrees_<subtype>`.

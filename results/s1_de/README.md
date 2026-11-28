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

## Ambient rule in `de_features.csv` (28 Nov, Seoyeon's review)

The 66 genes flagged `ambient` in `results/de/de_summary.csv` are ≥ 20× higher in another lineage
than in the focus cells, so their DE inside fibroblasts and macrophages is contamination. In the
rerun, 33 of them were significant: IGKC −log10 padj 10 in ITGA4+ macrophages; CD2, CD96, THEMIS
and REG1A/B were also significant. `de_features.csv` now treats them as not tested in every focus
label: LFC 0, p 0, `de_tested_*` 0, `replicates_*` 0, `direction_agrees_*` blank. A new column
`ambient` = 1 marks them. All other 33,472 genes are unchanged. The per-run `de_<subtype>_<cohort>.csv` tables are untouched.

Rebuilt without PyDESeq2 by `.venv/bin/python -m src.s1_de.pseudobulk --features-only`.
`s1_de.csv` (the S1 main file) should inherit this: build it from `de_features.csv`, or drop
the `ambient` genes. S4 applies the same rule to focus labels (`src/s4_signalling/README.md`).

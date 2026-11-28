# Donor-level differential expression (first pass of S1)

Run 28 Nov 2026 by `scripts/pseudobulk_deseq2.py` (PyDESeq2 0.4.12) on the IBDverse atlas focus cells. One sample = all cells of one subtype from one donor (summed raw counts); donors, not cells, are the unit of replication.

**This run predates PLAN.md and differs from its S1 settings** (see the table at the bottom). Use it as a starting point; rerun with the PLAN settings before it feeds the final ranking.

## Files

| File | What it holds |
| --- | --- |
| `de_summary.csv` | One row per gene: the shared-table columns below |
| `de_<subtype>_<contrast>_<cohort>.csv` | Full PyDESeq2 results (`baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj`, donors per arm) |
| `lineage_cpm.csv` | CPM per gene in each of the 8 lineages and each focus subtype; used for the ambient-RNA flag |

Subtypes: `fibro`, `macro_CD163lo`, `macro_CD163hi`, `macro_ITGA4`, `macro_CXCL9`, `mono_S100A8`, `mono_SOD2`.
Contrasts: `infl_vs_healthy` (main), `infl_vs_uninfl`, `uninfl_vs_healthy`. Cohorts: `all`, `Discovery`, `Replication`. A file is missing when a condition had fewer than 3 donors with ≥ 20 cells.

## Key columns in `de_summary.csv`

| Column | Meaning |
| --- | --- |
| `de_score_<subtype>` | Wald statistic, CD_inflamed vs Healthy, all donors (signed) |
| `de_score_fibro` / `_macro` / `_mono` | Group score = mean of its subtypes' Wald statistics |
| `replicates_<subtype or group>` | padj < 0.05 in both Discovery and Replication, same direction (any subtype, for groups) |
| `n_subtypes_replicating_macro` | How many macrophage subtypes replicate |
| `ambient_<subtype or group>` | Gene ≥ 20× higher (CPM) in another lineage than in the focus cells: likely free-floating RNA |
| `exclude_reason` | `junk_gene` (immunoglobulin, haemoglobin, mitochondrial, ribosomal) and/or `ambient_in_all_tested_groups` |
| `de_maxabs_score` | Largest absolute group score, blank for excluded genes |

## Results at a glance (CD_inflamed vs Healthy)

| Subtype | Donors (inflamed v healthy) | padj < 0.05 | Replicate in both cohorts |
| --- | --- | --- | --- |
| Fibroblasts | 33 v 59 | 1,246 | 114 |
| Macrophages CD163-lo | 55 v 129 | 569 | 806 across the 4 macrophage subtypes |
| Macrophages CD163-hi | 46 v 88 | 2,922 | |
| Macrophages ITGA4+ | 55 v 38 | 1,463 | |
| Macrophages CCL3/4+ CXCL9/10+ | 12 v 3 | 12 | not testable |
| Monocytes S100A8/9+ | 38 v 5 | 34 | 0 |
| Monocytes SOD2+ | 11 v 3 | 0 | not testable |

246 genes carry an `exclude_reason` (180 junk, 57 ambient, 9 both). Monocyte and CXCL9/10+ results rest on 3–5 healthy donors: use PLAN S2 (expansion + markers) for those states instead.

Early signals: OSMR up in fibroblasts and replicates; OSM up in monocytes; IL1B, CXCL9, FCGR1A, FCGR3A up in macrophages; CXCL1, CXCL6, PDPN, STAT1 up in fibroblasts.

## Differences from PLAN.md §4 S1

| Setting | This run | PLAN.md |
| --- | --- | --- |
| Min cells per donor × subtype | 20 | 10 (20 as sensitivity) |
| Min donors per arm | 3 | 10 |
| Gene filter | ≥ 10 counts in ≥ smaller-arm donors | + protein-coding, detected in ≥ 5% of cells |
| Design | `~ sex + cohort + condition` (cohort dropped within a cohort) | `~ n_genes_mean + sex + age_binned_10 + chip_version + condition` |
| Replication threshold | padj < 0.05 | padj < 0.1 |
| Score | Wald statistic | `|shrunken log2FC| × min(10, −log10 padj)`, signed |

## Rerun

Needs the atlas at `data/IBDverse_TI_atlas_300k_cells.h5ad` and `pydeseq2`, `anndata`, `scipy`. Finished comparisons are reused; delete `results/de/` (or single files) to recompute. About 15–20 minutes from scratch.

```bash
python scripts/pseudobulk_deseq2.py
```

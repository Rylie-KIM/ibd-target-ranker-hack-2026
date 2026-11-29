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

`expr_max` (added 28 Nov, Dae): log(1 + CPM) in the focus subtype where the gene is highest, named in
`expr_max_subtype`. CPM comes from the all-donor runs' `baseMean`, divided by that run's total
`baseMean` × 1e6, because raw `baseMean` scales with pseudobulk depth (77k in CD163-lo vs 510k in
ITGA4+ summed over genes) and would just pick the deepest subtype. Untested and ambient genes get 0;
the three skipped subtypes are not in it. Already log-transformed. Rebuilt with `--features-only`; all
other columns unchanged. 15,830 genes > 0; e.g. COL1A1 6.9 (fibro), CD163 5.8 (CD163-lo), ALB 0.

Datasets for the learned ranker (PLAN §6.3), built by `python -m src.ranking.datasets` (column list in
that module's docstring; tests in `tests/test_datasets.py`):
- `results/ranking/dataset_ml.csv`: all 15,129 universe genes, 8 features (DE ×4, expr_max, s2_score,
  lr_score, s3_z). Target `target_ibd_genetic_score` (last column) = Open Targets
  `IBD_genetic_association` (1,695 genes > 0). No clinical data in either dataset (no known-target labels, verdicts or clinical
  scores), to keep clinical-trial bias out of the model.
- `results/ranking/dataset_rwr.csv`: the 9,664 universe genes in STRING, the 8 plus rwr_score and
  net_degree; no target (not trained) and no Open Targets data (no gen_score; rwr_score averages only
  the S1, S2 and S4 walks, leaving out the S5 Open Targets genetics walk).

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

## Design check: is the chip term costing power? (28 Nov, Seoyeon's review)

**Question.** Fibroblast genes replicating in both cohorts dropped from 114 (first pass) to 29 (rerun). Of the 93 lost, 78 are still padj < 0.05 with all donors; they mostly fail in Discovery (median padj 0.35). The suspect is `chip_version`, which is confounded with condition in every focus label (donors with ≥ 10 cells):

| Label | chip-b (inflamed / healthy) | chip NA (inflamed / healthy) |
|---|---|---|
| Fibroblasts | 10 / 0 | 0 / 1 |
| Macrophages CD163-lo | 13 / 2 | 0 / 5 |
| Macrophages CD163-hi | 10 / 1 | 0 / 5 |
| Macrophages ITGA4+ | 13 / 0 | 0 / 4 |

**Test.** The fibroblast DE was rerun under five designs with `src/s1_de/chip_experiment.py` (this module's `run_one`, unchanged except the covariates and donors; PyDESeq2 0.7.0). Design E drops the chip-b and chip-NA donors and has no chip term, so the chip cannot leak into the disease effect: it is the clean comparison. Counts exclude the 66 ambient genes. Raw table: `chip_experiment.csv`.

| Design | Covariates | All padj < 0.05 | Discovery | Replication | Replicating | OSMR | CCL2 |
|---|---|---|---|---|---|---|---|
| **A (current)** | n_genes + sex + age + chip | 601 | 87 | 165 | **29** | yes | no |
| B | n_genes + sex + age | 1,031 | 385 | 186 | 78 | yes | no |
| C | sex + age + chip | 964 | 152 | 283 | 53 | yes | no |
| D | sex + age | 1,629 | 699 | 350 | 154 | yes | yes |
| **E (clean)** | n_genes + sex + age, chip-b/NA donors dropped | 620 | 100 | 162 | **31** | yes | no |

**Reading.**
1. **A ≈ E (29 vs 31).** With chip-b present only in inflamed donors, the chip term in effect drops those donors' disease information. That is what removing them does, so the current design is honest, not wasteful.
2. **B is not safe.** Without the chip term, Discovery jumps from 87 to 385 significant genes. Five extra inflamed donors cannot explain a fourfold rise, so the chip-b donors differ strongly. Whether that is the chip or more severe disease cannot be told apart in this data. B's extra replicating genes (78 against 31 for E) may be technical.
3. **The n_genes term matters, but moderately** (C 53 → A 29). Inflamed fibroblasts capture about 1.27× more genes per cell, so the term removes a known quality difference.
4. **The first pass's 114 behaves like D** (no chip or quality terms: 154). Many first-pass "replicating" genes probably carried chip or quality differences. CCL2 replicates only in D.
5. **OSMR replicates under every design**: a robust example for the rationale.

**Decision (proposed to Dae): keep design A.** The drop from 114 to 29 is the honest removal of confounding, not lost power. S1 seeds still fill easily from macrophages (539 replicating genes).

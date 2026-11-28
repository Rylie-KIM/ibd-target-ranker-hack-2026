# S3 Geneformer knockout screen

**Summary for the team: [`FINDINGS.md`](FINDINGS.md)** (description, findings, Pat's result, what Dae and Batuhan run).

Owner Pat · PLAN §4 S3 · model `gf-12L-38M-i4096` (Geneformer V2, 512-dim) on Helical. Pilot (28 Nov 18:22–18:47) in `pilot/`, see the end of this file. Full screen from 19:17 UTC.

## Commands (from the repo root)

```
.venv/bin/python -m src.s3_geneformer.sample_cells          # cells, testable genes, null pool (shared, once)
.venv/bin/python -m src.s3_geneformer.knockout --shared     # s3_shared.h5ad (Pat runs it once)
.venv/bin/python -m src.s3_geneformer.knockout --person <pat|dae|batuhan>   # s3_<person>_<k>.h5ad
#   upload + register + embed each file on Helical (run_log.md); download each embedding to
#   results/s3_geneformer/embeddings/screen/emb_<file>.npy
.venv/bin/python -m src.s3_geneformer.score --shared results/s3_geneformer/embeddings/screen/emb_s3_shared.npy
.venv/bin/python -m src.s3_geneformer.score --person <person> results/s3_geneformer/embeddings/screen/emb_s3_<person>_*.npy
.venv/bin/python -m src.s3_geneformer.run                   # merge split/results_*.csv -> s3_geneformer.csv
.venv/bin/python -m src.s3_geneformer.pca_control           # PCA control (local, all testable genes)
```

**Dae / Batuhan:** you need only the atlas and this branch. `knockout --person <you>` rebuilds your files with the same cells and per-gene seeds. The shared embeddings you score against are committed (`screen/shared_base.npz`, `null_scores.csv`), so you do **not** rerun the shared file. Use Ensembl `var_names` as the files already do. Commit `split/results_<you>.csv`, then `run.py` merges.

## Design

| Piece | What |
|---|---|
| Cells (`cells_sampled.csv`) | 300 healthy fibroblasts (reference), 300 inflamed fibroblasts (control), 300 CD163-hi/lo macrophages (identity gate), ≤ 10 per donor. Same cells as the pilot |
| Testable genes (`testable_genes.csv`) | Ensembl ID in Geneformer's gc104M vocabulary **and** detected in ≥ 10% of all 1,980 inflamed fibroblasts: 8,949 of 33,538 (Pat 3,126 · Dae 3,121 · Batuhan 2,702). The rest are `tested = 0` and are never run: knocking out a gene that is already 0 changes nothing |
| Knockout | Copies of the control cells **that express the gene** (up to 60; median 60, min 15), with that gene set to 0. Per-gene seed = 20261128 + atlas position |
| Null pool (`null_genes.csv`) | 150 testable genes, 50 per fibroblast \|Wald\| bin (< 2, 2–5, ≥ 5), spread over detection 10–25 / 25–50 / ≥ 50%. Protein-coding by symbol, not ambient/junk, not OSMR/IL1R1. No S6 labels used |
| Shared file | reference + control + macrophages + the 150 null knockouts, embedded once. It fixes the healthy–inflamed axis, the unedited embedding of every control cell, and the nulls |
| Block files | Knockouts only, ≤ 45k cells per file, plus 30 unedited control `anchor` cells. These check that each job embeds them exactly as the shared job did |

**Scores** (`score.py`): Δ = mean over knockout cells of (z_ko − z_base)·(h − d)/‖h − d‖, where h and d are the means of per-donor means of the reference and control cells (> 0 = toward healthy). `ci_low` is the 2.5th percentile over 1,000 donor bootstraps. `z` = (Δ − mean null Δ) / √(between-gene null variance + the gene's own sampling variance δ_sd²/n_cells), with nulls from the gene's own detection × DE bin (self excluded; nulls without a DE score are not used). Without the sampling term, genes with only 15–45 knockout cells passed 3–4× as often as genes with 60 cells. `z_naive` keeps the plain version. `passed` = z ≥ 2, ci_low > 0 and identity ≥ 95%. `identity` = share of knockout cells closer to the fibroblast centroid than to the macrophage centroid.

## Files

| File | What |
|---|---|
| `s3_geneformer.csv` | **Main file**, one row per atlas gene (33,538): `ensembl_id, symbol, tested, delta, z, ci_low, passed` + extras (`owner, n_cells, identity, det_bin, de_bin, is_null, untested_reason`, ...) |
| `split/results_<person>.csv` | One block's scored genes (all genes on that person's list) |
| `testable_genes.csv`, `null_genes.csv`, `null_scores.csv`, `cells_sampled.csv` | Shared set-up |
| `screen/gates.json`, `screen/shared_base.npz` | Gate results; shared base embeddings (control, reference, macrophages, axis) |
| `screen/s3_<file>_genes.csv`, `screen/manifest_*.json`, `screen/anchors_<person>.json` | What is in each Helical file; anchor check per file |
| `pca_control.csv` | PCA control Δ and z for all 8,949 testable genes |
| `cosine_check.csv` | Helical-skill cosine shift on the same embeddings, against our Δ and z |
| `run_log.md` | Helical dataset ids, run ids, quotes, times |
| `embeddings/` | h5ad and `.npy` (git-ignored) |

## Results

**Status 28 Nov 20:25 UTC: shared run and Pat's block are done (3,126 of 8,949 testable genes). Dae (3,121) and Batuhan (2,702) are still to run.** Until all three are in, `run.py` writes their genes as `untested_reason = not_run`. Per PLAN, S3 cannot be used as a source until coverage is complete.

**Gates (shared run):**
- Donor-grouped AUROC, inflamed vs healthy, unedited cells: **0.713** (≥ 0.65, pass).
- Identity: every null gene ≥ 95% (median 100%). In Pat's block, 3,119 of 3,126 genes are ≥ 95%; the minimum is 87.8%.
- Reproducibility: in all 4 block jobs the anchor cells are **identical** to the shared job (max |diff| = 0), so every block can be scored against one shared base.

**Pat's block (atlas positions 1–11,180):**
- 11,180 genes: 3,126 tested; 4,571 not in Geneformer's vocabulary; 3,483 detected in < 10% of inflamed fibroblasts (2,334 of those are 0 in every one).
- **50 passed** (z ≥ 2, ci_low > 0, identity ≥ 95%) = 1.6% of tested genes. The first version of `z` gave 92, but most of those were noise from genes with few knockout cells (fixed after review; `z_naive` is kept as a column).
- Top by z: RPS8, REG1A (fails identity, 94%), ISG15, HERC5, EEF1A1, CSF1, GBP1, TSC22D2, IFI44L. Interferon genes stand out (ISG15, HERC5, GBP1, IFI44L, IFIH1, HLA-DRA). Ribosomal hits (RPS8, RPS3A) are removed later by the PLAN §8 filters, not here.
- **Honest reading:** the signal is modest. The pass rate (1.6%) is no higher than chance (~2.3% reach z ≥ 2 by chance), so the screen as a whole adds little. What it offers is a ranking whose top is biologically coherent (an interferon cluster), not a long list of confident hits. Because nulls are matched on DE, the high-DE bin is compared with other strongly DE inflammatory genes (STAT1, CXCL1, CXCL6, PDPN are nulls there). So OSMR moves toward healthy (Δ = 0.0072, ci_low > 0) but its z is only 0.39, and IL1R1's is 0.80. Neither passes, as the plan intends: S3 should not just repeat DE.

**PCA control** (`pca_control.csv`, all 8,949 testable genes): Spearman ρ(z, z_pca) = **0.17** over the 3,224 scored genes (Pat's block + all nulls), and the two top-100 lists share 14 genes. So Geneformer ranks genes differently from a linear expression model, i.e. it is not just restating expression.

**Cost:** shared 0.3858 + Pat's block 2.6935 = **3.08 credits** (balance 31.67 → 28.59). Upload of 1.63 GB on a ~16 Mbit/s uplink took 31 min; each embedding job took 10–23 min, all running in parallel.

## Pilot (28 Nov 18:22–18:47)

Four files (A, B, C with symbol names; V with Ensembl names). It found: gate AUROC 0.717; identity 98–100%; 0.3 credits per job + 9e-6 per cell; deterministic embeddings across jobs. It also found three fixes, now built into the screen: (1) Ensembl IDs as `var_names`, because Helical maps outdated atlas symbols such as WARS, CYR61 and WISP1 to nothing; (2) skip genes outside the vocabulary (their Δ is exactly 0); (3) DE-stratified nulls, because random genes never reach |Wald| > 5. Details: `pilot/`, `pilot_build.py`, `pilot_score.py`.

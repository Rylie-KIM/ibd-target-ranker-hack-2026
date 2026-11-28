# S3 Geneformer: pilot (28 Nov 2026)

Owner Pat · PLAN §4 S3 · model `gf-12L-38M-i4096` on Helical. The main file `s3_geneformer.csv` is header-only until the full screen of every atlas gene (three blocks in `split/`, PLAN §4 S3) is merged by `src/s3_geneformer/run.py` (still a stub).

## Commands

```
.venv/bin/python -m src.s3_geneformer.pilot_build --set abc   # timing files A, B, C (as run)
.venv/bin/python -m src.s3_geneformer.pilot_build --set v     # fix-test file V
# upload, register, embed on Helical (job ids in run_log.md); download to embeddings/pilot/emb_<X>.npy
.venv/bin/python -m src.s3_geneformer.pilot_score results/s3_geneformer/embeddings/pilot/emb_{A,B,C,V}.npy
```

Inputs: atlas (`data/`), `results/de/de_summary.csv` (gene choice, DE bins), `external/s3_geneformer/token_dictionary_gc104M.pkl` (vocabulary).

## Files

| File | What |
|---|---|
| `run_log.md` | Helical dataset ids, run ids, quotes, times, balance |
| `pilot/pilot_<X>_genes.csv` | knocked-out genes per file: Ensembl ID, `in_vocab`, detection in control cells, cells used |
| `pilot/pilot_scores.csv` | per gene: delta, cos_shift, self_cos, identity, DE bin, `z_null` (all random genes), `z_matched` (same detection × DE bin) |
| `pilot/manifest_<set>.json`, `pilot/timing.csv` | build parameters, file sizes; upload/run timestamps |
| `embeddings/pilot/` | knockout `.h5ad` and embedding `.npy` (git-ignored) |

## Design

300 healthy reference + 300 inflamed control fibroblasts (≤ 10 per donor); per gene, 60 copies of control cells that express it with the gene set to 0. File V also holds 300 unedited macrophages (CD163-hi/lo) for the identity gate.

| File | Cells | Genes | var_names |
|---|---|---|---|
| A | 1,800 | 20 top replicating fibroblast DE genes (incl. OSMR, IL1R1) | symbols |
| B | 1,677 | 20 random expressed genes (det ≥ 10%) | symbols |
| C | 9,240 | 75 top DE + 75 random | symbols |
| V | 1,790 | 11 genes that did not move in A–C + 5 that did | **Ensembl IDs** |

## Results

**Speed and cost** (A, B, C submitted together):
- Jobs run in parallel; ~3 min fixed overhead + ~50–100 cells/s per job (B 1.7k cells 3:20, A 1.8k 5:04, C 9.2k 6:14, V 1.8k 2:56).
- 0.3 credits per job + 9e-6 per cell; the whole pilot cost ~1.3 credits (33.00 → 31.67).
- Upload ~1.4 MB/s total on the venue wifi; files ~9.6 KB per cell (gzip). The full screen has 8,949 testable genes (in the vocabulary and detected in ≥ 10% of inflamed fibroblasts; Pat 3,126, Dae 3,121, Batuhan 2,702 of the `split/` blocks). At 60 cells each that is ~180k cells ≈ 1.7 GB, ~1.6 credits + 0.3 per job and ~30 min upload per person; jobs can run in parallel.
- Output is a bare `n_cells × 512` float32 `.npy` in file row order (row count checked).
- Deterministic: identical cells give identical embeddings across jobs (max |diff| 1e-6).

**Gates:**
- Gate 1 (donor-grouped AUROC, inflamed vs healthy, unedited cells): **0.717** with symbol names, **0.713** with Ensembl names. Passes (≥ 0.65).
- Identity (V): 98.3–100% of edited cells per gene stay closer to the fibroblast than to the macrophage centroid. Passes (≥ 95%).

**Signal (A–C, symbol names):** random genes Δ mean −0.0003, sd 0.0029 (n = 95). Against all random genes, 22 of 95 top-DE genes have z ≥ 2 (4 of 95 random). OSMR z = 4.9, IL1R1 z = 3.6; GBP1, STAT1, LAP3 strongest. **Not evidence yet:** these genes were chosen for being up in inflamed fibroblasts, and only 4 of 95 had a DE-matched null (none of those reached z ≥ 2). See fix 3.

## Fixes found by the pilot (now in PLAN §4 S3)

1. **Ensembl IDs as `var_names`.** With symbols, Helical maps names itself and the atlas's outdated symbols (WARS, CYR61, WISP1, C16orf72, also HLA-B, LSM2, B3GALT4) map to nothing: their knockouts changed nothing (Δ sd < 0.0013 vs ~0.02), and they were missing from every cell's input. In V, with Ensembl names, all seven move normally (Δ sd 0.016–0.027). This also changes the unedited embeddings slightly (cosine ≥ 0.986 vs symbol runs), so all screen files must use Ensembl names.
2. **Vocabulary filter.** Genes not in Geneformer's dictionary (20,271 genes; 19,671 of the atlas's 33,538 IDs) have Δ exactly 0 in V (AC104806.2, MEF2C-AS1, TP53TG1, PVT1): mark them `tested = 0`. The filter is slightly conservative: SOD2's atlas ID (ENSG00000112096, since retired) is not in the dictionary, yet it still moved, so Helical resolves some retired IDs itself.
3. **DE-stratified nulls.** None of 95 random genes had |Wald| > 5 in fibroblasts, so plain random nulls cannot match high-DE screened genes. The screen draws its 150 nulls evenly across |Wald| < 2 / 2–5 / > 5.

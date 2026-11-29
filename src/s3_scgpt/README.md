# S3b: scGPT check of the Geneformer hits (PLAN §4 S3b) · Seoyeon

scGPT is not a sixth source. It decides which Geneformer-passed genes count as S3 support.

## Steps

| Step | Command | Output | Credits |
|---|---|---|---|
| 1 build | `python -m src.s3_scgpt.build --shared` and `--hits` | `results/s3_scgpt/embeddings/s3b_{shared,hits}.h5ad`, `*_genes.csv`, `vocab_check.csv`, `manifest_*.json` | 0 |
| 2 run 1 | Helical `scgpt` on `s3b_shared.h5ad` (18,184 cells) | `emb_s3b_shared.npy` | ~0.55 |
| 3 score 1 | `python -m src.s3_scgpt.score --shared <emb>` | `gates.json`, `null_scores.csv`, `shared_base.npz`. **Stop if a gate fails** | 0 |
| 4 run 2 | Helical `scgpt` on `s3b_hits.h5ad` (17,250 cells), only after gates pass | `emb_s3b_hits.npy` | ~0.54 |
| 5 score 2 | `python -m src.s3_scgpt.score --hits <emb>` | `results/s3_scgpt/s3_scgpt.csv` | 0 |
| 6 apply | `python -m src.s3_scgpt.apply` | adds `scgpt_z, scgpt_ci_low, scgpt_confirmed` to `s3_geneformer.csv`; `score` = z for confirmed genes only | 0 |

Quote and agree in chat before each paid run (steps 2 and 4). Rerun step 6 after any rerun of `src.s3_geneformer.run`.

## Design (what differs from S3 Geneformer, and why)

- **Same as S3:** cells (`cells_sampled.csv`), per-gene knockout cell choice and seeds, inflamed → healthy axis (from scGPT's own embeddings), `ci_low` (donor bootstrap), detection × DE-matched null z, identity check, gates (AUROC ≥ 0.65; ≥ 95% of nulls keep identity ≥ 0.95). Functions imported from `src/s3_geneformer/score.py`.
- **Gene names:** `var_names` = current HGNC symbol of each Ensembl ID (scGPT's vocabulary is symbols); only vocabulary genes are uploaded.
- **Input length:** Helical's scGPT reads ≤ 1,200 tokens (`<cls>` + 1,199 genes) and samples genes at random above that; 79% of the sampled fibroblasts (median 2,700 genes) are above it. So every cell is capped at its top 1,199 vocabulary genes by count, and no cell reaches the limit: the input is deterministic.
- **Paired knockouts:** a plain cap would drop the knocked-out gene from most of its cells (median 16 of 60 cells keep it). So each knockout cell is uploaded twice: `base` = top 1,198 other genes + g, `ko` = the same genes without g, and Δ = (ko − base) · axis. The pair differs only by g. This doubles the knockout cells (~1.1 credits for both runs instead of ~1).
- **Anchors:** 30 duplicated control cells in each file; within run 1 they must equal their control cells, and in run 2 they must equal run 1 (max |diff| ≤ 1e-3), otherwise scoring stops.

## Rule (fixed before the results)

confirmed = scGPT z > 0 and scGPT ci_low > 0. `score` in `s3_geneformer.csv` = Geneformer z for passed **and** confirmed genes, blank for all others and for the 66 ambient genes. If run-1 gates fail: `score` = Geneformer z for passed genes only.

Report: gates, confirmed of 164 tested, confirmation rate of the nulls (chance rate), top-100 change after rerunning the ranking.

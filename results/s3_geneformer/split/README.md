# Geneformer gene split

All 33,538 genes in the IBDverse atlas, in the atlas's own gene order, cut into three consecutive blocks. Every gene is in exactly one file (checked: no overlap, none missing). The split is only to share out the Helical runs; `src/s3_geneformer/split_genes.py` rebuilds these lists byte for byte, and `--merge` joins the three result files into `s3_geneformer.csv`.

Columns: `atlas_position`, `ensembl_id`, `symbol`.

## Download your list

| Person | Atlas positions | Genes | First → last gene | Download |
|---|---|---:|---|---|
| Pat | 1–11,180 | 11,180 | MIR1302-2HG → RNGTT | [genes_pat.csv](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/raw/geneformer/results/s3_geneformer/split/genes_pat.csv) |
| Dae | 11,181–22,359 | 11,179 | AL353135.1 → LINC00410 | [genes_dae.csv](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/raw/geneformer/results/s3_geneformer/split/genes_dae.csv) |
| Batuhan | 22,360–33,538 | 11,179 | LINC00380 → FAM231C | [genes_batuhan.csv](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/raw/geneformer/results/s3_geneformer/split/genes_batuhan.csv) |
| **Total** | 1–33,538 | **33,538** | | |

Click your link (you must be signed in to GitHub), or from a clone:

```bash
git fetch origin geneformer
git checkout origin/geneformer -- results/s3_geneformer/split/genes_<you>.csv
```

When done, save your Geneformer output as `results/s3_geneformer/split/results_<you>.csv` (one row per gene, keep `ensembl_id`) and push it to this branch.

## Run your third (same set-up for everyone)

Batuhan's third is done (`results_batuhan.csv`). To keep the three parts comparable, build and score yours with the same two scripts. They use the same 30 inflamed cells, 100 healthy reference cells and 50 shared null genes for everyone (fixed seed, nulls drawn genome-wide).

Testable rule: a gene is knocked out only if it is detected in ≥ 10% of all 1,980 inflamed fibroblasts. Every other gene gets `tested = 0`.

```bash
.venv/bin/python scripts/build_screen.py --tag <you>      # needs the atlas in data/; writes data/screen/screen_<you>.h5ad (~3,200 genes, ~98k cells)
```

Upload `screen_<you>.h5ad` to Helical and embed it with `gf-12L-38M-i4096`. The cost is 0.3 + 0.000009 per cell, about 1.2 credits. Batuhan's 86k cells took 8 minutes. Download the `.npy`, then:

```bash
.venv/bin/python scripts/score_screen.py <embeddings.npy> <you>
cp data/screen/results_<you>.csv results/s3_geneformer/split/
```

Batuhan's result: AUROC 0.726 (gate passes), but 47 of 2,809 genes pass, about the chance rate (random embeddings give 50). Check whether your third looks the same.

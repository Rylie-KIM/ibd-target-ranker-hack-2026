# Geneformer gene split

All 33,538 genes in the IBDverse atlas, in the atlas's own gene order, cut into three consecutive blocks. Every gene is in exactly one file (checked: no overlap, none missing).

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

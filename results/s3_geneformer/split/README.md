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

**Use `src/s3_geneformer/` (Pat, 28 Nov ~21:00): see `../FINDINGS.md` §5 for the exact commands.** It uses the shared cells, nulls and base embeddings, which are committed and already embedded once, so you do not rerun them. It also applies the pilot fixes: Ensembl gene names, vocabulary filter, DE-matched nulls, cell-type check. Pat's third is done (`results_pat.csv`: 3,126 tested, 50 passed).

`scripts/build_screen.py` / `scripts/score_screen.py` (Batuhan, 19:47) were written before the pilot fixes reached this branch. They use symbol names, 30 cells, cosine shift and non-DE nulls, so `results_batuhan.csv` cannot be merged with the other thirds. `src/s3_geneformer/run.py` skips it. Batuhan's third needs one rerun with the commands in `../FINDINGS.md` §5. For the record, his run gave AUROC 0.726, and 47 of 2,809 genes passed, about chance level.

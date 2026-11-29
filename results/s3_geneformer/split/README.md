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

**Use `src/s3_geneformer/` (Pat, 28 Nov ~21:00): see `../FINDINGS.md` §5 for the exact commands.** It uses the shared cells, nulls and base embeddings, which are committed and already embedded once, so you do not rerun them. It also applies the pilot fixes: Ensembl gene names, vocabulary filter, DE-matched nulls, cell-type check.

**All three thirds are done with this pipeline and merged (29 Nov):**

| Third | Tested | Passed | Commit |
|---|---:|---:|---|
| Pat | 3,126 | 50 | `4e457c7` |
| Dae | 3,121 | 62 | `1384ef3` |
| Batuhan | 2,702 | 56 | `48d6242` |
| **Merged** (`../s3_geneformer.csv`) | **8,949 of 8,949 testable** | **168** | `3a16a37` |

Checked before merging: same `score.py`; 60 cells per gene; 30 anchor cells identical to the shared job in every file (max |diff| 0); shared nulls; z, z_naive and passed recompute exactly from each file; no gene in two thirds. Gates: AUROC 0.713, null identity median 1.0, so `run.py` reports S3 as usable.

If you build files with pandas 3, set `anndata.settings.allow_write_nullable_strings = False` before writing. Helical cannot read pandas-3 "nullable-string-array" names ("Index of obs must match index of X").

Batuhan's first run (`scripts/build_screen.py` / `scripts/score_screen.py`, 19:47) predates the pilot fixes. It used symbol names, 30 cells, cosine shift and non-DE nulls, gave AUROC 0.726 and passed 47 of 2,809 genes (about chance level), and was replaced by the rerun above.

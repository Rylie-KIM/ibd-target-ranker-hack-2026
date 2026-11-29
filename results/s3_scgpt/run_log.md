# S3b scGPT Helical run log

Model `scgpt` (rates from `listModels`: 0.4 credits per job + 8e-6 per cell). Account: Seoyeon's. Every paid run quoted and approved in chat first. Times UTC.
Files built by `src/s3_scgpt/build.py` (HGNC-symbol `var_names`, ≤ 1,199 genes per cell, paired base/ko knockouts). Both uploaded 29 Nov 01:37 as one part each (~30 s, in parallel).

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Succeeded | Embedding artifact |
|---|---|---|---|---|---|---|
| 1 shared | `ibd_s3b_scgpt_shared_ref_ctrl_nulls` / `13c068f6-2c6c-4108-ae29-10f2f6edd533` | 18,184 | 0.5455 | 01:40:36 | 01:43:11 | run `mcp-2026-11-29T01-40-36-215Z-8immgi` |
| 2 hits | `ibd_s3b_scgpt_hits` / `ef4a9d2a-dad2-419b-a14c-eb93c148f46f` | 17,250 | 0.5380 | 01:48:51 | 01:51:27 | run `mcp-2026-11-29T01-48-51-960Z-yjdazp` |

Balance: 33.00 before run 1 (5 free + 28 paid added by Seoyeon).

Run 1 gates (`gates.json`): donor-grouped AUROC 0.7315 (pass), 98% of null genes keep identity ≥ 0.95 (pass), 30 duplicated anchor cells embed identically to their control cells (max |diff| 0: input deterministic). Null confirmation rate (z > 0 and ci_low > 0) = 4.0%.

Run 2: anchor cells identical to run 1 (max |diff| 0). Result (rule fixed before: z > 0 and ci_low > 0):
6 of 164 tested hits confirmed (3.7%): CCL11 (scGPT z 10.2), CCL2 (4.0), APOE (3.2), ACTB, C1R, RORA.
Null rate 4.0%, so ~6.6 expected by chance (binomial p = 0.64). ci_low > 0: hits 3.7%, nulls 4.0%.
scGPT z >= 2: hits 6.1%, nulls 2.0%. Spearman(Geneformer z, scGPT z) over 313 genes = 0.04 (p = 0.47).
Applied with src/s3_scgpt/apply.py: S3 score now set for those 6 genes only (was 8,949).
Total spent: ~1.08 credits.

## S3c axis rebuild (PLAN §4 S3c)

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Succeeded | Embedding artifact |
|---|---|---|---|---|---|---|
| 3 fibro_all | `ibd_s3c_scgpt_fibro_all_axis` / `fdf905e3-df03-4063-b732-0bb4a07b76de` | 5,678 (3,698 healthy + 1,980 inflamed) | 0.4455 | 02:25:24 | 02:28:40 | run `mcp-2026-11-29T02-25-24-597Z-57r11j` |
| 4 gf_fibro_all | `ibd_s3c_gf_fibro_all_axis` / `d8b6d966-75b4-4cae-b1e3-ea272643e09d` | 5,678 (Geneformer `gf-12L-38M-i4096`, Ensembl var_names, no cap) | 0.3512 | 02:31:16 | 02:34:20 | run `mcp-2026-11-29T02-31-16-080Z-fbk135` |

Run 3 result (`axis_gates.json`): 600 shared cells identical to run 1 (max |diff| 1e-6). New axis split-half cosine 0.76 (old 0.57; gate 0.85 fails); cosine new vs old axis 0.75.
Re-scored S3b pairs: hits confirmed 57/164 (34.8%) vs nulls 31.3%, binomial p = 0.19 -> S3 not a ranking source.

Run 4 result (`gf_axis_gates.json`): 600 S3 cells identical to Pat's shared job (max |diff| 1e-6). Geneformer axis split-half cosine 0.70 (old 600 cells) -> 0.87 (new, gate 0.85 passes); cosine new vs old axis 0.86. Axis saved in `gf_axis.npz` for the owners' re-score.

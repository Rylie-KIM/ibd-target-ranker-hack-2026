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

## Fibroblast Geneformer screen re-run on Seoyeon's account (PLAN §4 S3c continued, option B)

Input files rebuilt with `src/s3_geneformer/knockout.py` (identical cells and genes to the original screen), uploaded in parallel (~15–28 MB/s).

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Succeeded | Embedding artifact |
|---|---|---|---|---|---|---|
| gf shared | `ibd_s3_rerun_gf_shared` / `7e3ac8cd-251b-4027-82ce-c9ee52d9308b` | 9,527 | 0.3858 | 02:54:10 | | run `mcp-2026-11-29T02-54-10-645Z-q3ozc2` |

## Macrophage checks (PLAN §4 S3c continued, task 7b)

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Succeeded | Embedding artifact |
|---|---|---|---|---|---|---|
| m1 scGPT shared | `ibd_s3bm_scgpt_macro_shared` / `0fd6c7a3-eb2c-4518-b8fb-fae0309e3c8f` | 18,362 | 0.5469 | 02:57:51 | | run `mcp-2026-11-29T02-57-51-198Z-tl8mgo` |
| m2 scGPT hits | `ibd_s3bm_scgpt_macro_hits` / `d71f2840-a6f8-4b90-8602-2e937d509fe6` | 16,686 | | after m1 gates | | |
| m3 scGPT axis | `ibd_s3cm_scgpt_macro_all_axis` / `20a37ec9-a4f4-448d-b38d-0a677ba9cdb6` | 9,782 | 0.4783 | 02:57:51 | | run `mcp-2026-11-29T02-57-51-980Z-tu42t1` |
| m4 Geneformer axis | `ibd_s3cm_gf_macro_all_axis` / `e6c106d7-be43-4622-bb32-e08fff488b8b` | 9,782 | 0.3881 | 02:58:07 | | run `mcp-2026-11-29T02-58-07-185Z-0el9nj` |

## Outcome of the re-run and macrophage checks (29 Nov, written 08:30 UTC)

Fibroblast Geneformer re-run, all 11 jobs succeeded (Seoyeon's account, quotes = the original screen's):

| File | Run | Quote | Succeeded |
|---|---|---|---|
| s3_shared | `mcp-2026-11-29T02-54-10-645Z-q3ozc2` | 0.3858 | 02:59:32 |
| s3_pat_1 | `mcp-2026-11-29T03-07-00-280Z-c2vwdm` | 0.7046 | 03:43:46 |
| s3_pat_2 | `mcp-2026-11-29T03-07-01-263Z-rtvt7b` | 0.7047 | 03:22:26 |
| s3_pat_3 | `mcp-2026-11-29T03-07-02-197Z-dy7ga3` | 0.7047 | 03:40:58 |
| s3_pat_4 | `mcp-2026-11-29T03-01-40-544Z-272cnk` | 0.5795 | 03:15:06 |
| s3_dae_1 | `mcp-2026-11-29T03-02-20-920Z-00xciq` | 0.7046 | 03:17:46 |
| s3_dae_2 | `mcp-2026-11-29T03-07-02-916Z-apxnpr` | 0.7049 | 03:30:21 |
| s3_dae_3 | `mcp-2026-11-29T03-07-03-802Z-xejjqr` | 0.7047 | 03:34:07 |
| s3_dae_4 | `mcp-2026-11-29T03-01-41-300Z-8iquv4` | 0.5566 | 03:11:01 |
| s3_batuhan_1 | `mcp-2026-11-29T03-07-15-205Z-i8358v` | 0.9748 | 03:27:45 |
| s3_batuhan_2 | `mcp-2026-11-29T03-07-16-050Z-3zhi0w` | 0.8811 | 03:33:59 |

Total ~7.15 credits. The re-run shared job's control embeddings equal Pat's original job exactly (max |diff| 0.0); every screen file's anchors match (max |diff| 0).

Macrophage: m1 scGPT shared succeeded 03:03:28, m3 scGPT axis 03:01:36, m4 Geneformer axis 03:03:15; m2 scGPT hits run `mcp-2026-11-29T03-10-59-439Z-3fkoib` (quote 0.5335, approved 03:10:59) succeeded 03:29:38.
Embedding links expire after 15 min; links fetched before a long wait returned 403 and were simply re-requested.

## Known targets (S6 positives), scGPT check (29 Nov, after the ranking; a check, never a ranking input)

Built by `src/s3_scgpt/known.py build --context fibro|macro`: S6 positives that are Geneformer-testable in the context, same cells, paired base/ko knockouts and 30 anchors as S3b; scored against the S3b shared base and nulls.

| Run | Dataset (Helical name / id) | Cells (genes) | Quote (max credits) | Approved | Run id |
|---|---|---|---|---|---|
| known fibro | `ibd_s3b_scgpt_known_targets_fibro` / `89c37997-2fbc-4b60-8acb-f1a2c00011de` | 3,890 (37) | 0.4312 | 11:31:18 | `mcp-2026-11-29T11-31-18-880Z-rnzjib` |
| known macro | `ibd_s3bm_scgpt_known_targets_macro` / `ee129a0b-3b32-444a-9cd6-9f3fc704a2d5` | 5,618 (48) | 0.4450 | 11:31:19 | `mcp-2026-11-29T11-31-19-839Z-3uzzy4` |

Balance before: 21.57.
Both succeeded 11:33:55 / 11:33:56; anchors identical to the shared jobs (max |diff| 9.5e-7). Outputs: `s3_scgpt_known.csv` (fibro), `macrophage/s3_scgpt_known.csv`; merged into `results/submissions/known_targets_geneformer_ranking.csv`.
Result: fibro 1/37 confirmed (CCL11; null rate 4.0%, binomial p 0.78); macro 4/48 (ITGA4, HDAC6, IL1B, MAPK14; null rate 6.7%, p 0.40). Known-target scGPT z not above nulls (MWU p 0.34 / 0.81). Geneformer vs scGPT z: Spearman 0.19 (fibro, p 0.26), -0.07 (macro, p 0.66). scGPT vs clinical score: rho 0.01 (p 0.94), AUC approved 0.46; Geneformer: rho 0.27 (p 0.04), AUC 0.61.

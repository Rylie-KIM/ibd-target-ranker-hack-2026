# S3 Helical run log

Model `gf-12L-38M-i4096` (Geneformer V2, 512-dim). Account: Pat's. Rates from `listModels`: 0.3 credits per job + 9e-6 per cell.
Every paid run was quoted and approved in chat first. Times are UTC.

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Succeeded | Embedding artifact |
|---|---|---|---|---|---|---|
| pilot A | `ibd_s3_pilot_A_fibro_ko20_top` / `2a7ea6d8-5f0c-495d-8ac2-6ce6a7c27f5a` | 1,800 | 0.3162 | 18:22:48 | 18:27:52 | run `mcp-2026-11-28T18-22-48-261Z-uuqpxi` |
| pilot B | `ibd_s3_pilot_B_fibro_ko20_random` / `659b42ec-5d3a-4a67-9294-82e543bc1150` | 1,677 | 0.3151 | 18:22:49 | 18:26:09 | run `mcp-2026-11-28T18-22-49-174Z-g8ygjm` |
| pilot C | `ibd_s3_pilot_C_fibro_ko150_mix` / `41ca5260-0caf-4eaf-ab82-25921b7a9d2b` | 9,240 | 0.3832 | 18:22:50 | 18:29:04 | run `mcp-2026-11-28T18-22-50-072Z-ilizav` |
| pilot V | `ibd_s3_pilot_V_fibro_ensembl_vocab_test` / `954c1988-0a62-4b29-a339-cb8df5cc8edb` | 1,790 | 0.3162 | 18:43:40 | 18:46:36 | run `mcp-2026-11-28T18-43-40-450Z-zo2vj7` |

Balance: 33.00 before the pilot; 31.99 after A–C; ~31.67 after V.

Uploads: A–C uploaded together 18:18–18:21 (123 MB in 112 s, ~1.4 MB/s total); V 17 MB in 21 s.

## Full screen (28 Nov evening)

Files built by `src/s3_geneformer/knockout.py` (Ensembl `var_names`), uploaded as one part each. Pat's upload line: ~15.8 Mbit/s up, so the 1.63 GB block took 31 min (4 files in parallel, ~1.4 MB/s total).

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Succeeded | Embedding artifact |
|---|---|---|---|---|---|---|
| shared | `ibd_s3_screen_shared_ref_ctrl_nulls` / `7182ea60-6e42-44fc-ac70-5969678be026` | 9,527 | 0.3858 | 19:24:05 | 19:28:21 | run `mcp-2026-11-28T19-24-04-991Z-anpbxr` |
| pat_1 | `ibd_s3_screen_pat_1` / `5797861c-0de8-42db-b63d-b1357f20cfca` | 44,955 | 0.7046 | 19:57:05 | 20:10:29 | run `mcp-2026-11-28T19-57-05-011Z-ekrkmo` |
| pat_2 | `ibd_s3_screen_pat_2` / `f4039d83-6686-4ca3-979e-3507ce1d5374` | 44,965 | 0.7047 | 19:57:06 | 20:19:52 | run `mcp-2026-11-28T19-57-06-344Z-m1i0wj` |
| pat_3 | `ibd_s3_screen_pat_3` / `425b21cf-cff0-4ec8-8466-4447f6420cd1` | 44,957 | 0.7047 | 19:57:07 | 20:17:46 | run `mcp-2026-11-28T19-57-07-366Z-vh3lb9` |
| pat_4 | `ibd_s3_screen_pat_4` / `e64568c1-3488-43e1-ae83-c1e9120e5b1a` | 31,053 | 0.5795 | 19:57:08 | 20:07:24 | run `mcp-2026-11-28T19-57-08-292Z-tkvta8` |

Balance: 31.67 before the screen; 28.59 after the shared run and Pat's block (3.08 credits).

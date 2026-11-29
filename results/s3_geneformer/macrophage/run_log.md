# S3 second context (ITGA4+ macrophages): Helical run log

Model `gf-12L-38M-i4096`. Account: Dae's. Files built by `src/s3_geneformer/macrophage.py build` (Ensembl `var_names`, written with `allow_write_nullable_strings = False`). Every paid run was quoted and approved in chat. Times are UTC, 29 Nov.

Balance before: 26.5944.

| Run | Dataset (Helical name / id) | Cells | Quote (max credits) | Approved | Run id |
|---|---|---:|---:|---|---|
| shared | `ibd_s3m_shared_macro_itga4` / `816ecd72-da29-4d45-a3d1-e0c49255a376` | 9,676 | 0.3871 | 01:51:05 | `mcp-2026-11-29T01-51-05-244Z-zjpw1k` (succeeded 01:55:37) |
| screen_1 | `ibd_s3m_screen_1` / `d27db2d0-7e7d-458e-be55-9573fc2090ba` | 44,977 | 0.7048 | 02:01:35 | `mcp-2026-11-29T02-01-35-172Z-a67ryy` |
| screen_2 | `ibd_s3m_screen_2` / `1d5fe508-090a-4903-bfed-4b424baa6c6f` | 44,945 | 0.7046 | 02:01:36 | `mcp-2026-11-29T02-01-36-180Z-9uxw2r` |
| screen_3 | `ibd_s3m_screen_3` / `79e7f0e2-c38d-4c90-aa85-48bad2e01ff7` | 44,997 | 0.7050 | 02:01:37 | `mcp-2026-11-29T02-01-37-086Z-i0p4qc` |
| screen_4 | `ibd_s3m_screen_4` / `02cd642b-61d5-4460-8ae4-f8bbac5d8ea7` | 44,960 | 0.7047 | 02:01:38 | `mcp-2026-11-29T02-01-38-065Z-iypusr` |
| screen_5 | `ibd_s3m_screen_5` / `e4643959-c257-4aab-9cfb-a21f4ab33772` | 44,971 | 0.7048 | 02:03:54 | `mcp-2026-11-29T02-03-54-381Z-fjgbdj` |
| screen_6 | `ibd_s3m_screen_6` / `2bbdd35a-950f-41b3-a024-5c278b3d1458` | 44,945 | 0.7046 | 02:03:55 | `mcp-2026-11-29T02-03-55-281Z-25x4x4` |
| screen_7 | `ibd_s3m_screen_7` / `3a1855e0-347b-4256-96e2-4eecc25121eb` | 44,949 | 0.7046 | 02:03:56 | `mcp-2026-11-29T02-03-56-099Z-q7co3g` |
| screen_8 | `ibd_s3m_screen_8` / `736abb4c-ec7d-4f25-adb6-2d768688b21f` | 44,951 | 0.7046 | 02:03:56 | `mcp-2026-11-29T02-03-56-942Z-qfmp1b` |
| screen_9 | `ibd_s3m_screen_9` / `d98e5b00-027b-4b8e-9413-59d49a7aeb64` | 44,991 | 0.7050 | 02:05:06 | `mcp-2026-11-29T02-05-06-185Z-fl7zb1` |
| screen_10 | `ibd_s3m_screen_10` / `12fb23bd-b465-4260-b4f2-17550c2cc71d` | 44,992 | 0.7050 | 02:05:07 | `mcp-2026-11-29T02-05-07-019Z-jd0exb` |
| screen_11 | `ibd_s3m_screen_11` / `a9dca5e4-8e4e-4ae4-a784-4397233f8a59` | 44,942 | 0.7045 | 02:05:07 | `mcp-2026-11-29T02-05-07-789Z-j7pmky` |
| screen_12 | `ibd_s3m_screen_12` / `759e82cb-e825-4da7-aafa-ddcfbffdb996` | 8,657 | 0.3780 | 02:02:09 | `mcp-2026-11-29T02-02-09-866Z-bwkryp` |

Quotes total: 0.3871 (shared) + 8.1302 (12 screen files) = 8.5173 credits.

Gates (shared run): donor-grouped AUROC inflamed vs healthy ITGA4+ macrophages = 0.7453 (pass); null identity median 1.0 (pass).

All 12 screen runs succeeded (02:14–02:36). Anchors match the shared job in every file (max |diff| 4.8e-7).

Scored with `macrophage score`: 15,129 genes in U, **8,922 tested, 148 passed** (z >= 2, ci_low > 0, identity >= 0.95); identity >= 0.95 in 100% of tested genes. Output `s3_macrophage.csv` (score = z).

Balance after: 18.0778 → **8.5166 credits used** for the macrophage context.

# External inputs for `s3_scgpt` (PLAN §4 S3b)

| File | What | Source | Downloaded | SHA-256 |
|---|---|---|---|---|
| `vocab.json` | scGPT whole-human vocabulary as served by Helical: gene symbol → token (60,694 genes + `<eoc>`, `<cls>`, `<pad>`). Current HGNC symbols (WARS1, CCN1) | https://helicalpackage.s3.eu-west-2.amazonaws.com/scgpt/scGPT_CP/vocab.json | 2026-11-29 | `ee2b2c90158eedb97c2318e49abaaed0a02c6fdf7e3f7ca6a821906413c4d2a4` |
| `hgnc_complete_set.txt` (git-ignored, 17 MB) | HGNC complete set: Ensembl gene ID → current approved symbol | https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt | 2026-11-29 | `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651` |

Read only through `src/s3_scgpt/vocab.py` (JSON and TSV, no code executed).
24,092 of the atlas's 33,538 genes are in the vocabulary after the HGNC update (24,081 used: 11 duplicated current symbols dropped).
Of the 168 Geneformer-passed genes, 164 are in it (not: AC005154.6, AC027644.4, ZNF720, ODF3B); all 150 null genes are.

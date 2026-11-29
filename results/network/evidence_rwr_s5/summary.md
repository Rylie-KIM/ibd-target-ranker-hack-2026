# Dae's evidence RWR + S5 genetics (separate experiment)

Code: `src/network/evidence_rwr_s5.py`. Dae's files in `results/network/` are not touched.

**Parameters (Dae's primary, unchanged):** STRING v12 experimental/database edges, score >= 0.7; top 5% weighted seeds; restart 0.5; 1,000 degree-matched null runs; 10 degree bins; RNG seed 20261129; tolerance 1e-10, max 200 iterations; ranked by null-corrected RWR z. Removed and demoted genes are excluded before the walk (as in `dataset_rwr.csv` on main).

**Change:** `ot_genetic_score` (Open Targets genetic association, max of IBD and Crohn's = S5 `score`; 0 when absent) added to `dataset_rwr_with_genetics.csv`; its positive percentile `weight_genetic` joins the equal-mean node weight.

| Variant | Node weight = equal mean of | Seeds in top 100 |
|---|---|---|
| `with_gf` | DE, S2, LR, Geneformer fibroblast, Geneformer macrophage, genetics | 100 |
| `no_gf` | DE, S2, LR, genetics | 100 |

## Evaluation (S6 held out of every input; same metrics as `results/eval/eval.md`)

| ranking | S6 hits@100 | S6 hits@300 | S6 groups@100 | S6 median rank | broad proxy hits@100 | interferon-response genes@100 | overlap DE baseline | overlap Submission 3 |
|---|---|---|---|---|---|---|---|---|
| Dae RWR + S5, with_gf | 11 | 20 | 9 | 996 | 52 | 16 | 12 | 29 |
| Dae RWR + S5, no_gf | 15 | 28 | 12 | 901 | 61 | 0 | 3 | 42 |
| Dae RWR as on main (no S5, with GF) | 9 | 14 | 8 | 1333 | 32 | 15 | 12 | 28 |
| Submission 3 (PLAN §6.1) | 16 | 32 | 14 | 738 | 46 | 0 | 9 | 100 |

## Top 20

- Dae RWR + S5, with_gf: NFKB1, GBP2, JAK2, NFKBIA, IL18R1, JAK3, IL6ST, BIRC3, GBP3, CD274, IL1R1, NFKBIZ, IL27, GBP1, IL1R2, CCRL2, RIPK2, TNFAIP3, NFIL3, ICAM1
- Dae RWR + S5, no_gf: IL1R2, IL1R1, IL1RAP, JAK2, ITGAL, NFKB1, ITGB8, CCL2, CXCR2, ITGA4, ALOX5AP, SYK, CCR5, WNT5A, CD274, IL2RG, IL1RN, IL18R1, CCR3, ALOX5
- Dae RWR as on main (no S5, with GF): NFKB1, GBP2, GBP1, NFKBIA, DTX3L, ISG15, IL1R1, GBP3, MX1, CEBPB, ICAM1, IL15, RIPK2, JAK3, CXCL10, IL6ST, MX2, PARP9, CD274, MYH9
- Submission 3 (PLAN §6.1): CXCR2, CD274, CXCL9, CXCL10, CXCL3, CXCR1, THBS1, JAK2, CXCL6, PLAU, HBEGF, MMP9, IL2RA, JAK3, LILRB3, CXCL2, CCL5, SYK, IL7R, CCL4L2

## Sensitivity (top-100 overlap with primary)

- with_gf: primary 100, restart_03 82, restart_07 80, seeds_025 77, seeds_10 80
- no_gf: primary 100, restart_03 82, restart_07 80, seeds_025 73, seeds_10 74

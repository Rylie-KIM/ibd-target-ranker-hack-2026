# S2 myeloid states (`s2_states`)

Command: `.venv/bin/python -m src.s2_states.run` (from the repo root)  
Run: 2026-11-28, 1 min. Input: `data/IBDverse_TI_atlas_300k_cells.h5ad` only.

Method and settings: PLAN §4 S2 and the docstrings in `src/s2_states/` (fixed before looking at where known targets rank).

## 1. Proportions

Denominator: all 6 macrophage + monocyte labels in the atlas (Macrophages CD163-lo, Macrophages CD163-hi, Macrophages ITGA4+, Macrophages CCL3/4+ CXCL9/10+, Monocytes S100A8/9+, Monocytes SOD2+). Donors with ≥ 20 myeloid cells: 314 of 343 (CD_inflamed 63, CD_uninflamed 47, Healthy 204).

| label                         | contrast                 |   n_arm |   n_healthy |   mean_share_arm |   mean_share_healthy |   effect_log2 |   p_ranksum |   expanding |
|:------------------------------|:-------------------------|--------:|------------:|-----------------:|---------------------:|--------------:|------------:|------------:|
| Macrophages CCL3/4+ CXCL9/10+ | CD_inflamed_vs_Healthy   |      63 |         204 |            0.031 |                0.008 |         1.832 |     3.2e-20 |           1 |
| Macrophages CCL3/4+ CXCL9/10+ | CD_uninflamed_vs_Healthy |      47 |         204 |            0.009 |                0.008 |         0.227 |     0.00017 |           0 |
| Monocytes S100A8/9+           | CD_inflamed_vs_Healthy   |      63 |         204 |            0.213 |                0.028 |         2.9   |     2.7e-13 |           1 |
| Monocytes S100A8/9+           | CD_uninflamed_vs_Healthy |      47 |         204 |            0.073 |                0.028 |         1.368 |     0.023   |           0 |
| Monocytes SOD2+               | CD_inflamed_vs_Healthy   |      63 |         204 |            0.026 |                0.004 |         2.438 |     2.1e-19 |           1 |
| Monocytes SOD2+               | CD_uninflamed_vs_Healthy |      47 |         204 |            0.01  |                0.004 |         1.162 |     0.0013  |           0 |

`expanding` comes from the inflamed-vs-healthy row only; uninflamed is reported for context. Test: Mann-Whitney U (= Wilcoxon rank-sum), two-sided, tie-corrected.

## 2. Markers (state vs resident CD163-hi + CD163-lo, paired)

Per donor: state sample and resident sample, each ≥ 10 cells; donors of any condition. Gene filter ≥ 5 counts in ≥ 10 samples. PyDESeq2, apeglm-shrunk LFC. Donor-level covariates (incl. chip_version) are absorbed by `individual_id`.

| short       | state                         |   paired_donors |   donors_Healthy |   donors_CD_uninflamed |   donors_CD_inflamed |   donors_chip_b | design                  |   design_rank |   design_cols | status   |   genes_tested |   padj_lt_0.05 |   up_markers |   median_lfc_shrunk |   seconds |
|:------------|:------------------------------|----------------:|-----------------:|-----------------------:|---------------------:|----------------:|:------------------------|--------------:|--------------:|:---------|---------------:|---------------:|-------------:|--------------------:|----------:|
| mono_S100A8 | Monocytes S100A8/9+           |              65 |                9 |                     13 |                   43 |              13 | ~ individual_id + group |            66 |            66 | ok       |          13320 |          11569 |          976 |               -3.04 |        25 |
| mono_SOD2   | Monocytes SOD2+               |              28 |                4 |                      5 |                   19 |               4 | ~ individual_id + group |            29 |            29 | ok       |          11215 |          10215 |          553 |               -3.66 |         9 |
| macro_CXCL9 | Macrophages CCL3/4+ CXCL9/10+ |              37 |                6 |                      5 |                   26 |               7 | ~ individual_id + group |            38 |            38 | ok       |          12911 |           8570 |         2287 |               -0.43 |        12 |

`median_lfc_shrunk` far below 0 means most genes look lower in the state than in resident macrophages: the state libraries have far fewer genes per cell (CD163-hi cells dominate the resident pool). It moves the `lfc > 0` cut, not the order within a state.

Lineage check: share of cells with ≥ 1 UMI (monocyte/macrophage genes vs neutrophil genes CSF3R, FCGR3B, CXCR2):

| label                         |   n_cells |   CD14 |   FCN1 |   CSF1R |   CD68 |   C1QA |   CSF3R |   FCGR3B |   CXCR2 |
|:------------------------------|----------:|-------:|-------:|--------:|-------:|-------:|--------:|---------:|--------:|
| Monocytes S100A8/9+           |     12496 |   0.14 |   0.05 |    0    |   0.01 |   0.01 |    0.84 |     0.77 |    0.53 |
| Monocytes SOD2+               |      2421 |   0.14 |   0.02 |    0    |   0.01 |   0.01 |    0.75 |     0.61 |    0.28 |
| Macrophages CCL3/4+ CXCL9/10+ |      2373 |   0.53 |   0.6  |    0.37 |   0.6  |   0.11 |    0.56 |     0.04 |    0.02 |
| Macrophages CD163-hi          |     11336 |   0.66 |   0.01 |    0.91 |   0.76 |   0.92 |    0.57 |     0.01 |    0.02 |
| Macrophages CD163-lo          |     20343 |   0.4  |   0    |    0.43 |   0.6  |   0.97 |    0.04 |     0    |    0    |

## 3. Main file

`s2_states.csv`: 2733 genes with a score (up-markers with padj < 0.05 of an expanding state; best state kept), 50 seeds. **Provisional seeds:** `results/universe/universe.csv` did not exist at run time, so seeds = top 50 of all scored genes (lncRNAs included); rerun this stage once U is built. Best state: Macrophages CCL3/4+ CXCL9/10+ 1802, Monocytes S100A8/9+ 750, Monocytes SOD2+ 181. Genes not in the file have `s2_score` 0.

Top 20:

|   rank | symbol     |   score | context             |   marker_lfc_shrunk |   marker_padj |
|-------:|:-----------|--------:|:--------------------|--------------------:|--------------:|
|      1 | CXCR1      |  42.438 | Monocytes S100A8/9+ |               14.63 |      1e-136   |
|      2 | AC073172.1 |  31.147 | Monocytes S100A8/9+ |               10.74 |      4.1e-08  |
|      3 | KCNJ15     |  30.229 | Monocytes S100A8/9+ |               10.42 |      3.6e-245 |
|      4 | AC022498.1 |  30.099 | Monocytes S100A8/9+ |               10.38 |      8.8e-05  |
|      5 | S100A8     |  29.702 | Monocytes S100A8/9+ |               10.24 |      1.1e-268 |
|      6 | ADGRG3     |  29.464 | Monocytes S100A8/9+ |               10.16 |      4e-210   |
|      7 | PROK2      |  29.189 | Monocytes S100A8/9+ |               10.06 |      4.5e-234 |
|      8 | AL139042.1 |  28.724 | Monocytes S100A8/9+ |                9.9  |      5.2e-09  |
|      9 | CMTM2      |  28.239 | Monocytes S100A8/9+ |                9.74 |      3.8e-197 |
|     10 | FCGR3B     |  28.217 | Monocytes S100A8/9+ |                9.73 |      0        |
|     11 | AQP9       |  28.087 | Monocytes S100A8/9+ |                9.68 |      3.7e-233 |
|     12 | NFE4       |  28.041 | Monocytes S100A8/9+ |                9.67 |      2.6e-11  |
|     13 | NFE2       |  27.919 | Monocytes S100A8/9+ |                9.63 |      4e-107   |
|     14 | S100A12    |  27.753 | Monocytes S100A8/9+ |                9.57 |      3.6e-190 |
|     15 | LUCAT1     |  27.339 | Monocytes S100A8/9+ |                9.43 |      1.5e-221 |
|     16 | ALPL       |  27.037 | Monocytes S100A8/9+ |                9.32 |      1.2e-173 |
|     17 | VNN3       |  26.82  | Monocytes S100A8/9+ |                9.25 |      1.9e-124 |
|     18 | KRT23      |  26.728 | Monocytes S100A8/9+ |                9.22 |      9.4e-54  |
|     19 | CNTNAP3    |  26.648 | Monocytes S100A8/9+ |                9.19 |      2.8e-64  |
|     20 | MCEMP1     |  26.648 | Monocytes S100A8/9+ |                9.19 |      2.2e-20  |

## Sanity check (pre-specified): markers of S100A8/9+ monocytes

| symbol   |   tested |   lfc_shrunk |     padj |   up_marker |
|:---------|---------:|-------------:|---------:|------------:|
| IL1B     |        1 |         2.36 | 1.5e-29  |           1 |
| OSM      |        1 |         5.66 | 5.2e-43  |           1 |
| TREM1    |        1 |         7.22 | 1.1e-177 |           1 |

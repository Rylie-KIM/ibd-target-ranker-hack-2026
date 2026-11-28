# results/s4_signalling

Written by `python -m src.s4_signalling.run` on 2026-11-28 19:05 (29s).

Settings: MIN_CELLS=5, MIN_DONORS=10, MIN_DETECT=0.05, SEED_FDR=0.1, N_SEEDS=100; arms ('Healthy', 'CD_inflamed'); all cohorts.

- Pair list: 3,058 pairs, 1,326 genes found in the atlas
- Cell-type pairs: 749; skipped for < 10 donors per arm: 266; tested: 483
- Tests (pair x sender x receiver after the expression filter): 79,389; BH < 0.1: 38,873
- Genes scored: 808; seeds: 100

Files: `s4_signalling.csv` (main file), `pair_tests_sig.csv` (tests with BH < 0.1), `donor_cell_counts.csv`, `key_gene_detection.csv`. All tests: `data/cache/s4_pair_tests.csv.gz` (git-ignored).

Top 15 genes:

```
symbol     score direction                                                                       context
 CXCL9 25.287290        up            CXCL9->DPP4 | Macrophages CD163-hi -> T cells CD8+ TRGC2+ | ligand
  DPP4 25.287290        up          CXCL9->DPP4 | Macrophages CD163-hi -> T cells CD8+ TRGC2+ | receptor
CXCL10 24.375546        up    CXCL10->CXCR3 | Macrophages CD163-lo -> Plasma B cell XBP1/CD38++ | ligand
 CXCR3 24.375546        up  CXCL10->CXCR3 | Macrophages CD163-lo -> Plasma B cell XBP1/CD38++ | receptor
 WNT5A 23.633609        up                 WNT5A->ROR1 | Fibroblasts -> Goblet cells top villus | ligand
  ROR1 23.633609        up               WNT5A->ROR1 | Fibroblasts -> Goblet cells top villus | receptor
  SAA1 23.430586        up               SAA1->FPR2 | Stem cells MKI67+ -> Macrophages CD163-hi | ligand
  FPR2 23.430586        up             SAA1->FPR2 | Stem cells MKI67+ -> Macrophages CD163-hi | receptor
  ROR2 22.245504        up     WNT5A->ROR2 | Macrophages ITGA4+ -> Goblet cells bottom villus | receptor
 ICAM1 22.198224        up   ICAM1->ITGAM_ITGB2 | Macrophages CD163-lo -> B cells memory FCRL2+ | ligand
 ITGAM 22.198224        up ICAM1->ITGAM_ITGB2 | Macrophages CD163-lo -> B cells memory FCRL2+ | receptor
 ITGB2 22.198224        up ICAM1->ITGAM_ITGB2 | Macrophages CD163-lo -> B cells memory FCRL2+ | receptor
IL1RAP 22.121636        up    IL1B->IL1R1_IL1RAP | Macrophages CD163-lo -> T cells CD4+ PASK+ | receptor
  IL1B 22.121636        up      IL1B->IL1R1_IL1RAP | Macrophages CD163-lo -> T cells CD4+ PASK+ | ligand
 IL1R1 22.121636        up    IL1B->IL1R1_IL1RAP | Macrophages CD163-lo -> T cells CD4+ PASK+ | receptor
```

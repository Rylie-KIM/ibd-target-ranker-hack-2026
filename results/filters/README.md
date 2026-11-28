# results/filters

Written by `python -m src.filters.run` on 2026-11-28 19:45.

- Atlas genes: 33,538; HGNC match by Ensembl 25,707, by symbol 85, by previous symbol 100, none 7,646
- **Remove: 14,531 genes; demote: 2,348 genes**
- Protein-coding atlas genes left after removal: 19,007
- Essential-gene exemption source: Open Targets genetic association (S5 not built yet), percentile over non-removed protein-coding atlas genes (U not built yet); exempted: INTS11, SRSF11, DR1, SEC22B, PRPF3, MCL1, ENSA, SHC1, CDC73, RGPD4, ARPC2, CTNNB1, ELP6, RFT1, NCBP2, CCNH, WDR36, HDAC3, BAK1, SNRPC, REV3L, COX19, MRM2, ACTB, JAZF1, CUL1, XRCC2, TSPYL5, C8orf33, IPPK, NCBP1, ALG2, SEC61B, SNAPC4, SEC16A, MYRF, TMEM258, THAP12, RBM17, CUL2, KIF11, RAP1B, PTPN11, SFSWAP, HMGB1, MRPS31, IRS2, TFDP1, SRP54, PSMA6, MAX, TEDC1, RPAP1, ICE2, SGF29, TUFM, DHODH, HSBP1, CBX1, NDC80, PSMG2, SEH1L, RTEL1, ARFRP1, ELL, ERCC2, UBE2L3, ZMAT5, GART

Rule counts (a gene can match several rules):

```
action  rule               
demote  cell_cycle                94
        dissociation_stress      134
        essential               2116
        histone                   95
        housekeeping               7
remove  haemoglobin               10
        harmful                    2
        ig_tcr                   642
        mito_encoded              13
        non_coding             14416
        ribosomal                 89
        sex_marker                 3
```

Clinical positives (S6) hit by a filter: IL6 (demote: dissociation_stress), PDE4B (demote: dissociation_stress), RIPK1 (demote: dissociation_stress)

Key IBD genes hit by a filter: IL6 (demote: dissociation_stress)

# results/filters

Written by `python -m src.filters.run` on 2026-11-28 19:32.

- Atlas genes: 33,538; HGNC match by Ensembl 25,707, by symbol 85, by previous symbol 100, none 7,646
- **Remove: 14,531 genes; demote: 912 genes**
- Protein-coding atlas genes left after removal: 19,007
- Essential-gene exemption source: Open Targets genetic association (S5 not built yet), percentile over non-removed protein-coding atlas genes (U not built yet); exempted: CDC73, NCBP2, CCNH, HDAC3, ACTB, NCBP1, ALG2, SNAPC4, TMEM258, RBM17, KIF11, PSMA6, TUFM, DHODH, NDC80, SEH1L, ELL, ERCC2, UBE2L3, ZMAT5, GART

Rule counts (a gene can match several rules):

```
action  rule               
demote  cell_cycle                94
        dissociation_stress      134
        essential                616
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

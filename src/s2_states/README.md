# S2 myeloid states: review notes

Owner: Dae; reviewed and approved by Seoyeon (28 Nov). Method: PLAN §4 S2 and the docstrings in this folder. The run summary in `results/s2_states/README.md` is rewritten on every run, so decisions are kept here.

## Changes in the review

1. **Seeds from U.** The first run had no `results/universe/universe.csv`, so 16 of the 50 seeds were outside U (mostly lncRNAs). Rerun with U present: all 50 seeds are in U and none is removed by the filters. The replacements are neutrophil and inflammation genes, e.g. ACOD1, CEACAM3, FCAR, SLC11A1, IL18RAP.
2. **Ambient rule (option b).** State cells carry little RNA (median marker log2FC about −3 against resident macrophages), so RNA from other lineages is a larger share of their libraries. A gene gets no score from a state if:
   - it is one of the 66 genes flagged `ambient` in `results/de/de_summary.csv`, or
   - its CPM in any non-myeloid lineage (`results/de/lineage_cpm.csv`) is ≥ 20× its CPM in that state.

   This excludes 7,977 (gene, state) pairs, listed in `results/s2_states/ambient_excluded.csv`. 20 scored genes drop out, e.g. IGFBP7 (246× higher in mesenchymal cells), BANK1, MYH11, BMP6, CASZ1, EBF1 and BACH2. No classic myeloid gene is excluded, and the sanity genes IL1B, OSM and TREM1 still pass. The support set (top 5% of U) is unchanged in size (757), with 752 genes in common.
3. **Rerun drift.** Marker log2FCs moved by at most 0.03 (PyDESeq2 rerun); the up-marker lists are identical.

## Decisions

| Point | Decision |
|---|---|
| **PDE4D** excluded from the CXCL9/10⁺ state (21× higher in secretory epithelium) although PDE4 is an IBD trial family | **Keep the rule.** Its S2 score was low (1.2); exceptions by hand would weaken the rule |
| **Unusual seeds**: CACNA1E, CFAP58, KIAA0319, LIN7A (neuronal or cilia genes) | **Kept and noted.** They are low in every lineage, so the lineage rule cannot judge them; they are probably noise from low-RNA state cells. 4 of 50 seeds |
| **Myeloid-to-myeloid ambient RNA**, e.g. S100A8/A9 from the expanding inflammatory cells into macrophages (S100A9 is S1 rank 3, in CD163-hi macrophages) | **Open issue, stated in the rationale.** The 20× rule compares only with non-myeloid lineages; leakage within the myeloid lineage cannot be told from real expression without raw droplet data |
| **Cell identity**: "Monocytes S100A8/9⁺" and "SOD2⁺" carry a neutrophil profile (CSF3R 84%, FCGR3B 77%, CXCR2 53%; CSF1R 0%) | The atlas labels are kept in code and files; the rationale calls them **S100A8/9⁺ inflammatory cells with a neutrophil profile** |

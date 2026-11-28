# Rationale: Submission 1 (draft)

> **Draft, 28 Nov 2026, Seoyeon.** Template PLAN §11. Items marked **[TBD: …]** are filled in once those stages are on main. Target length: about half a page.

**Data.**
- We used the IBDverse terminal-ileum atlas: 343 donors (232 healthy, 47 Crohn's uninflamed, 64 Crohn's inflamed), one biopsy each, split into a Discovery and a Replication cohort.
- **The donor, not the cell, is the unit of analysis.**
  - Differential expression is pseudobulk per donor and cell type, inflamed vs healthy, adjusted for sex, age, 10x chip and genes detected per cell. It covers fibroblasts and three macrophage subtypes (CD163-lo, CD163-hi, ITGA4⁺). 29 fibroblast and 539 macrophage genes replicate in both cohorts.
  - Three inflammatory myeloid states barely exist in healthy tissue, so we scored their expansion and markers (against resident macrophages of the same donors) instead of within-type DE. Their share of myeloid cells rises with inflammation: S100A8/9⁺ cells 2.8% → 21.3%, SOD2⁺ cells 0.4% → 2.6%, CXCL9/10⁺ macrophages 0.8% → 3.1%. The atlas labels the first two as monocytes, but they carry a neutrophil profile (CSF3R, FCGR3B, CXCR2; almost no CSF1R), so we call them S100A8/9⁺ inflammatory cells.
  - Cell–cell signalling: 3,058 curated ligand–receptor pairs between all 57 cell types and the focus cells, compared across donors.
  - IBD genetics from Open Targets (genetic evidence only, never its drug-based scores).

**Ranking.**
- Each line of evidence is spread over the STRING protein network: experimental and database edges only, random walk with restart, z-scored against random seed sets matched on connectivity so that hub genes are not rewarded. **[TBD: network status, hub-bias Spearman ρ]**
- Genes are ranked by **how many independent lines of evidence agree**, with no hand-set weights. Ties are broken by rank fusion.
- Up to 40 clinically proven targets are placed first and named as such.
- No mechanism may exceed 25 of the 100 genes. **[TBD: number of mechanisms covered]**
- Clinical targets were held out of every input, so our own test can fail. **[TBD: held-out test, top-100 recovery against DE-only and connectivity-only rankings]**

**Model.**
- Geneformer (`gf-12L-38M-i4096`, Helical) in silico deletion in inflamed fibroblasts. The score is the shift toward healthy fibroblasts, compared with null genes matched on expression and DE size. We report it as a *Geneformer-predicted shift toward a healthy-like state*, not a simulated treatment.
- **[TBD: AUROC gate, genes passed, how many top-100 genes change without it; or "dropped as a source because …"]**

**Genes avoided.**
- **Removed:**
  - Non-protein-coding genes (HGNC), immunoglobulin and T cell receptor segments, cytoplasmic ribosomal proteins, mitochondrially encoded genes, haemoglobin and technical sex markers: 14,531 genes in total.
  - **IL17A and IL17RA**, because blocking them worsened Crohn's disease.
- **Demoted** (one line of evidence fewer):
  - Dissociation-stress genes (van den Brink 2017), cell-cycle genes, histones and housekeeping genes.
  - DepMap common-essential genes, unless genetics or an approved/trialled drug supports them.
- Genes that look like contamination of the focus-cell DE were dropped from DE evidence only, not from the ranking. Targets are scored regardless of cell type, so genes such as CD3D, CD6 and CDH1 remain eligible.
- Symptom-only drug targets are not counted as positives. Failed-trial targets are kept but ranked lower.

**Example: OSMR.**
- OSMR rises in inflamed fibroblasts in both cohorts.
- Its ligand OSM is a strong marker of the expanding S100A8/9⁺ inflammatory cells (neutrophil profile). This myeloid-to-fibroblast loop has been linked to anti-TNF non-response.
- **[TBD: OSMR's Geneformer result and final rank]**
- We note that vixarelimab (anti-OSMRβ) stopped for futility in ulcerative colitis, so OSMR is kept as a failed-trial target rather than a proven one.

**Limits stated honestly.**
- The biopsies contain no enteric neurons, so neuron–immune signals cannot be tested. We removed glutamate, GABA and synapse pairs, which otherwise produced spurious hits.
- Small-molecule signals (e.g. PGE2→EP4/PTGER4) are inferred from the expression of the enzymes that make them.
- Ambient RNA: genes ≥ 20× higher in another lineage than in the cells where they were measured were not used as evidence from those cells (S1, S2, S4). Leakage between myeloid states, e.g. S100A8/9 RNA from the expanding inflammatory cells into macrophages, cannot be separated from real expression without raw droplet data.
- The IL-23 axis is barely captured in this atlas (IL12B is in ≤ 1.2% of cells of any type). IL23A/IL12B enter through the clinical evidence and IL23R through genetics, not through expression.

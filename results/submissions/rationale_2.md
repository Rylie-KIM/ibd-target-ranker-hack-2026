# Rationale: Submission 2

**Data.** IBDverse terminal-ileum atlas: 343 donors (232 healthy, 47 Crohn's uninflamed, 64 Crohn's inflamed), split into Discovery and Replication cohorts. The donor, not the cell, is the unit of analysis. Four independent lines of evidence:
1. **Differential expression:** pseudobulk per donor in fibroblasts and three macrophage subtypes, inflamed vs healthy, adjusted for sex, age, 10x chip and genes per cell.
2. **Inflammatory myeloid states:** S100A8/9⁺ cells (2.8% → 21.3% of myeloid cells), SOD2⁺ cells and CXCL9/10⁺ macrophages expand with inflammation. We scored their expansion and their markers.
3. **Cell–cell signalling:** 3,058 curated ligand–receptor pairs between all 57 cell types and the focus cells, compared across donors.
4. **IBD genetics:** Open Targets genetic association only, never its drug-based scores.

**Ranking.** Each source gives a percentile over 15,129 candidate genes, and a source supports a gene if the gene is in its top 5%. Genes are ranked by **how many sources agree** (no hand-set weights), with ties broken by reciprocal rank fusion. **No known targets were injected:** our 91 clinical targets were held out of every input and used only to test the list. The list recovers **15 of them in the top 100, from 14 different mechanisms** (median rank 1,610). The DE baseline recovers 4 (median 7,072) and a connectivity-only ranking recovers 1. Our top 100 shares only 9 genes with the DE baseline. Hub bias is negligible (Spearman ρ with STRING degree = 0.11). Every source matters: leaving one out changes 36–46 of the top 100.

**Foundation models: a controlled experiment, used to read the list, not to rank it.** On Helical we ran a **Geneformer** (`gf-12L-38M-i4096`) in silico deletion of every testable gene: 8,949 genes in inflamed fibroblasts and 8,922 in ITGA4⁺ macrophages. A gene scores if deleting it shifts the cell embedding toward the healthy state, compared with null genes matched on expression and DE size. The model separated inflamed from healthy cells (donor-grouped AUROC 0.71), and 98–100% of edited cells kept their identity. We fixed three checks before seeing results:
- an independent second model (**scGPT**) re-tests every Geneformer hit;
- the disease axis is rebuilt from all cells;
- hits must beat the null genes.

They did not: Geneformer hits were at chance in both cell types (2.6% vs 3.3% for nulls in fibroblasts, 1.6% vs 4.7% in macrophages; p = 1.0), and scGPT confirmed 6 of 164 (3.7%, nulls 4.0%). **As decided in advance, the knockout scores are annotation only and do not move any gene.** Adding them back as a source would have changed 2–35 genes, with at most one more held-out target recovered and a worse median rank.

**Genes avoided.**
- **Removed (14,531):** non-coding genes, Ig/TCR segments, ribosomal and mitochondrial genes, haemoglobin and sex markers; also IL17A and IL17RA, because blocking them worsened Crohn's disease.
- **Demoted (2,357; one source fewer):** dissociation-stress, cell-cycle, histone and housekeeping genes, and DepMap common essentials unless genetics supports them.
- Likely contamination (ambient RNA) is dropped from focus-cell evidence only.

**Example target: CCL2 (rank 3), not an approved IBD drug target.**
- **All four sources support CCL2.** It is up in inflamed fibroblasts (shrunk log2FC 1.55, padj 1.3 × 10⁻⁵; same direction in both cohorts). It marks expanding CXCL9/10⁺ macrophages. CCL2→CCR2 signalling rises in inflamed tissue (padj 4 × 10⁻¹¹, 63 vs 184 donors). It carries IBD genetic support in the top 0.5% of genes.
- **It is the only top-100 gene supported by all three model read-outs:** the Geneformer deletion (z = 3.6), the scGPT re-test, and the rebuilt axis (z = 4.2).
- **Story:** inflamed fibroblasts secrete CCL2, which recruits CCR2⁺ monocytes that become inflammatory macrophages. This sustains the fibroblast–macrophage loop. **Intervention:** inhibit, with an antibody against CCL2 or a CCR2 antagonist.
- **Risks:** blocking CCL2 directly has not yet succeeded in the clinic, so blocking its receptor CCR2 may be more tractable. Other chemokines (CCL7, CCL8) may also bind CCR2 and blunt the effect.

**Limits.** The biopsies contain no enteric neurons. Small-molecule signals are inferred from the enzymes that make them. The IL-23 axis is barely expressed in this atlas, so IL23R enters only through genetics.

# Rationale: Submission 3

**Data use.** IBDverse terminal ileum: 343 donors in two cohorts, analysed at donor level and focused on the fibroblast–macrophage axis. We used four lines of evidence: (1) pseudobulk DE, inflamed vs healthy, in fibroblasts and three macrophage subtypes; (2) expansion and markers of inflammatory myeloid states; (3) 3,058 ligand–receptor pairs into the focus cells; (4) Open Targets genetic association only.

**Ranking logic.** Each line of evidence is spread over the STRING protein network, one random walk per source, z-scored against connectivity-matched seeds. This lets receptors, kinases and genes outside the focus cells count. A source supports a gene if the gene is in its top 5% by direct or network score. Genes are ranked by how many sources agree, with no hand-set weights; 72 of the top 100 have all four. **No known targets were used as input.** Of 91 held-out clinical targets, 16 are in our top 100 and 32 in the top 300, against 4 and 10 for the DE baseline. Our top 100 overlaps the DE baseline by only 9 genes. Hub bias stays low (ρ with degree 0.39).

**Biology covered.** The top 100 spans 14 known target mechanisms, including IL-1/inflammasome (IL1B, CASP1), JAK–STAT and OSM–OSMR (JAK2, OSM, OSMR), leukocyte trafficking (CXCR2, CCR5, ITGA4, ICAM1), T cell co-stimulation (CD28, CTLA4), NF-κB, and tissue remodelling (MMP9, PDGFRA).

**Model use, and why the models do not rank.** Through Helical's MCP, a Geneformer in silico deletion screen tested about 9,000 genes each in inflamed fibroblasts and ITGA4⁺ macrophages, scored against expression-matched null genes. We fixed the checks in advance: an scGPT re-test, an axis rebuilt from all cells, and hits beating nulls. Hits were at chance (p = 1.0). On the 92 held-out clinical targets, Geneformer tracked clinical stage only weakly (ρ 0.27), scGPT not at all (ρ 0.01), and the two models disagreed (ρ ≤ 0.19). We see three reasons:
- **The read-out does not match how IBD drugs act.** A single-cell deletion measures a cell's own state. Most drugs block cell trafficking (vedolizumab), neutralise secreted cytokines acting on other cells (anti-TNF, anti-IL-23), or act in cell types where the target is not expressed (35 of 92).
- **One deleted gene barely changes the input.**
- **The disease axis rewards removing inflammation markers, not drivers.**

So the models annotate the list and support the example target, but do not reorder it.

**Genes avoided.** We removed non-coding, Ig/TCR, ribosomal, mitochondrial, haemoglobin and sex-marker genes, plus IL17A/IL17RA, whose blockade worsened Crohn's. We demoted stress, cell-cycle, housekeeping and essential genes.

**Example target: CCL2 (rank 22), not an approved IBD drug target.** All four sources support it: it is up in inflamed fibroblasts (padj 1.3 × 10⁻⁵), marks expanding CXCL9/10⁺ macrophages, shows increased CCL2→CCR2 signalling, and has genetic support. It is the only top-100 gene confirmed by Geneformer, scGPT and the rebuilt axis. Fibroblast CCL2 recruits CCR2⁺ monocytes that become inflammatory macrophages, sustaining the loop. Inhibit it, most tractably through CCR2, since direct CCL2 blockade has not yet succeeded clinically.

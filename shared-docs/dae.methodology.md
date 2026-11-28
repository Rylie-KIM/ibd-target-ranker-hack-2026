# IBD target ranking methodology

Aim: produce 100 ranked IBD target genes using single-cell evidence, Geneformer and the STRING protein network. Focus on fibroblasts and macrophages, while retaining relevant signals from other cell types.

Ranking decision: use a PATH-style classifier only if known drug targets support reliable testing. Otherwise use random walk with restart (RWR). Geneformer is the only foundation model in this plan. It runs after the ranking, on every gene in the top 300, and may only make small, bounded moves (step 7). The team's working plan is PLAN.md; this document gives the method and its reasons.

## 1 Prepare the atlas and gene identifiers

Map all sources to unique Ensembl gene IDs, retaining gene symbols. Check donor, condition, cohort and cell-type labels. Compare inflamed Crohn's samples with healthy samples, using uninflamed samples as a secondary comparison. Analyse discovery and replication cohorts separately. Donors, not individual cells, are independent samples.

## 2 Build one feature table

Use one row per gene and separate columns for each cell type. Preserve raw measurements and missing-value flags. Genetic evidence is available independently of known drug status.

| Evidence | Analysis and recorded features |
| --- | --- |
| Expression | Mean expression and fraction of cells expressing each gene in each condition. |
| Differential expression | Sum counts per donor and cell type. Use PyDESeq2 with available age, sex and batch covariates. Record log2 fold change, adjusted P value and replication. |
| Inflammatory states | Compare state proportions between donors. Record expansion and marker enrichment against resident myeloid cells. Avoid within-state DE when healthy donors are too few. |
| Cell signalling | Use a ligand–receptor resource to compare potential signalling between donors, including other cell types. Record the disease change and ligand or receptor role. |
| IBD genetics | Use Open Targets genetic-association evidence and GWAS gene mapping. Record support and provenance, without using the combined Open Targets score. |
| Geneformer | Record deletion-induced shift towards healthy, donor consistency, matched-control score, tested status and pass flag for genes in the ranked shortlist. Not a ranking input. |
| STRING network | Record degree, distance to disease gene sets, fraction of disease-linked neighbours and separate raw and degree-corrected RWR scores. |
| Review fields | Keep druggability, essentiality, intervention direction and known drug status as separately identified annotations. |

## 3 Generate Geneformer evidence

Use `gf-12L-38M-i4096`. Geneformer runs after steps 5–6 have produced a ranking. Pilot 20 genes, then screen every gene in the top 300 of that ranking (or the largest of 200, 150 or 100 that the credit quote covers, chosen before any result is seen). Testing the whole shortlist, rather than a hand-picked subset, means no gene is helped or hurt by whether it happened to be tested. Sample cells evenly across donors. Virtually delete each gene from inflamed-cell inputs and compare the resulting embedding with the unedited cell along the disease-to-healthy direction.

Use healthy references of the same cell type, random expression-matched deletions and a PCA comparison. Require effects to repeat across donors without losing cell identity. Disease-only states need a justified alternative reference and remain exploratory. These are model responses, not proven therapeutic effects. Untested genes are not assigned zero effects. A gene passes if its deletion beats expression- and DE-matched null genes and repeats across donors.

## 4 Construct the STRING network

Download the human STRING association network, map proteins to gene IDs and retain confidence-weighted edges at ≥0.7, checking ≥0.4 as a sensitivity analysis. These associations are not all physical binding. Keep non-DE genes in the network and flag unmapped genes rather than interpreting missing connections as negative evidence.

## 5 Rank without enough known targets

Run RWR separately from four seed sets: replicated DE genes, expanding-state markers, altered signalling genes and genetically supported genes. Seeds are the starting genes from which evidence spreads through STRING. Define selection rules before viewing validation targets, give seeds equal starting weight within each set, and use restart probability 0.5, checking 0.3 and 0.7.

Raw RWR scores favour highly connected hub genes, which receive probability from almost any seed set. For each seed set, rerun RWR from 1,000 random seed sets of the same size, matched to the real seeds by STRING degree bin, and score each gene as a z-score against its own null distribution. Rank on these degree-corrected scores, not on raw stationary probabilities. Report the rank correlation between final score and degree; a strong positive correlation means hub bias remains.

Convert each degree-corrected RWR output to a percentile over the same mapped genes and average the four percentiles to obtain the initial ranking. This is an explicit equal-source assumption, not a learned biological truth. Check whether the top 100 survives removing each source and changing settings. Geneformer is not a source here: it covers only the shortlist, so using it as a seed set or feature would reward genes for having been tested.

## 6 Use a learned ranker only if supported

Count unique, credible IBD drug-target genes and distinct mechanisms first. If sufficient for stable held-out testing, train regularised logistic regression on the feature table, with known targets as positives and repeated samples of unlabelled genes as background. Scale and impute using training data only. Do not include Geneformer: it covers only the shortlist, so it would leak which genes were tested. Do not include drug status as an input.

Keep related mechanisms together when splitting targets. Rebuild label-derived network features within each split. Rank by averaged out-of-fold model scores and use this PATH-style route only if it reliably improves target recovery over RWR and DE. These scores are not probabilities of clinical success.

## 7 Check and deliver the top 100

Compare DE alone, RWR and any learned model using withheld-target recovery in the top 100 and ordering of recovered targets. Keep evaluation evidence separate from input evidence. If no independent targets exist, report only cohort agreement, donor-bootstrap stability and sensitivity checks, without claiming predictive accuracy.

Then refine with Geneformer, using a rule fixed in advance. If the model cannot separate inflamed from healthy cells (donor-grouped AUROC below 0.65), nothing changes. Otherwise ranks 1–50 never move; within ranks 51–300 a passing gene may move up at most 50 places, so it can overtake only nearby failing or untested genes, and no gene from outside the shortlist can enter. Report the top 100 before and after, naming the genes that entered and left.

Remove technical artefacts using curated lists. Review essentiality, druggability, inhibition versus activation and intervention-specific failures. Do not require overexpression or force pathway quotas. Export 100 unique genes as `rank,gene`, alongside the feature table, exclusions and a half-page rationale.

## References

- PATH — https://doi.org/10.1038/s42004-026-02049-9
- RWR — https://doi.org/10.1016/j.ajhg.2008.02.013
- STRING scores — https://string-db.org/help/scores/
- Geneformer in-silico perturber — https://geneformer.readthedocs.io/en/latest/geneformer.in_silico_perturber.html

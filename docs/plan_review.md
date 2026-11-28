# IBD Target Ranker Methodology and Evaluation

Updated 28 November 2026 to explain the decisions in [PLAN.md](../PLAN.md). This replaces the earlier review of plan v2. It is a supporting explanation, not an alternative implementation plan. Exact defaults, thresholds, priorities and owners belong in PLAN.md.

## What the project can establish

The output is a ranked list of candidate genes for follow-up. It combines evidence about disease-associated expression, cell populations, possible signalling and genetics. These signals can prioritise hypotheses; they do not establish that blocking a gene will treat disease.

The atlas contains terminal-ileum samples from people with Crohn's disease and healthy controls. It contains no ulcerative-colitis patients. An IBD-wide clinical reference set is therefore a broader evaluation proxy than the biological population directly observed here. Report Crohn's-specific results separately when the reference provenance supports that distinction.

## Cells, genes and independent samples

A cell is one row of the count matrix, a gene is one column, and a count represents captured RNA molecules. Zero counts can reflect limited capture; RNA abundance is not a direct measurement of protein activity. The matrix and sampling details are in the [data-pack guide](data_pack.md).

Cells from one donor share biological and technical influences. Splitting cells randomly between training and test sets can let a method recognise donors rather than generalise to new people. Aggregate or resample by donor, and keep the atlas's Discovery and Replication donor sets separate.

The public metadata also limits inference. Treatment and smoking covariates are unavailable. Age, sequencing depth and chip version can correlate with condition. Discovery has no healthy chip-b donors, and the observed common chip is chip-g. The plan therefore starts with chip-g analyses and uses broader covariate-adjusted analyses as sensitivity checks. A full-rank regression matrix is necessary but does not establish adequate covariate overlap or eliminate unrecorded treatment effects.

## Why the five signals are complementary

### S1 — Donor-level differential expression

Pseudobulk sums unnormalised counts from cells of the same donor and context. It turns many correlated cell observations into a donor-level count profile suitable for a count model. Summing log-normalised values would produce a different quantity and is not the planned input to PyDESeq2.

Compare inflamed CD with healthy donors, retaining other contrasts as secondary evidence. Use both effect size and statistical support: a tiny change can have a very small p-value, and a large uncertain change should not automatically dominate. The sign of the change remains visible, but association strength alone does not tell us whether inhibition or activation is appropriate.

The plan starts with fibroblasts and the better-supported macrophage labels. It tests donor/cell thresholds and all-chip sensitivity. A pooled macrophage result may reflect subtype proportions as well as within-type changes, so it cannot replace subtype analyses without qualification.

The [authors' code review](reviews/2026-11-28-atlas-source-review.md) adds a reproducible method reference. The plan includes a separate author-informed depth-covariate/filter sensitivity, while distinguishing PyDESeq2 adaptation, exact upstream reproduction, published full-cohort DE and the organiser's still-unconfirmed baseline. Upstream severity and healthy-only models answer different questions. Its QC/training gene list is not a therapeutic blacklist.

The first complete DE ranking is the delivery safety net. The fallback method, if the count-model setup fails, must be labelled as a simpler unadjusted donor-level analysis rather than presented as the intended covariate-adjusted model.

### S2 — Expansion of inflammatory cell populations

Some inflammatory monocyte and macrophage states are rare in healthy samples. An ordinary within-state healthy-versus-inflamed DE analysis can be underpowered or non-identifiable even when the full atlas is large.

For each donor, estimate a subtype's share of the fully retained macrophage-plus-monocyte population. Include zero-subtype donors when their denominator is nonzero. Combine expansion with marker enrichment, while retaining the fact that a marker can identify a state without driving it.

The other labels were deliberately capped and balanced during subsampling. Their retained counts cannot establish natural tissue-wide abundance. Nor does a comparison of inflammatory monocytes with healthy resident macrophages show a within-lineage transition to health.

### S3 — Foundation-model input-edit sensitivity

A foundation model embeds a cell's expression profile. A local input edit removes a candidate gene's counts or token and the edited cell is embedded again. A shift toward a healthy reference means that the representation changed; the remaining measured transcriptome was not biologically regenerated.

This distinction matters. Removing a disease marker can make a representation look less diseased even when inhibiting that gene in a living cell would not help. The experiment is a prioritisation heuristic, not a causal knockout simulator.

The plan addresses this with a small pilot, donor-stratified scoring, matched null edits, duplicate controls, lineage-identity checks and PCA/linear-model comparisons. A candidate must actually survive the chosen model's vocabulary and input window. Raw gene detection counts alone cannot prove token retention.

Use the main plan's model choice and gating rules. The local scGPT implementation samples inputs and has its own length limit; hosted settings need verification. Two-model agreement is optional supporting evidence, not a mandatory intersection. A failed or uninterpretable pilot leaves the non-FM ranking intact.

### S4 — Potential cell communication

A ligand is a signalling molecule; a receptor can bind it and initiate a response. Ligand–receptor resources identify possible molecular partners, while the atlas provides expression context.

The analysis can consider any label as the partner of a focus cell. This helps avoid losing evidence from T cells, epithelium or endothelium simply because the primary DE contexts are fibroblasts and macrophages. Multisubunit complexes need all relevant components, and comparisons should be made at donor level where enough donor/context observations exist.

RNA co-expression indicates possible communication, not physical contact, protein binding or therapeutic causality. Some interactions can be protective. Do not assume every highly expressed edge should be blocked.

A concrete correction to the earlier guide illustrates why context matters: TNF is not uniformly detected in only 1–3% of focus cells. The direct review found appreciably higher detection in several macrophage subtypes. The exact fractions and original-source comparison are in the [evidence snapshot](reviews/2026-11-28-evidence.md).

### S5 — Permitted genetic evidence

Genetic association and eQTL colocalisation can support a connection between a gene and disease. They remain probabilistic evidence, and colocalisation alone does not supply a safe therapeutic direction.

Use only permitted genetics-specific fields, with variant/gene mapping, tissue and source provenance. An overall disease score can include drug-development evidence and therefore leak the evaluation labels. The paper's curated effector-gene list also partly reflects knowledge of existing therapies; it is retained as annotation rather than an independent ranking prior.

IBDverse colocalisation can overlap the atlas cohort. Holding out expression donors therefore does not establish independence of every source used by the final ensemble. Report that limit explicitly.

## Fusion without hidden feedback from the answer list

Rank-normalise comparable evidence before combining it. Preserve each signal, the winning context, how much was assessed and the reason a value is missing. A gene not tested by the model is different from a tested gene with no support.

PLAN.md defines one fixed fusion rule, including global handling of an unavailable module and a bounded S3 bonus. Do not duplicate or independently tune those defaults here. Selective model coverage can change relative ranks even when an untested gene's base score is unchanged; report coverage rather than claiming no selection effect.

Clinical targets, positive controls and leaderboard feedback must not silently choose weights, candidate gates or model settings. A known target can be useful for diagnosing a mapping or export error, but its low rank alone does not prove a weight is wrong.

Pathway diversity is a separate, explicitly recorded transformation. Use the official coverage objective if supplied, retain the undiversified list, and distinguish diversity gains from target-recovery gains.

## Evaluation that separates different claims

The questions are different and require separate results:

| Question | Evidence required |
|---|---|
| Does the pipeline work reproducibly? | Deterministic fixtures, identifier/export validation, input/configuration hashes and recorded commands. |
| Do expression findings generalise across donors? | Frozen-method replication and donor-level uncertainty, with no retuning on Replication. |
| Are known clinical targets retrieved? | An audited, indication-aware positive reference set and explicitly defined rank metrics. |
| What does each module add? | Prespecified ablations, comparable gene universes and gains/losses against the DE baseline. |
| Does the model add information beyond simple methods? | Identical edits assessed with PCA/linear controls, nulls, token coverage and donor-aware scoring. |
| Does the list cover different mechanisms? | A fixed mechanism/pathway panel with annotation coverage and bias disclosed. |
| Would intervention work in a patient? | Not established by this analysis; requires independent functional and therapeutic evidence. |

The existing local trial tables are not a ready-made benchmark. The review found distinct drugs merged as aliases, stage/selectivity aggregated from different evidence records, and lost indication/trial-status detail. Repair those issues before promoting hit-recovery statistics beyond exploratory status. The [source register](data_sources.md) and [evidence record](reviews/2026-11-28-evidence.md) explain the required provenance.

Known targets are incomplete positive labels. An unlisted gene is not necessarily an ineffective target, and phase-2/3 registration is not proof of clinical efficacy. Report drug/mechanism groupings and supported indication/stage tiers rather than turning every investigational programme into a validated positive.

Batuhan's new proposal already reports Replication findings and named targets. Verify the underlying scripts, outputs and selection history before reuse; a team that uses those findings to choose its method cannot call the cohort entirely untouched. Freeze the method before further inspecting Replication outcomes. Report expression-only agreement as well as ensemble agreement, because static priors can artificially increase apparent consistency. If Replication is subsequently used to change the method, describe the new version as exploratory/validation-tuned.

Permitted Kong 2023 data can add a separate external corroboration check after the ranking is frozen. Verify tissue, cell type, condition and donor/sample mapping first; repeated biopsies from one person are not independent donors. Data availability and results on a colleague's laptop remain unverified here.

Published full-cohort DE can be a useful separate comparison. It must not become a Discovery-only feature or be described as independent of Replication. Its presence on a portal also does not establish that it is the organisers' exact leaderboard baseline.

## What is verified and what remains open

Direct data checks and existing-script syntax checks were performed in the dated review; no ranking pipeline or model experiment was executed. The review's original qualitative ratings and illustrative recovery counts were not measurements and are not retained as results here.

The official CSV schema, exclusions, external-data policy, scoring details, submission count and deadline must be confirmed. A model/account quote must be current at execution. The [main plan](../PLAN.md) assigns owners and defaults for these decisions and defines the complete acceptance checks.

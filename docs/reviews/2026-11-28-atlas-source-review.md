# Atlas Authors' Code Review and Adoption Decisions

Checked 28 November 2026. This review supports [PLAN.md](../../PLAN.md); it adds evidence to the earlier paper/data review. It does not report a run of the authors' full pipeline.

## Version and scope

The user supplied [andersonlab/sc_ti_atlas README](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/README.md). The reviewed main revision is **33711e15a3b673b1d2f4b75f8e60fb9f96c1802e**. The README describes analyses for a 2024 study version and links a Zenodo archive. Our supplied pack instead records the final 2026 publication and E-MTAB-16999 release. Matching versions/results must be established before calling an analysis an exact paper reproduction. The GitHub README is not evidence of the organiser's hidden baseline.

Ten files were read: README.md; .gitmodules; the three TI configurations under configs/dge; data/data-variable_gene_filter.tsv; scripts/train_celltypist.py, differential_abundance.R, subset_anndata.py and run-qc_cluster.sh. Their decoded-content hashes are in [the audit](2026-11-28-audit.json). Directory listings were checked. No container, atlas or large submodule data was downloaded and no upstream analysis was executed.

## What the source actually specifies

| Source | Verified content | Adoption in our plan |
|---|---|---|
| [Case-control config](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/configs/dge/params__TI-fr005-case-control.yml) | Sample grouping uses sanger_sample_id and label_machine. The pseudobulk method is named deseq::pseudobulk::glmGamPoi with detected-gene count, disease status, sex and age covariates; mean_cp10k_filter is 1. MAST is a separate single-cell alternative with mitochondrial percentage and sample random effect. Reactome fGSEA is enabled. | Task 2 adds a separately labelled author-informed pseudobulk sensitivity after the first valid baseline. Keep explicit software/aggregation differences; MAST and fGSEA are optional. |
| [CD-only config](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/configs/dge/params__TI-fr005-cds_only.yml) | Targets continuous ses_cd using MAST. | Do not relabel this as an inflamed-versus-uninflamed test. Continuous severity is absent from our pack. |
| [Healthy-only config](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/configs/dge/params__TI-fr005-healthy_only.yml) | Tests sex and age in healthy cells using MAST. | Useful context for covariates, not an IBD target baseline. |
| README cohort loops | Discovery, Replication and Full are run separately; case-control runs omit one CD inflammation group. | Preserve Discovery fitting and separate validation. Full-cohort published DE is neither a Discovery feature nor independent replication. |
| [Abundance script](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/scripts/differential_abundance.R) | Counts sample/label combinations including zero entries; uses edgeR normalisation with variancePartition voom/dream and disease, age, sex and fractionation covariates. | Reuse counting/covariate ideas, with the fully retained myeloid denominator for this pack. Do not infer natural abundance from capped labels. |
| README heritability section | CELLEX/CELLECT/LDSC with disease and comparison GWAS. | Optional cell-type annotation. Heritability enrichment is not a per-gene causal score or a substitute for S5 colocalisation; do not add another weight for overlapping genetics. |

The main plan fixes the local comparator's donor population, filtering convention, covariates, ranking rule, timebox and acceptance checks. The upstream config does not establish a minimum of 20 cells per donor or a target-ranking formula. Those are separate local choices, not author-verified settings. Exact covariate aggregation and filter semantics remain unverified until the DE engine can be resolved and inspected.

## Gene filtering needs an audit

The [filter TSV](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/data/data-variable_gene_filter.tsv) contains 619 unique Ensembl IDs, labelled as 459 immunoglobulin, 147 ribosomal and 13 mitochondrial rows. These are counts of the file's labels, not validation of biological family membership. For example, IGF1R is labelled immunoglobulin and RPS6KA1 is labelled ribosomal. The list also includes other IGF/IGFBP and IGSF entries.

[QC invocation](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/scripts/run-qc_cluster.sh) passes the file as genes_exclude_hvg. [CellTypist training](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/scripts/train_celltypist.py) removes those genes from its training input. No reviewed DE config establishes the whole list as a target exclusion policy. A QC/training list must not automatically become a therapeutic blacklist or a model-input filter. Task 1 adds gene-family validation, explicit reasons/exceptions and regression checks for IGF1R/RPS6KA1. Keep all input genes until model tokenisation.

## Metadata adapter and local checks

Read-only inspection of the current h5ad found 343 distinct donor/sample pairs, 343 donors and 343 samples, with no missing IDs and exactly one sample per donor in both directions.

| Upstream field or assumption | Current pack | Required treatment |
|---|---|---|
| sanger_sample_id | Present alongside individual_id, verified one-to-one | Preserve both IDs and assert the mapping on new input versions. |
| label_machine | label, 57 released labels | Map explicitly; do not silently reannotate cells. |
| age_binned | age_binned_10 | Record bin definitions and numerical encoding; do not assert exact historical equivalence. |
| sex M/F | male/female | Explicit category/reference mapping. |
| disease_status and ses_inflamed | disease_status, ti_ses_inflamed and condition | Test Healthy/CD and inflammation mappings; keep uninflamed CD distinct from healthy. |
| n_genes_by_counts | Absent | Derive from positive unnormalised counts, then document the donor/context aggregation. |
| pct_counts_gene_group__mito_transcript; ses_cd | Absent | Do not silently invent clinical severity or claim a matching MAST specification. |
| fractionation covariate | f2_f1_ratio contains literal NA and time-formatted strings | Convert missingness deliberately; validate provenance before modelling fractionation. |

## Why the README is not a ready-to-run recipe here

The public tree records sc_nf_diffexpression gitlink **55ccc06b854bad9ac75746dc0ea01754044934d0**, but the reviewed .gitmodules has no corresponding URL entry. The referenced engine and its aggregation/filter implementation could not be resolved from that metadata. Other submodules are sc_nextflow at 88f525266a9adf822829c35dd9c579742820db24 and sc_h2_analysis at eea8da0c4330de56fbb9517a06d2503210cb8e28.

The README has root-level script paths while the files are under scripts/. It supplies uppercase TI, whereas the subset script checks lowercase ti for exclusion outputs. That script also begins with an extraneous Omega character before import; a static Python parse fails on line 1. Its metadata paths/fields are for the upstream release. These are observed source issues, not a failed full-pipeline execution. The abundance script also references manual_annotation after selecting columns that omit it; its runnable end-to-end status was not established.

The QC launcher is tied to an LSF/Nextflow/Singularity environment and laboratory paths. Rebuilding QC/clustering, CellTypist models, CELLECT or containers is outside this hackathon plan. Use the existing annotated pack, pin any reused snippets and test the adapted data contract locally. Any exact reproduction remains optional and requires resolving these issues first.

## Reconciliation with the latest colleague documents

Seoyeon's [latest source guide](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/9d59920d80db2c75a7b85af446d91e53434f30c6/shared-docs/sy.plan.md) already introduced this repository; the initial local consolidation had reviewed the paper/provenance but had not verified these source files. This review therefore adds new verification rather than a duplicate citation. It corrects the blanket 619-gene filter, distinguishes the severity contrast, and labels the proposed local baseline as an adaptation.

Batuhan's [source proposal](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/9d59920d80db2c75a7b85af446d91e53434f30c6/shared-docs/batuhan.plan.md) reports work on another laptop. The [current handover note](../../shared-docs/batuhan.plan.md) specifies evidence needed to reuse it. Reported DE/OT counts, clinical flags, trial-outcome assertions and credit totals are not promoted to verified current results. The [linked hackathon README](https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/README.md) was fetched successfully and matches the local data-pack guide byte for byte; it supplies provenance, not scoring or submission rules.

## Required implementation additions

1. Integration lead, Task 0: record the pinned sources; verify colleague handover artifacts and prior outcome exposure; obtain the actual organiser brief.
2. Expression lead, Task 1: test the metadata adapter and gene-filter exceptions; preserve sparse/raw counts and the original atlas.
3. Expression lead, Task 2: produce the core CSV first, then the bounded author-informed comparison with explicit departures and a shared-universe comparison.
4. Evaluation lead, Task 7: separate local, author-informed, published full-cohort and actual organiser baselines; disclose prior Replication inspection and any optional external validation.

No new clinical ranking weights, automatic exclusions or claimed model results follow from adding this source.

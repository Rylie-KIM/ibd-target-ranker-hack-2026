# IBD Target Ranker Implementation Plan

**Date:** 28 November 2026, Europe/London

**Repository:** [Rylie-KIM/ibd-target-ranker-hack-2026](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026)

**Repository integration baseline:** **9d59920d80db2c75a7b85af446d91e53434f30c6**, the reviewed origin/main merge containing both colleagues' plans. Local pat was safely fast-forwarded to this commit; origin/pat remained at 184c8c382329ccd27788fec328c74533de9d066b when checked. No commit or push was performed by this review.

**Evidence snapshots:** Original local/data audit at 184c8c3; new colleague documents reviewed through 9d59920d80db2c75a7b85af446d91e53434f30c6; authors' analysis repository pinned to **33711e15a3b673b1d2f4b75f8e60fb9f96c1802e**. These identify reviewed versions, not future branch heads.

**Status:** Current plan and single source of implementation decisions. A ranking pipeline, model runs and submission are not present or verified in this repository. Batuhan reports separate completed DE work; reuse it only after the Task 0 handover checks. The dated final-plan filename is a pointer to this file.

**Goal:** Produce a reproducible ranking of 100 candidate IBD target genes, with an honest comparison against differential expression and an interpretable biological rationale.

**Architecture:** Build a donor-aware statistical ranking first. Add population expansion, communication and permitted genetic evidence, then a small, controlled foundation-model reranking contribution. Keep clinical target labels in a separate evaluation path.

**Stack:** Python 3.11 with AnnData, NumPy, pandas, SciPy and Scanpy was available in the reviewed local environment. A fresh clone still needs a pinned environment. Add PyDESeq2 and a test runner for the core implementation; LIANA and Helical access are conditional dependencies. Preserve sparse matrices.

**Specification:** This plan reconciles the pre-consolidation local v3 plan [P], v2 explanation and evaluation [E], Seoyeon's committed concept guide [Y], source review [D], data pack [A], reviewed code/resources [C, O, T], Batuhan's newly merged handover proposal [B], and the atlas authors' code [U]. P/E/D refer to historical input versions identified by hashes in the evidence record; the current supporting notes have been updated to agree with this plan. Numeric defaults below are explicit engineering choices, not experimentally optimised settings.

## 1. Decision and current state

Use the five-signal structure from P and E, the team division and explanatory material from Y, and the provenance work from D. Reduce the implementation scope to a dependable statistical submission plus a gated Geneformer experiment. Do not attempt every pipeline in Y.

At the original audit baseline, the remote tree contained README.md, scripts/explore_data.py and shared-docs/sy.plan.md. The later main merge adds shared-docs/batuhan.plan.md and updates the README and Seoyeon guide; product code is unchanged. This documentation set adds the consolidated plan, aligned explanations, data provenance and review evidence. It does not add a ranking pipeline, tests, dependency manifest, result CSV, model embeddings or CI configuration.

Batuhan reports a separate PyDESeq2 run, Open Targets 26.09 evidence and Kong 2023 validation data on his laptop. The reported 114 fibroblast/806 macrophage replicated genes are not verified results in this checkout. His scripts/results were absent here. The [handover note](shared-docs/batuhan.plan.md) specifies what must be supplied and audited before reuse; inspecting his already replicated results also limits an untouched-Replication claim.

The local acquisition prototypes and target CSV/JSON files examined in the review are deliberately excluded from this documentation set because their target mapping/provenance needs repair. Their filenames, hashes, counts and concrete defects are recorded in [the evidence snapshot](docs/reviews/2026-11-28-evidence.md). Treat Task 3 as implementation from that specification, or repair the preserved local prototypes if available; a fresh clone must not depend on those unpublished files.

The atlas checksum matches its provenance guide. Direct inspection confirms 300,000 cells, 33,538 genes, 343 donors, 57 labels and 69,005 fully retained focus cells. Discovery has 114 healthy, 28 uninflamed CD and 29 inflamed CD donors; Replication has 118, 19 and 35 respectively. These are donor counts, not independent cell replicates. [A, V]

In the reviewed local environment, PyDESeq2, LIANA, the helical package and pytest were absent, as were the external DGE/colocalisation downloads. The atlas itself was available locally but is not in Git. Hosted availability, balance, coupon and paid-run latency were not verified. Recheck these conditions at kickoff; the original hour estimates are not established delivery times.

## 2. Reconciliation of the source plans

| Topic | Evidence or conflict | Final decision |
|---|---|---|
| Scope | Y proposes expression, subclustering, knockout, gene embeddings, fine-tuning, PerturbGen, communication, regulation and networks. P/E recognise the two-day limit. | Core: S1, S2, basic S4, evaluation and export. Add S5 when permitted and available. Reserve one controlled S3 pilot; defer the rest. |
| Rules | Y states two submissions, Sunday noon, a half-page rationale and a 35/15/25/25 score split. P calls the official schema and metrics unconfirmed. The original Y guide cited docs/hack.track.md and docs/data-pack.md, which were absent from the reviewed branches/history; the new docs/data_pack.md is provenance guidance, not the missing official brief. | Treat Y's competition details as teammate-reported until the team lead obtains the organiser brief. Plan against Sunday 29 November at 12:00 London time; confirm before submitting. |
| New colleague work | B reports completed DE/OT/Kong preparation outside this checkout and proposes clinical-history weights, replication bonuses and leaderboard tuning. | Obtain scripts, inputs, outputs, versions and split history before rebuilding. Reuse validated data/method work; do not adopt clinical-label weighting or describe already inspected Replication as untouched. |
| Authors' repository | U was not independently checked in the initial plan; Seoyeon's latest guide adds it. It documents pseudobulk/MAST, cohort comparisons, abundance and heritability workflows. | Add the pinned author-informed DE comparator and metadata adapter below. The authors' method is not confirmed as the competition baseline. See the [source review](docs/reviews/2026-11-28-atlas-source-review.md). |
| Authors' gene filter | U's 619-row QC/training list includes IGF1R among immunoglobulin-labelled rows and RPS6KA1 among ribosomal-labelled rows. | Audit family membership using authoritative annotations; never apply all 619 rows as a therapeutic-target ban. Preserve all genes for model input. |
| Batch correction | P requests a chip-a-only sensitivity check. Actual chip values are chip-g, chip-b and the literal missing-value string NA. Discovery contains zero healthy chip-b donors. | Use Discovery chip-g donors as the primary expression-analysis population; run all-chip covariate-adjusted sensitivity analyses. Never use chip-a. Full matrix rank alone does not prove adequate overlap. |
| Rare states | Y suggests comparing inflammatory monocytes to healthy resident macrophages. P/E favour expansion because healthy references are scarce. | S2 handles rare-state expansion and marker enrichment. A cross-lineage comparison is a state/lineage contrast, not evidence that a monocyte became a healthy macrophage. |
| TNF visibility | Y says TNF is detected in only 1–3% of focus cells. Direct counts in inflamed CD show 30.2% in CXCL9/10+ macrophages, 19.8% in CD163-hi and 16.1% in ITGA4+ macrophages. | Preserve subtype-specific detection. TNF is not uniformly invisible in the focus compartment. Do not force it into the ranking because it is a known target. |
| Candidate universe | Y's focus-only 5% expression filter conflicts with its aim to recover genes from other lineages or genetics. | Use the union of eligible expression, communication and permitted genetic candidates. Apply the 10% expression/token gate only to S3 experiments. |
| Gene exclusions | Y proposes broad housekeeping/essentiality exclusions and claims noncoding genes cannot be targeted. | Default to a protein-coding target deliverable, subject to the brief. Exclude invalid IDs and confirmed organiser exclusions; use documented technical-gene filters with exceptions. Treat DepMap/constraint as safety annotations, not universal toxicity verdicts. |
| Model | Y chooses gf-12L-38M-i4096; P chooses gf-12L-104M-i4096. Neither has comparative results here. | Default to 38M/i4096 for the pilot if hosted and affordable; 104M is an alternative if access/queue makes it preferable. Both have the desired window. No evidence justifies an automatic larger-model advantage. [H1] |
| Input window | P correctly identifies high raw gene detection in major contexts, but raw detected genes are not the same as model tokens. | Prefer the 4096-token family and measure actual vocabulary/window retention after model-specific processing. Record special-token overhead and replacement tokens after deletion. [H2] |
| scGPT | Y expects agreement from both models; P requires a determinism check. Official local implementation uses a 1200 maximum length and sampling. Hosted settings remain unknown. | scGPT is optional; require paired-edit and duplicate/order checks. Agreement is supporting evidence, never a hard intersection or a mandatory second run. [H3] |
| S3 interpretation | Some Y descriptions imply that a knockout improves disease. E distinguishes input ablation from biological intervention. | Call S3 “embedding sensitivity to an input edit.” It does not predict a complete downstream knockout response or prove treatment efficacy. |
| Fusion | Y proposes RRF, then positive-control/leaderboard weight adjustment. P/E favour fixed weights and an S3 bonus. | Use the explicit fixed-weight rule in Task 6. Keep RRF as a prespecified sensitivity analysis only. No tuning to clinical hits or the held-out cohort. |
| Replication | P's “bonus for same-direction replication” conflicts with an untouched Replication evaluation; B already reports replication findings. | Freeze before further outcome inspection and disclose prior exposure. Report replication as validation without changing this submission's weights, candidates or ranks; do not claim an untouched test if its findings influenced choices. |
| Priors | Y permits aggregate Open Targets/clinical/Pharos clinical tiers. P excludes clinical leakage but lightly weights the paper's 45-gene list. | Use allowed genetics-specific evidence only. Keep the 45-gene curated list and all clinical-precedence fields as annotations/evaluation; the paper's selection partly uses existing therapies. [K] |
| Proxy labels | Counts in D are reproducible, but T merges distinct drugs and discards important provenance. O independently collapses maximum stage and most-selective example drug. | Repair/version the evaluation evidence before presenting hit-recovery claims. Existing 173/298-gene tables are starting material, not a validated answer key. |
| Safety and diversity | Y uses hard essentiality exclusions and pathway round-robin; P/E favour annotations and MMR. | Annotate direction, safety and uncertainty. Freeze a soft diversity rule only after clarifying the functional metric; retain the original ranking for comparison. |

## 3. Global constraints and review focus

- Preserve the source atlas and original input snapshots. Keep PLAN.md authoritative, update supporting notes with it, and write versioned derived inputs/results.
- Sum unnormalised counts for pseudobulk. Keep cell-level log-normalised representations separate. Never feed an HVG-only or logged matrix into Geneformer.
- Split and resample by donor. Keep prospective development, feature selection and model decisions on Discovery; record any earlier Replication exposure from reused colleague work and qualify the validation claim.
- Use stable Ensembl IDs internally. Keep original symbol, canonical symbol, mapping release and ambiguity flags; the pack contains duplicate-symbol suffixes.
- Do not let evaluation-only clinical tables, aggregate disease scores or the leaderboard enter candidate selection, weights or filters.
- Distinguish measured lack of support, not tested, ineligible and failed. Missing model coverage must not erase a gene supported elsewhere.
- Do not infer tissue-wide abundance from capped non-focus populations. S2 proportions use retained macrophages plus monocytes as denominator.
- Separate biological direction from association strength: inhibition, activation and unknown are distinct annotations.
- Paid runs, large external downloads and submission are later execution actions, outside this completed planning review.

The implementation must specifically test five failure modes: donor leakage; missing or non-overlapping batch metadata; duplicate/ambiguous identifiers; false drug aliases and lost indication provenance; and model row/token misalignment. These tests belong to Tasks 1, 2, 3 and 5 below.

## 4. Phases, roles and delivery gates

Roles are suggested responsibilities, not confirmed assignments. One person can cover several roles; if fewer than three contributors are available, drop optional scope before shortening validation.

| Phase | Timing target | Accountable role | Dependency | Acceptance gate |
|---|---|---|---|---|
| 0 — Contract and reproducibility | First 30–45 minutes after implementation starts | Integration lead | None | Rules/assumptions recorded, environment pinned, source manifest and deterministic donor split saved. |
| 1 — Working baseline | Next 2 hours; aim for Saturday early evening | Expression lead + integration lead | Phase 0 | A valid DE-only top100 and evidence table exist; export checks pass. |
| 2 — Evidence and labels | Saturday evening | Communication/genetics lead; evaluation lead | Phase 1 contracts; label repair can proceed independently | S2 and basic S4 join correctly; S5 either passes provenance/rules checks or is explicitly disabled; reference labels have an audited tier. |
| 3 — Controlled model pilot | Start after Phase 1; decide expansion Saturday evening | Model lead | Frozen candidates, input contract, live quote/access | 20–30-gene pilot passes §5 gates, or S3 remains annotation-only. No uncontrolled large screen. |
| 4 — Freeze and evaluation | Freeze by Sunday 29 Nov, 09:30; evaluate through 11:00 | Evaluation + integration leads | Stable ranking and export | Frozen hashes, prescribed comparisons, donor replication and limitations recorded. |
| 5 — Submission package | Final checks by 11:15; allow 45 minutes before provisional noon deadline | Integration lead + biological reviewer | Phase 4; official format confirmed | 100 unique genes, correct schema, rationale, evidence appendix, reproducible run record and confirmed receipt when actually submitted. |

Do not wait for genetics, model credits or a repaired proxy list to produce the DE-only safety net. If the two-submission rule is confirmed, use the first slot only after basic checks; keep local versions for every experiment. A leaderboard result is feedback from the competition, not an independent test for subsequent tuned versions.

## 5. Implementation tasks

The source/test/config/result paths below are proposed work for a later implementation. The only existing executable in the published baseline is scripts/explore_data.py. This documentation set changes no product code.

### Task 0 — Freeze the brief and execution contract

**Priority/owner:** P0, integration lead. **Depends on:** nothing. **Sources:** P §8; Y §§1,15; B; U; V.

**Create:** configs/run.yaml, pyproject.toml, dependency lock, docs/run_contract.md. Use one shared configuration for seed 20261128, donor cohorts, chip-g primary population, cell thresholds, gene universe, enabled signals, weights, output schema and source versions.

- [ ] Request Batuhan's existing scripts, lock/environment, input hashes, per-donor counts, per-contrast DE tables, exclusion reasons and run logs through the team handover. Check cohort use and whether Replication/clinical hits already guided selection. Accept compatible work before rerunning it; record gaps rather than marking reported assets as locally complete. Keep colleague outputs in a separate provenance namespace until accepted.
- [ ] Obtain the organiser's actual brief: accepted identifiers/header, target eligibility, external-prior policy, exclusions, baseline implementation, functional metric, deadline/time zone and submission count.
- [ ] Record the teammate-reported 35/15/25/25 scoring breakdown separately from confirmed rules. Use rank,gene as an internal provisional export, not a claim of official acceptance.
- [ ] Pin the environment after import smoke checks. Give PyDESeq2 setup at most 30 minutes before invoking the documented donor-level fallback in Task 2.
- [ ] Record each input's SHA-256, source/date/licence, repository commit and enabled module list. Pin U to 33711e15a3b673b1d2f4b75f8e60fb9f96c1802e and record submodule/container versions if any upstream code is reused. The linked public hackathon README was checked: it is the data-pack guide, not a scoring/submission brief.

**Acceptance:** A new contributor can identify the run inputs and execute a small offline preparation/export check. Unknown competition rules have a named decision owner and deadline, rather than silent assumptions.

### Task 1 — Prepare immutable counts, donor tables and candidate identifiers

**Priority/owner:** P0, expression lead. **Depends on:** Task 0. **Sources:** A; P §§1,4; Y §§3,4,13.2; C; V.

**Create:** src/prep.py, src/contracts.py, tests/test_data_contracts.py. Write derived data under data/derived/<run_id>/ and provenance under results/<run_id>/.

**Produces:** donor metadata; sparse counts or donor-by-gene pseudobulk counts; gene identifier map; per-donor cell counts/detection; cohort membership; a gene universe assembled from each permitted evidence source.

- [ ] Read backed/chunked. Check shape, counts, identifiers, donor consistency and all three condition labels.
- [ ] Make Discovery chip-g the primary population for expression-derived evidence. Keep NA as missing metadata, not a valid chip type. Reserve Replication from prospective fitting and candidate selection; log prior exposure from colleague artifacts.
- [ ] Add an explicit upstream-to-pack metadata adapter: sanger_sample_id is present and has a verified 1:1 mapping to all 343 individual_id values; label_machine maps to label; upstream age_binned must be reconciled with age_binned_10 rather than silently assumed identical; sex levels need explicit recoding. Derive n_genes_by_counts from positive unnormalised counts because it is absent from the pack, then average within donor/context if used as a pseudobulk covariate. Check finite values and rank after aggregation. Upstream mitochondrial-QC and continuous ses_cd fields are also absent; do not invent them from binary condition.
- [ ] Aggregate raw counts by donor × original cell label. Keep the four well-supported labels separate: fibroblasts, CD163-lo, CD163-hi and ITGA4+ macrophages. Pooled macrophages are a sensitivity result.
- [ ] Use ≥10 cells per donor/context for the primary analysis, ≥20 for sensitivity. Require ≥10 donors in each compared arm and a full-rank design; otherwise mark the contrast ineligible.
- [ ] Map and deduplicate canonical identifiers before ranking, using a versioned Ensembl/HGNC annotation table written to resources/annotations/gene_map.tsv. Retain unmapped/ambiguous IDs for review. Protein-coding expression candidates require ≥5% detection in at least one eligible context. Add qualified LR partners from any of the 57 labels and allowed genetic candidates without applying the focus-only gate to them.
- [ ] Version an explicit exclusion table with gene ID and reason. Provisional technical families are mitochondrial-encoded, ribosomal, haemoglobin and immunoglobulin/TCR variable genes, selected by curated family annotation rather than broad string prefixes. Histones, stress, cell-cycle and essentiality labels are flags, not blanket bans. Freeze exceptions and any organiser-specific exclusions before evaluation. U's data-variable_gene_filter.tsv is a QC/HVG/training input, not a curated target exclusion list: retain its provenance and audit discrepancies, including IGF1R and RPS6KA1, before accepting any row.
- [ ] Preserve all model-input genes until model tokenisation; ranking exclusions do not remove genes from model input.

**Tests/acceptance:** Toy counts aggregate exactly; donor splits have zero intersection; literal NA is handled; duplicate-symbol mappings cannot produce duplicate submission genes; a genetics/LR candidate can survive zero focus expression; RPS6KA1 and IGF1R are not excluded solely by broad prefixes or U's list; any exclusion needs an independently justified reason. The metadata adapter verifies donor/sample identity and never treats derived QC measures as original released fields. The actual atlas checksum must remain unchanged.

**Feasibility evidence:** At ≥10 cells, primary chip-g Discovery has healthy/inflamed donors of 49/17 for fibroblasts, 87/19 for CD163-lo, 69/20 for CD163-hi and 41/20 for ITGA4+. All four age/sex/condition design matrices checked here were full rank. This supports these starting contexts, not a guarantee of statistical power. [V]

### Task 2 — Produce the first valid DE ranking

**Priority/owner:** P0, expression lead. **Depends on:** Task 1. **Sources:** P S1; E S1; Y P1; B; K; U.

**Create:** src/de.py, src/export.py, tests/test_de_contract.py, tests/test_export.py.

**Consumes:** raw donor/context counts and canonical gene map. **Produces:** S1 evidence, full baseline ranks, results/<run_id>/top100_de.csv and a validated results/top100.csv safety net.

- [ ] Fit PyDESeq2 on chip-g Discovery with age_binned_10 numeric, sex and condition; use explicit contrast levels. Pre-filter genes to at least 10 counts in at least the smaller comparison group's donor count.
- [ ] Main contrast: inflamed versus healthy. Secondary contrasts: uninflamed versus healthy and inflamed versus uninflamed. Do not impose a monotonic healthy→uninflamed→inflamed assumption.
- [ ] Retain signed log2 fold changes and adjusted p-values. Use absolute shrunken LFC × min(10, −log10(max(adjusted_p, 1e−10))) as the prespecified association score; flag missing/failed estimates. If shrinkage is unavailable, explicitly label unshrunken results.
- [ ] For all-chip sensitivity, use age, sex, chip and condition after checking rank and overlap; also rerun the ≥20-cell threshold. Do not interpret adjustment as removal of treatment confounding.
- [ ] If PyDESeq2 cannot run within the setup timebox, use donor-level log-CPM Welch tests with BH correction as a clearly labelled provisional fallback. This fallback does not adjust age/sex and must not be presented as the covariate-adjusted model. Keep its file separate from the eventual PyDESeq2 baseline.
- [ ] Export exactly 100 unique canonical genes with deterministic ties, contiguous ranks and no missing identifiers.

**Tests/acceptance:** Tiny fixtures test group contrast direction, integer pseudobulk input, insufficient-donor rejection and duplicate-free export. Preserve negative-LFC genes as association candidates with unknown/possibly activating intervention direction. A smoke run writes the first CSV without needing any external API.

#### Author-informed comparison after the first valid CSV

**Priority/owner:** P1, expression lead; cap initial setup at 30 minutes. **Depends on:** the working Task 2 baseline and Task 1 adapter. **Output:** separate author_informed_de table/ranking, settings manifest and comparison report; never overwrite top100_de.csv.

- [ ] U's case-control configuration groups by sanger_sample_id, names DESeq2/glmGamPoi pseudobulk and MAST alternatives, sets mean_cp10k_filter=1, and includes detected-gene count, disease status, sex and age. Its CD-only configuration targets continuous ses_cd; it is not our binary inflamed-versus-uninflamed contrast. Do not copy that contrast without the required clinical measure.
- [ ] On the same Discovery chip-g donor/context population and minimum-cell rules as the core baseline, add mean detected genes per cell as a covariate alongside age_binned_10, sex and condition. For a transparent local adaptation, retain genes with unweighted mean donor pseudobulk CP10K ≥1 within the eligible contrast; record this convention because the unresolved upstream engine's exact filter/aggregation semantics were not verified. Use the same S1 score, context aggregation and tie rule; the authors supply DE methods, not a top-100 target-ranking rule.
- [ ] Prefer the already working PyDESeq2 stack for this bounded sensitivity. Label it an author-informed approximation, not an exact DESeq2/glmGamPoi reproduction. Exact reproduction requires resolving the pinned DE submodule, upstream count/covariate aggregation, full settings, released-data version and R/container dependencies. These are not dependencies of the first submission.
- [ ] Report design rank, missingness, eligible donors/genes, signed effects, rank correlation and top-100 overlap. Compare methods on a shared assessable gene universe, and report exclusions/coverage differences separately. Freeze this configuration before clinical-hit/Replication inspection; do not choose the better-looking method afterward.

**Acceptance:** Provenance distinguishes local DE, this adapted author comparator, any downloaded full-cohort author results, and the organiser's actual baseline. The comparison can be marked unavailable with a reason if setup or metadata fails; baseline export remains usable. The [upstream review](docs/reviews/2026-11-28-atlas-source-review.md) records why the README cannot simply be run unchanged.

### Task 3 — Repair the proxy evaluation evidence

**Priority/owner:** P0 for credible evaluation, evaluation lead. **Depends on:** Task 0; Task 1 ID map. **Sources:** O; T; D §6; V.

**Future add or repair:** scripts/fetch_ot_targets.py and scripts/trial_targets/01_fetch_trials.py, 02_tokenize.py and 07_merge.py. These names identify the reviewed local prototypes; they are not shipped in this documentation set. Their problematic behaviours and regression examples are specified here and in the evidence snapshot.

**Create:** src/eval_refs.py, tests/test_eval_refs.py; versioned resources/eval/<version>/drug_target_evidence.csv and hits.csv. Preserve the existing tables.

- [ ] Store one evidence row per drug × target × indication × trial/source. Retain NCT/source IDs, indication, phase, trial status, sponsor, mechanism type, mapping evidence URL, retrieval date and confidence.
- [ ] Replace co-occurrence unioning with verified alias mappings. Keep combination components distinct, with an explicit combination relationship. Do not merge drugs because a generic term such as IL-23 occurs in both records.
- [ ] Add regression fixtures for infliximab versus vedolizumab; adalimumab versus ustekinumab/guselkumab/risankizumab; and prednisolone versus azathioprine/methotrexate.
- [ ] Filter at evidence-row level before gene collapse. For Open Targets, phase and ≤3-target selectivity must refer to the same drug/indication evidence. Confirm API pagination/completeness.
- [ ] Preserve indication and clinical status currently lost by the trial pipeline; include phase-4 evidence if the chosen policy calls for it. Phase 4 alone must not be equated with regulatory approval.
- [ ] Review non-IBD-therapy/comorbidity programmes by trial indication and intervention purpose. Exclude the irrelevant evidence row, not a gene that may have a separate legitimate IBD record.
- [ ] Verify the 43 manual entries: 21 marked web and 22 knowledge; none stores a complete HTTP(S) evidence URL. Some have useful NCT/domain notes. Put unresolved/third-party-only mappings in a separate exploratory tier.
- [ ] Produce approved, phase-3 and phase-2 tiers and CD-specific/IBD-wide subsets only where the retained provenance supports them. Group by drug/mechanism for any development split.

**Acceptance:** Known distinct-drug fixtures remain separate; phase/selectivity cannot come from different records; every primary hit has traceable evidence and a justified indication. The existing 298 Open Targets genes, 125 selective examples (114 also phase ≥2), 173 trial genes and 102/146 mapped industry phase-2+ entities reproduce as legacy table counts, not validated target counts. If repair is incomplete, label hit recovery exploratory and do not claim a calibrated recall benchmark.

### Task 4 — Add expansion, communication and permitted genetics

**Priority/owner:** P1, expression and communication/genetics leads. **Depends on:** Tasks 1–2; official prior policy. **Sources:** P S2/S4/S5; E; Y P2/P8/P11; D; K.

**Create:** src/markers.py, src/lr.py, src/priors.py; focused tests for zero counts, complexes and provenance. Each module emits the shared evidence schema in Task 6.

- [ ] **S2:** Include each donor with a nonzero retained macrophage/monocyte denominator, including zero cells of the tested subtype. Estimate the inflamed-minus-healthy donor proportion difference on primary donors. Multiply positive expansion by positive marker enrichment of the subtype versus resident macrophages within the same condition/donors where available. Report the cross-state nature of this marker evidence.
- [ ] U's abundance code is a reference for sample-level counting and covariates, not a drop-in result for this subsampled pack. Preserve the retained-myeloid denominator and zero-subtype donors. Its fractionation covariate needs explicit missing-value handling: literal NA in f2_f1_ratio must not become a known fractionation status.
- [ ] Compute donor bootstrap uncertainty. Do not use rare-state healthy-versus-inflamed DE or a healthy-macrophage centroid as evidence of within-lineage recovery.
- [ ] **S4:** Start with a pinned, auditable LR resource and donor-level expression summaries. Restrict receiver/sender reporting to edges with at least one focus-cell endpoint, while allowing the other endpoint from any label. Rank both ligand and receptor genes.
- [ ] Require all subunits of a complex to pass a 5% detection gate in their relevant donor/label; use the minimum subunit expression as the complex expression. Compare paired donor-level sender/receiver scores across conditions only when ≥10 eligible donors per arm exist. Treat pooled-only evidence as exploratory.
- [ ] Use a fixed simple LR score first: geometric mean of the donor-level ligand and receptor log-CP10K summaries, followed by the between-condition effect. LIANA is an optional corroborating analysis after installation and a small smoke run; do not make the baseline depend on a full 57-label LIANA job.
- [ ] **S5:** If external evidence is allowed, ingest the modest IBDverse colocalisation files and/or explicitly genetics-only Open Targets evidence. Record tissue/cell type, variant/gene mapping, posterior/support value, harmonisation and effect direction when valid. Never substitute an overall disease association score.
- [ ] Use colocalisation support as a continuous score; label strong support at a prespecified PP.H4 ≥0.8 where that field is actually present. Do not invent direction from colocalisation alone. Declare overlap with the atlas cohort.
- [ ] Keep tractability, the paper's curated 45 genes, literature and safety as annotations. Do not add separate bonuses from two versions of the same genetic evidence.

**Acceptance:** S2 includes zero-subtype donors and excludes zero-denominator donors; capped-label abundances never enter it. LR complexes fail if a required subunit is absent. Priors carry source/version and cannot read clinical-evaluation tables. Missing inputs disable a whole module transparently, with the global fallback rule in Task 6.

**Scope cut:** Fibroblast subclustering, PROGENy/CollecTRI, NicheNet and network propagation are optional explanatory work after the core ranking. They must not delay export, label repair or replication.

### Task 5 — Run a controlled Geneformer pilot

**Priority/owner:** P1, model lead. **Depends on:** Task 2 plus frozen candidates from available Task 4 modules; live account/access/quote. **Sources:** P §§3–4; E S3; Y §§6,11/P4; H1–H4.

**Create:** src/fm_perturb.py, src/fm_score.py, tests/test_fm_manifest.py.

**Produces:** immutable cell/edit manifest, input checksum, run/model identifiers, embeddings, paired donor effects and S3 eligibility/coverage.

- [ ] First verify a 100-row upload/embedding/download round trip. The public hosted contract returns an ordered embedding array, not embedded row labels: preserve a manifest and verify row count, finite values and documented row order. Abort scoring if preprocessing drops/reorders rows without a mapping. [H4]
- [ ] Use gf-12L-38M-i4096 by default. Copy existing gene_ids into the adapter's required Ensembl field; validate the current hosted adapter separately from the local package. Preserve raw counts and all input genes. [H1, H2]
- [ ] Pilot 20–30 candidates from the frozen non-FM evidence union, with quotas by evidence source rather than by known drug status. Each candidate must be detected in at least 10% of the relevant inflamed cells before the token-retention check. Start in fibroblasts and ITGA4+ macrophages; extend only after the pilot. Use up to 100 expressing, token-retained inflamed cells per gene/context, with at least 10 donors and at most 10 cells per donor.
- [ ] Build healthy references from the same lineage and Discovery chip-g population. Use five donor-stratified folds within Discovery: each edited donor is scored only by centroids/classifiers fitted outside that donor's fold. This permits all eligible donors to contribute without requiring an infeasible large fixed holdout. Calculate disease AUROC from held-out donor-mean predictions. Retain paired control rows for the exact cells edited for each gene.
- [ ] Give every row an explicit original-cell ID, donor, context, gene/edit, control/reference/null role and row index. Never edit the original atlas.
- [ ] Include unedited duplicates and candidate-matched null deletions. Target at least 20 suitable null genes per candidate/context, allowing reuse only when expression, detection and token-rank matching actually supports it. A generic pool of 20 is not automatically adequate. Do not select nulls using the clinical hit labels.
- [ ] Report mean paired cosine-similarity change to the healthy centroid, averaged within donor then across donors; 1,000 donor bootstrap resamples; null-standardised z; actual token retention; cell-type identity. Disease-axis projection and classifier shifts are secondary summaries from the same embeddings.
- [ ] Compare identical edits with PCA and a linear disease classifier. This tests whether model complexity adds useful evidence; disease-state separation alone does not validate target causality.

**Predeclared pilot gates:** All row/input checks pass; duplicate embeddings agree within rtol=1e−5 and atol=1e−6 or an explicitly characterised noise floor; donor-held-out disease AUROC is at least 0.60 with a donor-bootstrap lower bound above 0.50; no obvious depth/batch shortcut explains the result; and a candidate receiving an S3 bonus has a positive donor-bootstrap lower bound, z ≥2 against its matched nulls, effect larger than the duplicate-control noise and ≥95% retained lineage identity. The original controls must also pass the identity check. These are conservative operating gates, not calibrated therapeutic significance tests. If null variance is zero or matching is inadequate, report the candidate as uncalibrated with no bonus.

**Budget/scale gate:** Count actual manifest rows, including unique paired controls, duplicates, healthy references and nulls. Obtain a live quote for that count. The previous “about 70k rows” estimate is only a scenario; candidate-specific nulls can increase it. The old quoted per-cell prices and five-credit balance are not current account verification. Expand to 100–150 genes only if the pilot is interpretable, the quote fits the confirmed budget and results can finish before the freeze.

**Fallback:** Retain the non-FM submission and present a valid pilot honestly. scGPT requires its own sampling/order/determinism checks; do not require agreement from it. Fine-tuning, TranscriptFormer, gene-embedding rewiring and PerturbGen are deferred for this deadline.

### Task 6 — Fuse evidence and export reproducibly

**Priority/owner:** P0 for base ranking, P1 for optional modules, integration lead. **Depends on:** Task 2; whichever optional modules pass gates. **Sources:** P Combine; E Part 3; Y §10.

**Create:** src/rank.py, src/pipeline.py, tests/test_rank.py.

**Shared evidence schema:** gene_id, symbol, context, cohort, analysis_population, signal, raw_score, percentile, status, n_donors, effect_direction, source_id. Status is one of measured, no_support, not_tested, ineligible or failed. Store model-specific diagnostics separately keyed by gene/context/run.

- [ ] Calculate positive-score percentile ranks within each eligible signal/context over its frozen assessable gene set; ties use the average rank. Nonpositive measured support contributes zero. Record missing/ineligible evidence explicitly.
- [ ] For each gene/signal, take the maximum percentile across eligible, adequately supported contexts. Store the winning context and how many contexts were tested.
- [ ] Let the base weights be S1=0.25, S2=0.15, S4=0.25 and S5=0.20. The base score is 0.85 × weighted sum / sum of globally active base weights. If only S1 is ready, this preserves DE ordering.
- [ ] Do not renormalise weights per gene. Unsupported or unavailable gene-level contributions are zero with a coverage flag; global module absence renormalises only the globally active base weights.
- [ ] S3 is a bounded bonus: 0.15 × min(1, max(0, z/3)) for a gate-passing candidate, using its best eligible context. Others receive no bonus and retain their base score. Record that selective model testing can still change relative ranks even though untested base scores are unchanged.
- [ ] Break exact ties by canonical Ensembl ID. Preserve full rankings and all component scores, not only the first 100.
- [ ] Primary default is the undiversified ranking. If the confirmed coverage objective warrants diversity, freeze MMR with lambda=0.9 and Jaccard overlap of a versioned IBD pathway membership set before evaluating hits. Report both rankings and missing pathway annotation coverage. Do not choose lambda on Replication or proxy hits.

**Tests/acceptance:** Shuffling input row order gives identical ranks; disabling S3 leaves every base score unchanged; globally missing S5 behaves deterministically; per-gene missing evidence does not trigger weight inflation; ID mapping and ties cannot create duplicate genes. Rank code has no imports or inputs from clinical-evaluation resources.

### Task 7 — Freeze, evaluate and prepare the handover

**Priority/owner:** P0, evaluation lead with independent biological review. **Depends on:** Tasks 2, 3 and 6; Task 5 only if S3 is enabled. **Sources:** E Parts 4–6; P §7; Y P12.

**Create:** src/evaluate.py, tests/test_evaluate.py; results/<run_id>/metrics.json, ablations.csv, evidence.csv, manifest.json and rationale.md.

- [ ] Record prior exposure to outcomes before freezing: B already reports replicated gene counts and named examples. Anyone using those results for method/candidate choices cannot claim a completely untouched Replication test. Freeze configuration, candidate universe, Discovery ranking, enabled signals and hashes before any further Replication inspection; describe reused or previously inspected results as validation and consider permitted external Kong data for additional corroboration. Any later method change creates a new exploratory version and loses the untouched-test claim.
- [ ] Apply the frozen expression methods independently to Replication. Report effect-direction agreement, Spearman rank correlation, top-100 overlap and donor-bootstrap stability. Also report expression-only replication so shared genetic priors cannot manufacture apparent agreement.
- [ ] Compare DE-only, S1+S2, non-FM ensemble, ensemble+S3, genetics-only where enabled, and prespecified leave-one-signal-out runs. Include PCA/linear input-ablation controls when reporting S3.
- [ ] Report Hits@100, precision@100, recall@100 and AP@100 against the audited proxy. Define AP@100 as the sum of precision at each recovered positive rank through 100, divided by min(100, number of eligible reference positives); unrecovered eligible positives contribute zero.
- [ ] Use the same candidate universe and filtering for primary method comparisons. Report full-reference versus eligible-universe recall separately, including the number of reference targets outside the eligible universe. A zero-positive tier yields not applicable, not a division error.
- [ ] Split approved/phase-3/phase-2 and CD/IBD-wide results where evidence supports them. Report additional hits gained and hits lost against DE, and recovery by drug/mechanism. Positive-only labels do not establish the biological false-positive rate.
- [ ] Evaluate a fixed mechanism panel: TNF, JAK–STAT, IL-23, trafficking/integrins, OSM/stromal activation, innate/IL-1, TL1A and tissue remodelling. Pathway counts are secondary, with annotation bias disclosed.
- [ ] If Kong 2023 data are handed over and permitted, prespecify a terminal-ileum/compatible-lineage mapping and donor-aware validation after ranking freeze. Check the reported Type Heal/NonI/Infl coding against the supplied files, distinguish healthy from non-inflamed CD, and handle repeated samples from one donor. Record tissue/processing differences, missing genes and sign agreement without retuning ranks; this is conditional external corroboration, not an already completed test.
- [ ] Obtain the organisers' actual DE definition. Published full-cohort DGE is a separate external comparison when downloaded and mapped, never a Discovery feature or an independent Replication test.
- [ ] Prepare three to five evidence-backed target stories, including one weak or contradictory example. Distinguish measured evidence, known biology and untested interpretation; annotate intervention direction and safety uncertainty.
- [ ] Export a minimal official-schema CSV plus a separate evidence appendix. Confirm rank 1–100, 100 unique valid genes, no empty cells/extra index column, deterministic output hash and successful receipt when the team submits.

**Planned command contract:** python -m pytest -q runs the offline suite; python -m src.pipeline --config configs/run.yaml --stage baseline --run-id smoke --smoke runs deterministic fixtures; the same pipeline with --stage final --run-id final_20261129 assembles already-produced evidence without launching paid jobs; python -m src.export --validate results/top100.csv --config configs/run.yaml checks the submission. Implement these entry points and record actual exit codes/output hashes. These are future verification commands, not checks already executed in this review.

## 6. Evaluation limits and unresolved decisions

| Decision or risk | Owner and due point | Default or fallback |
|---|---|---|
| Official rules, schema, score split, deadline and submission count | Integration lead, Task 0 / before any upload to leaderboard | Keep an internal rank,gene CSV; treat noon and two submissions as unconfirmed team reports. |
| External genetic/tractability/LR resources allowed? | Integration lead + organiser, before enabling those modules | Version permitted resources explicitly. Disable disallowed modules; do not replace them with clinical knowledge. |
| Whether model use is required for eligibility | Integration lead, Task 0 | Schedule a controlled pilot; preserve non-FM ranking. If mandatory and inaccessible, escalate immediately rather than claim eligibility. |
| Helical connection, available models, credit budget and turnaround | Model lead, before pilot | Live availability/quote; no claim that the historical balance or rates still apply. |
| Reported colleague outputs and prior Replication exposure | Expression/evaluation leads, Task 0 handover | Verify files and split/selection history; reuse compatible runs, label exposed outcomes as validation and avoid an untouched-test claim. |
| Author comparator reproducibility | Expression lead, after first CSV | Keep it labelled an approximation until engine, metadata and dataset versions match; do not rerun atlas QC/annotation. |
| Faulty proxy reference and manual mappings | Evaluation lead, before hit metrics are promoted | Primary audited tier plus exploratory remainder. Do not call unverified mappings ground truth. |
| Batch/age/depth and unavailable treatment variables | Expression/model leads, before freeze | Chip-g primary, all-chip and depth sensitivities; residual treatment confounding remains. |
| Same-cohort colocalisation and unknown FM pretraining overlap | Evaluation lead, report | Describe Replication as held-out expression/donor replication, not complete independence of every prior. |
| Weak null support or rare healthy references | Model lead, pilot gate | No S3 bonus for that context/gene; retain other evidence. |
| Optional modules take too long | Integration lead, Saturday evening | Drop subclustering, fine-tuning, extra models, networks and extra annotations in that order; preserve validation time. |
| Who covers each role and biological review | Team lead, kickoff | Assign names to the four roles; with one contributor, prioritise Tasks 0–3, basic S2/S4, export and evaluation. |

A defensible outcome may show no incremental model advantage. Report that result. Neither recovered drug targets, RNA communication scores nor input edits establish causal therapeutic benefit.

## 7. Traceability and review record

The current [methodology explanation](docs/plan_review.md), [source register](docs/data_sources.md), [data-pack guide](docs/data_pack.md) and [team guide](shared-docs/sy.plan.md) support this plan without introducing alternative weights or priorities. The historical inputs below are evidence for decisions, not competing active plans.

| ID | Source reviewed | Contribution and location |
|---|---|---|
| P | Original local PLAN.md v3, 261 lines | Five-signal proposal, reference policy and schedule. Original hash and decisions are preserved in the review snapshot; this file now supersedes that version. |
| E | Original docs/plan_review.md, 660 lines | v2 critique, donor controls, leakage and model interpretation. The current document is an updated explanation, not the original v2 review. |
| Y | [Original committed concept guide](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/184c8c382329ccd27788fec328c74533de9d066b/shared-docs/sy.plan.md), 1,036 lines | Team concepts and alternatives. The current guide has been aligned with this plan; the original remains accessible through Git history. |
| Y2 | [Updated Seoyeon guide](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/9d59920d80db2c75a7b85af446d91e53434f30c6/shared-docs/sy.plan.md) at main 9d59920 | Adds the authors' repository, baseline proposal and reference construction; verified additions are integrated here, with corrections in the upstream review. |
| B | [Batuhan's proposal](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/9d59920d80db2c75a7b85af446d91e53434f30c6/shared-docs/batuhan.plan.md), 169 lines | Reported off-repository DE/OT/Kong work and team interface. Current [handover note](shared-docs/batuhan.plan.md) separates reported assets from accepted methods. |
| U | [Atlas authors' README](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/README.md), pinned to 33711e1 | Case-control/CD-only/healthy configs, gene filter, metadata/subsetting, training/QC and abundance scripts reviewed. [Detailed findings and adoption decisions](docs/reviews/2026-11-28-atlas-source-review.md). |
| Q | [Kong et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957882/) | Optional external expression corroboration suggested by B; local dataset/results unavailable, donor/tissue mapping required. |
| D | Original docs/data_sources.md, 178 lines | Source-quality and trial-mapping notes. The current source register replaces outdated completion/account claims. |
| A | Original local data/README_data_pack.md and atlas | Provenance, sampling, metadata and checksum. Shareable details are in [docs/data_pack.md](docs/data_pack.md); the atlas stays outside Git. |
| C | [Committed exploration script](scripts/explore_data.py) and local scripts/inspect_data.py | Data-inspection code. The local inspector was run in the review but is not part of this documentation set. |
| O | Local scripts/fetch_ot_targets.py and resources/ot_ibd_drug_targets.csv | Reviewed clinical-label prototype; excluded pending evidence-pairing/provenance repair. See the snapshot for exact findings. |
| T | Local scripts/trial_targets and resources/ibd_trial_* | Reviewed trial-mapping prototypes/results; excluded pending false-alias and provenance repair. |
| K | [Krzak et al. 2026](https://www.nature.com/articles/s41588-026-02634-7) and its local PDF | Study design, methods and curated-effector limitations. Link to the paper rather than committing the downloaded PDF. |
| H1 | [Helical Geneformer configuration](https://helical.readthedocs.io/en/latest/configs/geneformer_config/) | Both 4096-window models documented; hosted availability/pricing require a live check. |
| H2 | [Geneformer tokenizer](https://geneformer.readthedocs.io/en/latest/geneformer.tokenizer.html) and [Helical input adapter](https://helical.readthedocs.io/en/latest/models/geneformer/) | Raw all-gene counts, identifiers, vocabulary/window and special tokens. |
| H3 | [scGPT configuration](https://helical.readthedocs.io/en/latest/configs/scgpt_config/) and [implementation](https://helical.readthedocs.io/en/latest/models/scgpt/) | Local 1200-length/sampling behaviour, not a guarantee of hosted settings. |
| H4 | [Helical hosted workflow](https://www.helical.bio/plugin/docs) | Quotes, account/model checks and ordered embedding-array output. |
| V | [Evidence snapshot](docs/reviews/2026-11-28-evidence.md) and [machine-readable audit](docs/reviews/2026-11-28-audit.json) | Verified data/counts, original source hashes, exact baseline and concrete code discrepancies. |

The original local source documents were backed up before consolidation; the reviewed product code and prototype resources were not edited. This package publishes the current documentation and audit evidence. It does not assert that pipeline implementation, repaired benchmark labels, model runs or submission have happened.

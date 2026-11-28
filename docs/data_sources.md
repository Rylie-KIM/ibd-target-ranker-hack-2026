# Data and Evidence Source Register

Updated 28 November 2026. This register supports [PLAN.md](../PLAN.md). It separates checked local facts, historical prototype outputs and inputs still needed. It does not certify a live account balance, current trial status or competition rule.

## Source policy

| Source | Permitted role under the plan | Current state and limit |
|---|---|---|
| IBDverse 300k-cell hackathon atlas | Discovery expression, expansion and communication; held-out expression replication | Available and checksum-verified in the reviewed local folder; excluded from Git. Crohn's terminal ileum only. See [data provenance](data_pack.md). |
| Krzak et al. 2026 study and provenance guide | Method choices, sampling constraints and interpretation | Paper and relevant local PDF methods reviewed. The curated effector list partly uses existing-therapy knowledge and is annotation-only. |
| Atlas authors' code at 33711e1 | Method provenance and a separately labelled author-informed comparator | README, TI configs, filter and relevant scripts checked; metadata/runtime gaps and filter exceptions recorded in the [source review](reviews/2026-11-28-atlas-source-review.md). No upstream pipeline run. |
| Batuhan's DE/OT/Kong artifacts | Reuse after a documented handover and audit; Kong for conditional external validation | Reported on another laptop, absent from this checkout. Counts and claimed readiness are unverified here. See [handover](../shared-docs/batuhan.plan.md). |
| Published IBDverse full-cohort DE | Separate external comparator if downloaded and mapped | Not present in the reviewed folder. Includes Discovery and Replication, so it is not a Discovery feature or independent replication result. The official leaderboard baseline remains unconfirmed. |
| IBDverse colocalisation | S5, only if external priors are allowed | Not present in the reviewed folder. Retain tissue/cell type, mapping, support and direction where justified; disclose cohort overlap. |
| Open Targets genetics-only evidence | S5, subject to organiser policy | A proposed input. Do not replace it with the platform's overall disease-association or clinical score. |
| ClinicalTrials.gov / Open Targets clinical targets / ChEMBL, KEGG and GSRS mappings | Evaluation and interpretation after evidence-level curation | Existing local prototypes/results have known defects and are excluded from this documentation set. They are not a validated benchmark. |
| Versioned LR resources such as OmniPath/LIANA resources | S4 relationship definitions, subject to allowed-input policy | Requires a pinned resource and complex-aware, donor-level expression checks. A possible edge is not demonstrated signalling. |
| Ensembl/HGNC annotations | Stable identifiers, biotypes, explicit gene-family filters | Must be versioned. The atlas's displayed symbols are not a substitute for authoritative mapping. |
| Hallmark/Reactome or the official mechanism sets | Secondary coverage/diversity evaluation | Freeze relevant sets before evaluating rankings; report annotation coverage and overlapping pathways. |
| Safety/constraint/tractability and literature | Final target annotation | Do not infer universal toxicity from essentiality or add clinical-precedence scores as ranking features. |
| Helical | Conditional model experiment | Public workflow/model documentation checked; this review did not verify a connected account, live balance, coupon, quote or hosted model configuration. |

## Authoritative links

- [Krzak et al., Single-cell RNA sequencing of terminal ileal biopsies identifies signatures of Crohn's disease pathogenesis](https://www.nature.com/articles/s41588-026-02634-7).
- [Pinned atlas authors' repository](https://github.com/andersonlab/sc_ti_atlas/blob/33711e15a3b673b1d2f4b75f8e60fb9f96c1802e/README.md), with [detailed source review](reviews/2026-11-28-atlas-source-review.md).
- [Kong et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957882/), a proposed external validation source; local files have not been inspected.
- [IBDverse portal](https://www.ibdverse.info/) and [E-MTAB-16999 on BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-16999).
- [Helical hosted workflow](https://www.helical.bio/plugin/docs), [Geneformer configuration](https://helical.readthedocs.io/en/latest/configs/geneformer_config/), [Geneformer tokenisation](https://geneformer.readthedocs.io/en/latest/geneformer.tokenizer.html), and [Helical input adapter](https://helical.readthedocs.io/en/latest/models/geneformer/).
- [scGPT configuration](https://helical.readthedocs.io/en/latest/configs/scgpt_config/) and [implementation](https://helical.readthedocs.io/en/latest/models/scgpt/).

The public hackathon README was retrieved and matches the supplied local data provenance; it does not confirm competition rules. The authors' Zenodo datasets/containers are optional reproduction sources and have not been downloaded. Do not substitute them for the verified pack or treat release versions as interchangeable.

Use source records and versioned downloads rather than copying current-looking numbers out of earlier notes. An old connector search or a saved trial table is not a live clinical-status check.

## External files proposed for acquisition

The original source review identified the following public deposits. Their availability, exact contents, sizes and checksums must be checked when downloading; they were not fetched in this review.

| Deposit and filename | Intended use | Priority |
|---|---|---|
| S-BSST2944 / DGE.zip and its folder-mapping guide | Published full-cohort DE comparison | After the local baseline; never block the first CSV. |
| S-BSST2922 / base_coloc.zip | Contextual genetic support | Conditional on permission and time. |
| S-BSST2922 / IBDverse_multitissue_annotation.csv | Join tissue/cell labels to genetic evidence | Required alongside colocalisation. |
| S-BSST2922 / interaction_coloc.zip | Context-dependent colocalisation | Optional. |
| S-BSST2922 / LD_clumped_eQTLs.txt | Additional regulatory annotation | Optional. |

Store derived/external data under the ignored data directory with a manifest: URL or accession, retrieved-at time, version, checksum, licence/use terms, parser configuration and completeness. Do not fetch the very large full eQTL archives or the full 1.18-million-cell atlas just to implement this plan.

## Legacy target-resource audit

The following are counts of the saved local prototype outputs, not validated numbers of unique drugs or suitable benchmark genes:

| Legacy measurement | Count |
|---|---:|
| Open Targets gene rows | 298 |
| Rows whose most-selective example has ≤3 targets | 125 |
| Those rows also having gene-level best stage ≥2 | 114 |
| Trial drug-entity rows | 292 |
| Trial target-gene rows | 173 |
| Trial gene rows absent from the Open Targets table | 44 |
| Industry entity rows at phase ≥2 / mapped | 146 / 102 |
| Manual map entries marked web / knowledge | 21 / 22 |

The entity counts are affected by false alias merging. For example, the saved output combines infliximab with vedolizumab. Gene-level best stage and the most-selective example drug can come from different evidence records. Trial status and indication were not retained adequately, and the status column in the drug CSV describes mapping status rather than clinical trial status.

Task 3 of [PLAN.md](../PLAN.md) therefore requires evidence rows before gene collapse, explicit drug/combination identities, source URLs/NCT IDs, indication, phase, clinical status and mapping confidence. Remove irrelevant evidence rows rather than globally deleting genes. A phase-4 record is not by itself proof of regulatory approval.

No complete HTTP(S) evidence URL is stored in the manual map, although some notes contain useful trial IDs or domains. Verify each primary mapping; keep unresolved or third-party-only assertions in an exploratory tier. Preserve snapshots and record corrections rather than overwriting the raw evidence silently.

The reviewed prototype filenames, hashes, code findings and direct table counts are in [the evidence snapshot](reviews/2026-11-28-evidence.md) and its [JSON audit](reviews/2026-11-28-audit.json). Those prototypes, CSVs, raw caches and downloaded paper are intentionally not included in the documentation commit.

## Keep current at execution

Confirm the official allowed-input policy and benchmark definition before enabling external ranking priors. Check live model availability, exact row count, quote and budget before a run. Do not carry forward the old five-credit balance or estimated model prices as current account facts. Annotation services such as Amass are optional sources, not required connected dependencies of this repository.

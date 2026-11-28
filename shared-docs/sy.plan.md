# IBD Target Ranker Team Concept Guide

Updated 28 November 2026 to agree with [PLAN.md](../PLAN.md). This is an introduction for teammates. The main plan owns implementation details, numerical defaults, priorities and acceptance criteria. The [latest pre-consolidation guide](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/9d59920d80db2c75a7b85af446d91e53434f30c6/shared-docs/sy.plan.md), including the newly added atlas-source section, was reviewed. The [original guide](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/184c8c382329ccd27788fec328c74533de9d066b/shared-docs/sy.plan.md) remains in Git history as a historical source, not current instructions.

## What we are building

A ranked list of 100 candidate IBD target genes and a biological rationale. We start with the IBDverse terminal-ileum atlas, which contains Crohn's disease and healthy samples. Exact competition scoring, schema, exclusions, external-data policy, submission count and deadline still need organiser confirmation.

A gene can change in disease because it drives a process, responds to damage, protects the tissue or marks a changing cell population. The job is to combine evidence without claiming that association proves an effective therapy.

## The data in plain language

A row is one cell, a column is one gene, and a count measures captured RNA. Most entries are zero; a zero does not prove the gene is inactive. Gene symbols are convenient display labels, while Ensembl IDs are the internal identifiers for reliable mapping.

The pack contains 300,000 cells from 343 donors. Donors, rather than cells, are the independent biological samples. Keep the Discovery and Replication donor sets separate. The [data-pack guide](../docs/data_pack.md) records exact counts, metadata and the checksum.

All fibroblast, macrophage and monocyte focus cells were retained. Other cell types were capped/balanced during subsampling, so their retained counts do not represent natural tissue-wide abundance. They can still supply expression evidence for communication with focus cells.

## The five evidence signals

| Signal | Plain-language question | Important limit |
|---|---|---|
| S1 — Differential expression | Which genes change within a cell context between conditions? | Aggregate raw counts per donor; association does not establish intervention direction. |
| S2 — Population expansion | Which states become more common, and what marks them? | Use the fully retained myeloid denominator and include donors with zero cells of the subtype. A marker is not necessarily a driver. |
| S3 — Input-edit sensitivity | Does removing a gene from a model input shift its representation? | This is not a prediction of a complete biological knockout response. It needs matched nulls and simple-method comparisons. |
| S4 — Communication | Which expressed ligands and receptors could connect focus cells with other cells? | Require complex subunits and donor support; RNA co-expression does not prove signalling. |
| S5 — Genetics | Is there permitted genetic evidence linking the gene to disease? | Use genetics-specific evidence; clinical-development scores would leak the evaluation labels. |

## Reusing the authors' and colleagues' work

The [authors' code review](../docs/reviews/2026-11-28-atlas-source-review.md) verifies the upstream methods and adds a bounded DE comparison after the first working CSV. It also identifies metadata/runtime gaps and overbroad entries in the 619-gene QC/training filter. Use the explicit plan adapter and gene policy; do not run the README unchanged or call it the confirmed competition baseline.

The [Batuhan handover note](batuhan.plan.md) records separately reported DE, Open Targets and Kong work. Obtain its scripts/results and check provenance before reuse. Prior Replication inspection must be disclosed; reported assets and balances are not verified local completion.

## How the model experiment works

Make copies of selected cells, remove one candidate gene from each relevant copy, preserve unedited controls and a same-lineage healthy reference, and include matched null edits. Keep all input genes until the model's own processing. Verify Ensembl fields, token retention, row order and model settings before scoring.

An embedding is a numeric representation of a cell. Moving toward a healthy reference can reflect removal of an observable disease marker without predicting a change in the living cell's other genes. Donor-aware comparisons, duplicate controls, matched nulls and lineage-identity checks make the experiment interpretable; they do not turn it into therapeutic validation.

Use the main plan's pilot model and gates. A second architecture is optional. Extra models, fine-tuning, PerturbGen and network propagation are not dependencies of the first valid ranking. Budget and availability come from a live quote; the historical credit examples are not current account facts.

## Build in this order

1. Confirm the brief and establish the data/identifier contracts.
2. Produce a donor-level DE ranking and a valid CSV.
3. Add expansion and basic communication; add genetics if allowed and available.
4. Repair the clinical proxy labels before relying on hit-recovery statistics.
5. Run a controlled model pilot; add only evidence that passes its gates.
6. Freeze the method, evaluate on Replication and prepare the rationale/export.

The expression lead, communication/genetics lead, model lead and evaluation/integration lead can work on separate responsibilities. Names and deadlines are assigned at kickoff. If the team is small, reduce optional scope before reducing validation time.

## Corrections to the original proposal

- The batch subset is chip-g. No chip-a value exists in the checked atlas, and Discovery has no healthy chip-b donors.
- TNF is not uniformly limited to 1–3% detection in focus cells; several macrophage subtypes have substantially higher detection. Use subtype-specific measurements.
- Rare inflammatory monocytes compared with healthy macrophages are a cross-state/lineage comparison, not a within-lineage return-to-health experiment.
- Known clinical targets and leaderboard scores do not choose weights or candidate filters. A low rank for a familiar target can reflect limited evidence rather than a wrong weight.
- Essentiality, sex-linked expression, stress and housekeeping labels are not universal exclusion rules. Apply the main plan's explicit, auditable gene policy.
- Replication validates a frozen method; it does not contribute a ranking bonus to the same supposedly untouched test.

The [methodology explanation](../docs/plan_review.md) covers the reasoning, and the [review evidence](../docs/reviews/2026-11-28-evidence.md) records the direct checks. Use those documents and PLAN.md together; no illustrative target rankings or qualitative star ratings here are experimental results.

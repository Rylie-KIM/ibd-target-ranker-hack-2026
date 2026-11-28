# Batuhan Work Handover and Reconciliation

Updated 28 November 2026 to support [PLAN.md](../PLAN.md). The [original 169-line proposal](https://github.com/Rylie-KIM/ibd-target-ranker-hack-2026/blob/9d59920d80db2c75a7b85af446d91e53434f30c6/shared-docs/batuhan.plan.md) was merged into main at 9d59920d80db2c75a7b85af446d91e53434f30c6 and remains in Git history. This note separates colleague-reported progress from verified assets in this checkout; it does not discard or rerun work on the colleague's laptop.

## Reported assets and what is needed

| Report in the source proposal | Verification needed before reuse | Owner/next step |
|---|---|---|
| PyDESeq2 run with 114 fibroblast and 806 macrophage genes replicating across cohorts; 246 flagged genes | Supply pseudobulk_deseq2.py, environment/versions, input hashes, donor/context eligibility, design matrices, signed DE tables, exclusions and logs. These scripts/results were absent from this checkout. | Expression lead, Task 0; reuse compatible outputs before recomputing. |
| Open Targets 26.09 table with 10,778 genes and clinical flags | Supply pull_opentargets.py, raw evidence, release/provenance and clinical-flag definitions. Verify evidence source and exclude clinical/overall scores from ranking features. | Evidence/evaluation lead, Tasks 0 and 3. |
| Kong 2023 immune/stromal files downloaded | Supply file names/checksums, donor/sample and terminal-ileum mappings, condition coding and original source. Check the claimed Type Heal/NonI/Infl values in the files. | Evaluation lead, optional Task 7 external corroboration if permitted. |
| Helical installed/signed in; five credits per account and twenty across team | Check actual accessible accounts, live quotes and whether credits can be shared. Do not assume a pooled balance or transferability. | Model lead before any upload/run. |
| OSM/OSMR and other named DE findings | Link to reproducible signed estimates and donor support; retain as reported observations until verified. Literature/trial-outcome statements need primary sources before use in a rationale. | Expression lead and biological reviewer. |

The source proposal names files on a different laptop; those paths are not runnable instructions for this repository. No inaccessible file is labelled complete here. No colleague has been contacted automatically.

## Decisions retained

- Reuse completed work after provenance checks; avoid duplicate analysis where inputs and settings agree.
- Give expression, model, evidence and integration/evaluation roles clear interfaces. Exchange versioned long-form evidence tables keyed by canonical gene ID, context, signal and run; generate the one-row-per-gene summary in integration rather than editing one shared file concurrently.
- Keep a first valid CSV as a delivery safety net, and consider permitted external Kong data for validation.
- Include contradictory biology in the rationale, after verifying sources.

## Decisions superseded by the consolidated plan

- Clinical-history weights, overall disease scores and tuning against known hits/leaderboard feedback would compromise the planned independent proxy evaluation. The current plan uses genetics-specific priors and keeps clinical evidence in evaluation/annotation.
- Replication bonuses and preselection of replicated genes prevent an untouched-Replication claim. Record previous exposure and distinguish validation from an independent test; do not import those results into Discovery candidate selection silently.
- Do not remove IL17A/IL17RA or any gene solely from a coarse clinical flag. Curate indication-, intervention- and evidence-specific safety context; organiser exclusions and explicit technical filters are handled separately. No therapeutic conclusion is asserted by this note.
- Broad family/housekeeping exclusions and hand-capped pathway coverage are replaced by the auditable gene policy and prespecified optional diversity rule in PLAN.md.
- Historical model costs, account balances and a compulsory second architecture are not current execution requirements. Use the bounded pilot, controls and live budget check in the plan.
- The reported competition rules remain unconfirmed. The linked public hackathon README was checked and is a data provenance guide, not the scoring/submission brief.

**Handover acceptance:** artifacts arrive with hashes and versions; donor/cohort history is clear; gene IDs and exclusions are audited; a small rerun or output check succeeds; clinical-label leakage is excluded; the integration manifest records what was accepted. Until then, the reported progress is useful context, not a verified repository result.

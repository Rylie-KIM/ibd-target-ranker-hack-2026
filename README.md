# IBD Target Ranker

Imperial BioHack, Helical track, 28–29 November 2026. Prioritise 100 candidate IBD target genes from the IBDverse Crohn's terminal-ileum atlas, using donor-level expression evidence, population expansion, cell communication and permitted genetics, with a controlled foundation-model experiment.

**Start with [PLAN.md](PLAN.md). It is the single source of implementation decisions.** A ranking pipeline and results are not present or verified in this checkout. Batuhan reports work on another laptop; the handover below defines verification before reuse. Exact competition rules and live model access/budget still need confirmation.

## Read in this order

1. [Implementation plan](PLAN.md): priorities, roles, tasks, defaults, acceptance criteria and unresolved decisions.
2. [Team concept guide](shared-docs/sy.plan.md): plain-language introduction and workflow.
3. [Methodology explanation and evaluation](docs/plan_review.md): why the safeguards and comparisons matter.
4. [Data-pack guide](docs/data_pack.md) and [source register](docs/data_sources.md): inputs, identifiers, sampling and evidence policy.
5. [Colleague handover](shared-docs/batuhan.plan.md) and [authors' code review](docs/reviews/2026-11-28-atlas-source-review.md): reported assets, verified upstream methods and adoption limits.
6. [Review evidence](docs/reviews/2026-11-28-evidence.md): checked facts, original-source hashes and defects found in local prototypes.

The dated [final-plan link](FINAL_PLAN_2026-11-28.md) redirects to the maintained plan; it is not a second plan.

## What is available

- **Pipeline layout (PLAN §10):** one folder per stage, with the same name in three places: `src/<stage>/` (code; `run.py` writes the stage's main file), `external/<stage>/` (input data, each with `SOURCE.md`) and `results/<stage>/` (outputs). `src/common.py` is the only shared module (paths, gene key, percentiles over U, `write_result()` contract checks). Stages: `universe`, `s1_de`, `baseline_de`, `s2_states`, `s3_geneformer`, `s4_signalling`, `s5_genetics`, `network`, `filters`, `mechanisms`, `ranking`, `eval`; submissions go to `results/submissions/`. `s3_scgpt` (S3b, PLAN §4) is a check of the S3 Geneformer hits, not a source: it has no main file of its own (not in `common.STAGES`) and writes its result into `results/s3_geneformer/s3_geneformer.csv` via `src/s3_scgpt/apply.py`. It also holds S3c (axis rebuilt from all cells, PLAN §4) for both S3 contexts (`--context fibro|macro`): fibroblast outputs in `results/s3_scgpt/`, ITGA4+ macrophage outputs in `results/s3_scgpt/macrophage/`; `src/s3_scgpt/HANDOFF_dae_macrophage.md` is the prompt for Dae's macrophage re-score. `src/network/evidence_rwr_s5.py` is a separate experiment (Dae's evidence-weighted RWR with S5 genetics added as a node weight, with and without Geneformer); it writes only to `results/network/evidence_rwr_s5/` and never to Dae's files in `results/network/`. The `run.py` files are stubs until their owners write them.
- **Tests:** `tests/test_<stage>.py`, runnable without pytest (`.venv/bin/python -m tests.test_network`); `RUN_SLOW=1` adds the slow reproducibility checks.
- **Contract sync check:** `src/check_contracts.py` checks that the PLAN §10 contract table and `src/common.py` agree. It runs in `.githooks/pre-commit` (one-time setup: `git config core.hooksPath .githooks`) and in GitHub Actions (`.github/workflows/contracts.yml`).
- `results/de/`, `results/opentargets/` and `results/labels/` are earlier outputs of `scripts/`; stages read them as finished inputs and never overwrite them.
- The repository's existing executable is [scripts/explore_data.py](scripts/explore_data.py), a read-only exploration script requiring an appropriate Python environment and the local atlas.
- The atlas belongs at data/IBDverse_TI_atlas_300k_cells.h5ad and stays outside Git. See the data-pack guide for provenance and the expected checksum.
- The reviewed repository baseline is main 9d59920, incorporated into local pat before this documentation update. This documentation set does not include a working ranker, repaired evaluation labels, results or an installed/pinned environment. PLAN.md defines that work.
- Local acquisition scripts and target tables inspected during the review are excluded pending repair. They merge distinct drug names and lose evidence needed for reliable evaluation. The evidence record preserves the findings without presenting those outputs as validated inputs.

## Keeping changes consistent

Update PLAN.md first when a method, threshold, priority or decision changes. Update the relevant explanation/source note in the same change. Keep review snapshots dated and labelled as snapshots. Do not replace an unconfirmed rule or unavailable metric with an assumption stated as fact.

Commit the aligned documentation and .gitignore together. Keep raw data, environments, caches, local backups, downloaded papers and unaudited target outputs out of this documentation change. Proposed source/test paths in PLAN.md are future work, not missing files to copy blindly into the commit.

## Dae's proposal (shared-docs)

- [Ranking methodology](shared-docs/dae.methodology.md) (Word copy: `IBD_Target_Ranking_Methodology.docx`): four RWR seed sets with a degree-matched null against hub bias, Geneformer knockout scores for every gene as a fifth source, and a PATH-style learned ranker only when known targets support it.
- [Pipeline flowchart](shared-docs/dae.pipeline.pdf) ([HTML source](shared-docs/dae.pipeline.html)): matches PLAN.md: four sources spread over STRING plus Geneformer scores for every gene, evidence-count ranking over five sources, then a split on whether drug-target labels may be used (Route A: stability checks only; Route B: held-out test and clinical block).
- [External databases by stage](shared-docs/dae.databases.md).
- [Features and databases to find](shared-docs/dae.features.md): every gene-table feature with its source, status and owner, and the databases still to obtain in priority order.

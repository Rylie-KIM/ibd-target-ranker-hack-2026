# ibd-target-ranker-hack-2026

Imperial BioHack (Helical track, 28–29 Nov 2026): rank IBD drug targets by combining Helical's single-cell foundation models with an IBD scRNA-seq atlas (fibroblasts and macrophages).
Ranked top-100 target list (CSV) is scored on hit recovery, coverage of IBD biology and a differential-expression baseline.

## Structure

| Path | Contents |
|---|---|
| `docs/hack.track.md` | Brief, scoring, Helical models and credits, research notes |
| `docs/data-pack.md` | IBDverse data pack column guide, plus notes on what it means for the task |
| `data/` (git-ignored) | `IBDverse_TI_atlas_300k_cells.h5ad` (300k cells, Crohn's terminal ileum, raw counts) and `README_datapack.md`; download from `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/` |
| `scripts/explore_data.py` | Summarise the atlas (structure, focus cells, donors, marker detection). Run with `.venv/bin/python` (uv env, git-ignored) |
| `shared-docs/sy.plan.md` | Team concept guide and plan (English, diagrams): task and scoring, how counts arise, h5ad structure, all 57 cell types, foundation models, in-silico perturbation, ligand–receptor, gene filters, rank fusion, MCP, external databases, pipeline options P1–P12 with methods and a two-submission plan |
| `shared-docs/dae.methodology.md` | Dae's seven-step ranking methodology (markdown copy of `IBD_Target_Ranking_Methodology.docx`): five RWR seed sets including Geneformer, degree-matched null against hub bias, conditional PATH-style learned ranker |
| `shared-docs/dae.pipeline.html` / `.pdf` | Stage-by-stage flowchart of that pipeline with settings, equations and revisions marked |
| `shared-docs/dae.databases.md` | Planned external databases by pipeline stage (identifiers, ligand–receptor, genetics, STRING, held-out drug targets, review annotations, artefact lists) |
| `scripts/show_data.py` | Quick look: list `data/`, print the AnnData summary, `obs`/`var`/`uns` samples and a raw-count table for a few cells (`--label Fibroblasts --n 8`) |

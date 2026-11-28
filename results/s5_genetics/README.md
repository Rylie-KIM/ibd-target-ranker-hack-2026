# s5_genetics

Command: `.venv/bin/python -m src.s5_genetics.run` (seconds). Run 28 Nov 2026.

Input: `results/opentargets/ibd_gene_evidence.csv` (Open Targets 26.09, pulled by
`scripts/pull_opentargets.py`). That folder stays the raw input and is not moved or overwritten
(PLAN §10); this folder holds the S5 main file derived from it. Needs `results/universe/universe.csv`
for the seeds.

`s5_genetics.csv` (PLAN §4 S5): one row per gene with any genetic evidence.
- `score` = max(`IBD_genetic_association`, `Crohn_genetic_association`). Genetic evidence only; never
  the `*_overall` score, which contains drug data.
- `direction` = none (genetics does not say up or down); `context` names the source.
- `seed` = 1 for the 150 highest-scoring genes in U (score >= 0.675), the start of the S5 network walk.

Rows: 1,989 genes, 1,695 of them in U. Top 10: NOD2, IL12B, IL23R, GPR35, TNFSF15, TYK2, ITGA4,
IL10RA, CD40, JAK2.

Fallback (not used): GWAS Catalog, de Lange 2017, if staff rule out Open Targets; see
`external/s5_genetics/SOURCE.md`.

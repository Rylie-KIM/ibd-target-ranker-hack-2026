# Features and databases to find

Checked against `main` on 28 Nov 2026. Module names follow PLAN.md (S1–S7); column names follow the shared gene table (PLAN §6.2), with extra columns for the RWR route in `dae.methodology.md`.

Status: **Have** = in the repo; **Partial** = in the repo but needs rerunning or cleaning; **To find** = not yet obtained.

## 1. Features (one row per gene)

| Module | Feature columns | Built from | Status | Owner |
| --- | --- | --- | --- | --- |
| IDs and filters | `ensembl_id`, `symbol`, `protein_coding`, `exclude_reason`, `downweight_reason` | Atlas `var["gene_ids"]`, HGNC, Ensembl biotypes, curated lists, DepMap | Partial: `junk_gene` and ambient flags exist in `results/de/de_summary.csv`; biotypes, DepMap and stress/cell-cycle lists to find | Seoyeon |
| S1 DE | `de_score_<context>`, `de_lfc_*`, `de_padj_*`, `de_direction`, `de_replicates` | Atlas, PyDESeq2 | Partial: first pass in `results/de/`; rerun with PLAN S1 settings | Dae |
| S2 expansion | `s2_score`, `s2_state` | Atlas (per-donor state proportions, state markers) | To build | Dae |
| S3 Geneformer | `tested`, `delta`, `z`, `ci_low`, `passed` for every atlas gene | Atlas + Helical Geneformer; run in three atlas-order blocks (`split_genes.py`), joined back with `--merge` | To build. Fifth ranking source (direct percentile of `z`) and learned-model feature `s3_z` | Pat (set-up, merge); Dae, Pat, Batuhan (screen) |
| S4 ligand–receptor | `lr_score`, `lr_best_pair`, `lr_role` | Atlas + LIANA consensus resource | To build; resource to find | Seoyeon |
| S5 genetics | `gen_score` (max of IBD and CD `genetic_association`), `gen_gwas_finemapped`, `gen_coloc` (optional), `gen_animal_model` (separate, optional) | Open Targets 26.09, GWAS Catalog, IIBDGC fine-mapping, IBDverse colocalisation | Partial: Open Targets per-datatype scores in `results/opentargets/ibd_gene_evidence.csv`; GWAS fine-mapping and coloc to find | Batuhan |
| S6 clinical | `clin_score`, `clin_best_drug`, `clin_stage`, `label_positive`, `mechanism_group` | Open Targets `drugAndClinicalCandidates` | Have: `results/labels/ibd_target_labels.csv` (92 positives, 63 mechanism groups). Evaluation and labels only, never a ranking input in Route B | Batuhan |
| S7 network | `net_degree`, `net_frac_disease_nbrs`, `net_dist_mean`, `net_dist_min`, `net_pagerank`, `net_unmapped` | STRING v12 | To find (download) and build | Seoyeon |
| RWR route | `rwr_raw_<S>`, `rwr_z_<S>` per seed set (degree-matched null), `rwr_fused` | STRING v12 + seed sets S1, S2, S4, S5 | To build after S7 network | Seoyeon |
| Review only | `essential_depmap`, `tractability`, `tdl`, `loeuf`, `location`, `mechanism` | DepMap, Open Targets tractability, Pharos/TCRD, gnomAD, HPA, Reactome/Hallmark | To find | Seoyeon / Dae |
| Output | `learned_score`, `final_score`, `rank` | Route A fusion or Route B learned ranker | To build | Batuhan |

Route check: 92 positive genes across 63 mechanism groups is likely enough for mechanism-grouped 5-fold testing, so Route B looks viable. Confirm the fold sizes before committing to it.

## 2. Databases to find, in priority order

| # | Database | File or access | Feeds | Notes |
| --- | --- | --- | --- | --- |
| 1 | STRING v12, human (9606) | `9606.protein.links.detailed.v12.0.txt.gz`, `9606.protein.aliases.v12.0.txt.gz`, `9606.protein.info.v12.0.txt.gz` from string-db.org | S7, RWR | Exclude ribosomal and respiratory-chain hubs before scoring. Record the checksum |
| 2 | HGNC complete set + Ensembl biotypes | HGNC `hgnc_complete_set.txt`; Ensembl BioMart (pin the release) | IDs, filters | Locus group, gene families (ribosomal, Ig, TCR, histone), previous symbols for the `-1` duplicates |
| 3 | LIANA consensus resource | `pip install liana`; `liana.resource.select_resource("consensus")` | S4 | Pin the liana version; complexes need every subunit |
| 4 | IBD GWAS fine-mapping | IIBDGC fine-mapping (Huang et al. 2017) credible sets; GWAS Catalog GCST004131 (IBD), GCST004132 (CD), GCST004133 (UC) | S5 | Gene mapping by credible-set membership or nearest gene; keep provenance |
| 5 | DepMap common essentials | `CRISPRInferredCommonEssentials.csv` (current DepMap release) | Filter (×0.3) | Unless S5/S6 evidence |
| 6 | Curated artefact lists | Dissociation stress (van den Brink et al. 2017); cell cycle (Tirosh et al. 2016); housekeeping (Eisenberg and Levanon 2013) | Filter (×0.5) | Store as small CSVs with source |
| 7 | IBDverse colocalisation | BioStudies S-BSST2922: `base_coloc.zip`, `IBDverse_multitissue_annotation.csv` | S5 (optional) | Only if external priors are allowed; discloses cohort overlap |
| 8 | Mechanism gene sets | MSigDB Hallmark; Reactome | Diversity pass, review | Freeze before evaluating rankings |
| 9 | Review annotations | Open Targets tractability (same API), Pharos/TCRD target development level, gnomAD LOEUF, Human Protein Atlas location | Review only | Never ranking inputs |
| 10 | Published IBDverse DE | BioStudies S-BSST2944: `DGE.zip` | Comparator | After the local baseline |
| 11 | Kong et al. 2023 terminal ileum | On Batuhan's laptop | External validation | Optional |

Already have: Open Targets 26.09 IBD/CD/UC evidence and cleaned drug-target labels (`results/opentargets/`, `results/labels/`); first-pass DE (`results/de/`).

Open question for the organisers (PLAN §11): are disease-association and clinical priors allowed? If not, S6 weight is 0 and S5 uses GWAS fine-mapping only.

## 3. Learned-model features (minimal set, agreed 28 Nov)

One row per Ensembl gene ID. Eleven features (ten agreed 28 Nov, plus `s3_z`). Genes not in STRING are dropped when the network is built, so every row has a network score.

| Section | Feature | What it is |
| --- | --- | --- |
| DE | `de_lfc_fibro` | Shrunken log2 fold change in fibroblasts, inflamed vs healthy |
| DE | `de_p_fibro` | −log10 adjusted P in fibroblasts, capped at 10 |
| DE | `de_lfc_myeloid` | Shrunken log2FC in the macrophage or monocyte subtype with the strongest change |
| DE | `de_p_myeloid` | −log10 adjusted P for that same subtype, capped at 10 |
| Expression | `expr_max` | log(1 + CPM), highest across the focus cell types |
| Expansion states | `s2_score` | Best marker score in an expanding inflammatory state |
| Signalling | `lr_score` | −log10 P of the gene's best ligand–receptor pair (0 if in no pair) |
| Genetics | `gen_score` | Open Targets genetic-association score (max of IBD and Crohn's) |
| Network | `rwr_score` | Mean degree-corrected RWR percentile across the four sources, rebuilt inside each fold |
| Network | `net_degree` | log(1 + STRING connections) |
| Geneformer | `s3_z` | Knockout shift toward healthy as a z-score against null genes; 0 for untested genes. Left out if S3 is dropped |

`de_lfc_myeloid` and `de_p_myeloid` come from the same subtype.

**Kept in the table, never features:** `label`, `mechanism_group` (fold grouping), Geneformer `tested` and `passed` flags (the score `s3_z` is a feature), druggability, essentiality, clinical stage, exclusion reason.

**Normalisation** (fitted on training folds only, inside a scikit-learn `Pipeline`): clip fold changes to ±5; cap −log10 P at 10; log-transform CPM and degree; then z-score every column with the training fold's mean and SD.

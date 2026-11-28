# IBD Target Ranker: team plan

Imperial BioHack × Anthropic, Helical track · 28–29 November 2026 · team of four (Batuhan, Dae, Pat, Seoyeon)

This is the only document the team needs. It replaces every earlier plan (the four branch plans, FINAL_PLAN.md / FINAL_PLAN2.md, Dae's PATH proposal and the ChatGPT reviews). Last updated Saturday 28 Nov, ~17:15, after the organisers' answers. If something is not in this file, it is not part of the plan.

---

## 0. The plan on one page

**What we submit:** a CSV of 100 genes (`rank,gene`) and a half-page biological rationale. Two submissions, best counts. Deadline Sunday 12:00.

**The one idea:** genes that *change most* in disease (what the DE baseline finds) are not the same as genes whose *blocking would help*. The hidden answer list is built from genetic, clinical and experimental evidence, and is scored per gene regardless of cell type. So we combine cheap evidence that matches that list (genetics, clinical precedence, cell–cell signalling, DE) into one ranking, filter out genes that are not real targets, and add a small, well-controlled Geneformer knockout experiment as the "model use" story.

```
  IBDverse atlas (300k cells, 343 donors)          External evidence (if allowed)
        │                                                │
  ┌─────┼──────────────┬──────────────┐          ┌───────┴────────┐
  ▼     ▼              ▼              │          ▼                ▼
  S1 DE in   S2 inflammatory   S4 ligand–receptor   S5 genetics   S6 clinical
  fibro +    myeloid states    (all 57 cell types   (Open Targets  (drugs tested
  macrophages + their markers   ↔ focus cells)       + GWAS)        in IBD, cleaned)
  └─────┬──────────────┴──────────────┴──────────────┴────────────────┘
        ▼
  one merged gene table  (+ S7 network features from STRING)
        │
        ├──► A. Weighted (hand-set weights)          ──► Submission 1  (Saturday 20:00)
        ├──► B. Learned / PATH (trained on known IBD targets, + clinical score on top)
        ├──► C. Atlas-only (fallback if disease databases are not allowed)
        ├──► D. Blend of A and B
        │
        ├──► shortlist 30–50 genes ──► S3 Geneformer knockout ──► bonus for genes passing the gates
        ▼
  one fixed held-out test picks the winner of A / B / D  (+ S3 bonus) ──► Submission 2 (Sunday 11:00)
```

**In short:** the evidence modules all run in parallel. On top of them we build four rankings at the same time and let one pre-agreed test decide which one we submit on Sunday. Saturday's submission uses the simplest one (A), because it is the only one ready in time.

**Ten decisions everyone should know**

1. Scoring is per gene, not per cell type (organisers confirmed). Targets made by T cells, epithelium or endothelium count fully. Monocyte targets are allowed.
2. S5 genetics and S6 clinical carry most of the hit-recovery points, so they are core, not optional.
3. Failed-trial targets are **kept** at a reduced score, not filtered: they are likely on the hidden list. Only targets whose blockade *worsened* IBD are removed (IL17A, IL17RA).
4. Geneformer (S3) is small and clean: 2 contexts, 30–50 genes, one metric, strict controls. It adds a bonus to whichever ranking wins; it is never a model feature.
5. The leaderboard only shows 1–5 and real scores arrive privately, so **we do not tune on leaderboard feedback**. All decisions come from our local checks (§8).
6. We build **four rankings in parallel** (A weighted, B learned/PATH, C atlas-only, D blend) and pick Sunday's with a test and decision rule fixed now (§8.3). The learned ranking must also beat a "number of network connections" control, to show it learned IBD biology and not just which genes are well studied.
7. Down-regulated genes count too (we rank on effect size and store the direction).
8. S7 network features are planned work (approach B needs them); they also join A only if B or D wins.
9. Each module writes its own file; one script merges them. No one edits another person's columns.
10. Submission 1 is a complete entry (list + full rationale), not a draft.

---

## 1. Goal and scoring

A pharma company wants new Crohn's/IBD drug targets found fully in silico, combining Helical's single-cell foundation models with the atlas.

| Component | Points | What it rewards | Our answer |
|---|---|---|---|
| Hit recovery: overlap | 35 | How many of our 100 are on the hidden IBD target list (genetic, clinical, experimental evidence) | S5 genetics, S6 clinical, S4 signalling to reach targets outside focus cells |
| Hit recovery: ranking quality | 15 | Hits placed high; "do you filter for the right targets?" | Strong evidence first; filters (§5) |
| Functional score | 25 | Coverage of the biology behind IBD | Diversity pass over a fixed mechanism panel (§6.4) |
| Biological rationale | 25 | Data use, model use, ranking logic, genes avoided, one example target | Template in §10 |
| Baseline | — | A simple DE ranking is on the leaderboard | We build a local replica and must beat it (§8.1) |

**Confirmed by organisers (28 Nov, ~16:10)**

- Fibroblasts and macrophages are the *suggested* focus. Monocyte targets are fine, e.g. through monocyte recruitment and turnover in the gut. Genes are scored on how good they are as IBD targets, not on which cell type they come from. Explain the reasoning in the rationale.
- The public leaderboard can only show a 1–5 score. Detailed scores (three categories adding to 100) will be sent privately after submission. Do not assume they arrive before the deadline.

**Still to confirm with staff:** see §11.

---

## 2. Data

### 2.1 The atlas

`data/IBDverse_TI_atlas_300k_cells.h5ad` (2.2 GB, not in git). Download `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`, SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a`.

- **300,000 cells × 33,538 genes.** `X` = raw UMI counts (CellBender-processed, integers stored as float32), sparse, 91% zeros. Load with `ad.read_h5ad(path, backed="r")` and pull only the cells you need.
- **Source:** IBDverse (Krzak et al., *Nature Genetics* 2026; ArrayExpress E-MTAB-16999; paper in `docs/papers/`). Terminal-ileum biopsies, one per donor.
- **Donors:** 232 healthy, 111 Crohn's (64 inflamed, 47 uninflamed). No ulcerative colitis. **The donor, not the cell, is the unit of replication.**
- `var_names` = gene symbols (24 duplicates got a `-1` suffix, e.g. `RGS5-1`); `var["gene_ids"]` = Ensembl IDs (Geneformer needs these). No PCA/UMAP/embeddings stored.

| `obs` column | Values | Use |
|---|---|---|
| `condition` | `Healthy` / `CD_uninflamed` / `CD_inflamed` | Main comparison |
| `label` | 57 fine cell types | Choose cells |
| `category` | 8 lineages | Coarse filter |
| `individual_id` | 343 donors | Pseudobulk unit |
| `cohort` | `Discovery` / `Replication` | Two independent cohorts |
| `sex`, `age_binned_10` | covariates | DE design |
| `chip_version` | `chip-g`, `chip-b`, literal string `NA` | Batch covariate |
| `atlas`, `f2_f1_ratio`, lot columns | — | Do not use |

| Cohort | Healthy | CD_uninflamed | CD_inflamed |
|---|---|---|---|
| Discovery | 114 | 28 | 29 |
| Replication | 118 | 19 | 35 |

### 2.2 Focus cells (69,005, every one kept in the atlas)

| Label | Healthy | CD_uninfl | CD_infl | Donors with ≥ 20 cells (H/U/I) | Analysed by |
|---|---|---|---|---|---|
| Fibroblasts | 3,698 | 2,060 | 1,980 | 59 / 22 / 33 | S1 DE, S3 |
| Macrophages CD163-lo | 8,871 | 4,294 | 7,178 | 129 / 40 / 55 | S1 DE |
| Macrophages CD163-hi | 5,411 | 2,768 | 3,157 | 88 / 36 / 46 | S1 DE |
| Macrophages ITGA4+ | 3,098 | 2,516 | 6,684 | 38 / 31 / 55 | S1 DE, S3 |
| Macrophages CCL3/4+ CXCL9/10+ | 333 | 169 | 1,871 | 3 / 3 / 12 | S2 |
| Monocytes S100A8/9+ | 561 | 1,499 | 10,436 | 5 / 8 / 38 | S2 |
| Monocytes SOD2+ | 162 | 208 | 2,051 | 3 / 4 / 11 | S2 |

### 2.3 Traps everyone must know

1. **The other 50 labels are capped** (≤ 1,915 cells per label per condition). Their per-cell expression is valid; their abundance across conditions is not.
2. **Inflammatory monocytes and CXCL9/10+ macrophages barely exist in healthy tissue** (3–5 healthy donors). No within-label healthy-vs-inflamed DE for them; their expansion is the disease signal (S2).
3. **Batch:** Discovery has no healthy `chip-b` donors. Check the design matrix before fitting; use `chip_version` as a covariate (`NA` as its own level) and run a `chip-g`-only check.
4. **Covariates to compute yourself:** detected genes per cell and % mito, from `X`. Treatment and smoking are not available.
5. **Blind spots of focus-cell DE:** TNF (mostly CD4+ CXCR6+ T cells, also CXCL9/10+ and CD163-hi macrophages), IL23R (ILCs, T cells), TNFSF15/TL1A (epithelium), MADCAM1 (endothelium), IL23A/IL12B (barely detected). S4 and S5 must bring these in.
6. **"Percent detected" trap:** in a pseudobulk table the non-zero fraction is a fraction of *donors* (≈1 for most genes). Detection rate must be computed per *cell*.
7. **Signals already seen:** OSMR up in inflamed fibroblasts (31% → 51% of cells, both cohorts); its ligand OSM up in S100A8/9+ monocytes (4% → 15%); IL1B up in monocytes (24% → 42%) with IL1R1 on 67% of inflamed fibroblasts; CXCL9, FCGR1A, FCGR3A up in macrophages.

### 2.4 External data

| Source | Used for | Status |
|---|---|---|
| Open Targets Platform (GraphQL, release 26.09) | S5 genetic scores; S6 drugs tested in IBD and their targets | Batuhan has a pull (10,778 genes); push to repo. Use `MONDO_0005265` (IBD), `MONDO_0005011` (CD), `MONDO_0005101` (UC). `disease.drugAndClinicalCandidates` replaces `knownDrugs`; targets under `drug.mechanismsOfAction.rows[].targets`; use `maximumClinicalStage` (no `isApproved`) |
| IBD GWAS (de Lange 2017, GCST004131/2/3; IIBDGC fine-mapping) | S5 support | To fetch |
| OmniPath/CellPhoneDB consensus (ships with `liana`) | S4 ligand–receptor pairs | `pip install liana` |
| HGNC/Ensembl biotypes, DepMap common essentials | Filters | To fetch |
| STRING v12 | S7 (optional) | 83 MB |
| Atlas authors' code `andersonlab/sc_ti_atlas` @ `33711e1` | Baseline replica settings | Read only |
| `resources/*.csv` (old trial mappings) | **Do not use as-is**: they merge different drugs and lose phase/indication pairing | Rebuild from Open Targets rows |

**Rule:** the brief says "how you get there is up to you", so we use external data and say so openly. Until staff confirm (§11), always also produce the atlas-only ranking.

---

## 3. What makes a good target for us

A gene ranks high when several independent lines agree:

| Question | Module |
|---|---|
| Does it change in disease in fibroblasts or macrophages, consistently across both cohorts? | S1 |
| Does it mark the inflammatory monocyte/macrophage states that expand in inflamed tissue? | S2 |
| Is it a ligand or receptor on a signalling line into or out of the focus cells that strengthens in disease? | S4 |
| Is it genetically linked to IBD? | S5 |
| Has a drug against it been tested or approved in IBD? | S6 |
| If we delete it from an inflamed cell, does Geneformer place the cell closer to healthy, more than a comparable random gene? | S3 |

…and it passes the filters (§5).

Why DE alone is not enough:

| | Knockout moves cells to healthy | Knockout does nothing |
|---|---|---|
| **DE high** | Strongest candidate | Probably a consequence (a marker or stress gene) |
| **DE low** | A target DE missed (receptors, hubs) | Drop |

---

## 4. Evidence modules

Every module writes one file `results/sX_*.csv` with at least `ensembl_id, symbol, score, direction, context, status`. Settings are fixed before we look at any evaluation. Modules do not read each other's outputs except S3 (shortlist) and S7 (signatures).

### S1. Donor-level differential expression · Batuhan · must have

- **Contexts:** Fibroblasts, Macrophages CD163-lo, CD163-hi, ITGA4+, each separately.
- **Pseudobulk:** sum raw counts per donor × label; keep donor-labels with ≥ 10 cells; skip a contrast with < 10 donors per arm.
- **Genes:** protein-coding, detected in ≥ 5% of cells in that context, ≥ 10 counts in at least as many donors as the smaller arm.
- **Model:** PyDESeq2, `~ n_genes_mean + sex + age_binned_10 + chip_version + condition`, fitted in Discovery and Replication separately. Main contrast: CD_inflamed vs Healthy. Check the design matrix first (chip-b trap).
- **Combine the cohorts:** inverse-variance weighted mean of the two unshrunk log2FCs (weights 1/SE²), z = combined / combined SE, then BH within context.
- **Score:** `|combined log2FC| × min(10, −log10 q)`, ×0.5 if the cohorts disagree in direction or only one cohort was testable. Store `direction` (up/down) separately. Up and down genes both count.
- **Remove from S1:** Batuhan's 246 ambient/junk flags for that context.
- **Status:** Batuhan already ran PyDESeq2 (114 fibroblast and 806 macrophage genes replicate). Push the script and `de_summary.csv`; reuse it and add the cohort combination rather than rerunning from scratch.
- **Fallback** if PyDESeq2 breaks: donor-level log-CPM Welch t-test + BH, labelled.

### S2. Inflammatory myeloid states · Batuhan · must have

- **Expansion:** per donor, the share of S100A8/9+ monocytes, SOD2+ monocytes and CXCL9/10+ macrophages among all macrophages + monocytes (zero counts included). Inflamed vs healthy donors, Wilcoxon test, effect = difference in mean share.
- **Markers:** for each expanding state, paired pseudobulk DE of the state vs resident CD163-hi/lo macrophages in the same donors (`~ donor + state`), needing ≥ 10 paired donors; otherwise mark exploratory.
- **Score:** expansion effect × marker log2FC × capped significance, best state per gene. Brings in IL1B, OSM, TREM1-type genes.
- **Why it matters:** monocyte recruitment and turnover in the inflamed gut is a valid target mechanism (organisers confirmed). Caveat for the rationale: a marker can label a state without driving it.

### S4. Ligand–receptor communication · Seoyeon · must have

- **Pairs:** OmniPath/CellPhoneDB consensus from `liana`.
- **Directions:** senders = all 57 labels → receivers = the 7 focus labels; and focus labels → all 57. This is how TNF, TNFSF15, MADCAM1 and OSM→OSMR enter the list. Capped labels are fine here (we use per-cell expression, not abundance).
- **Pair score per donor:** `sqrt(ligand mean log-CP10k in sender × receptor mean log-CP10k in receiver)`. Complexes: every subunit detected in ≥ 5% of cells, complex expression = lowest subunit.
- **Disease change:** inflamed minus healthy across donors with both cell types (≥ 10 donors per arm), donor-level Wilcoxon, BH. Score = positive difference × min(10, −log10 q).
- **Gene score:** each ligand and receptor takes its best pair; keep `lr_best_pair`.
- **Optional:** LIANA `rank_aggregate` as a consistency check. Note in the rationale that co-expression shows potential signalling, not binding.

### S5. Genetics · Dae · must have (if allowed)

- Open Targets **`genetic_association` datatype only**, max of CD and IBD scores. Plus a flag for IBD GWAS fine-mapped genes.
- **Never use the Open Targets overall score**: it contains drug evidence and would double-count S6.
- Optional small column: `animal_model` datatype.

### S6. Clinical precedence · Batuhan (moved from Dae to balance load) · must have (if allowed)

- One row per drug × target × indication × stage from Open Targets `drugAndClinicalCandidates` (~298 targets before cleaning).
- **Clean:** drop symptom-only drugs (opioid/GABA receptors, sodium channels, antispasmodics, analgesics, thalidomide machinery, allopurinol, tirzepatide, etc.); keep stage and target from the *same* record; prefer drugs with ≤ 3 targets; do not credit every target of a promiscuous drug.

| Best record for the gene | S6 score |
|---|---|
| Approved for CD or UC | 1.0 |
| Phase 3 | 0.8 |
| Phase 2 | 0.6 |
| Phase 1 | 0.4 |
| Stopped for lack of efficacy | half the score of the stage it reached (e.g. failed phase 2 = 0.3) |
| Blockade **worsened** IBD (IL17A, IL17RA) | Removed from the ranking (stays in the evidence table) |

- **Why failures are kept:** trial phase is not proof of efficacy, but the hidden list is built from clinical evidence and probably includes tested targets. A failed drug is not always a failed target (dose, selectivity, population).
- Write the cleaned table early: the "worsened" list must exist before the S3 shortlist is made.

### S3. Geneformer in silico knockout · Pat · must have for model-use points

**Idea:** set one gene to 0 in copies of inflamed cells, re-embed with Geneformer on Helical, and measure whether the cells move toward healthy cells of the same type more than when a comparable random gene is deleted. Inference only: Helical embeds, we edit and score locally.

- **Model:** Geneformer `gf-12L-38M-i4096` (reads raw counts + Ensembl IDs, 4,096-gene window, cheapest with that window). No other models unless everything else is done.
- **Contexts (2):** Fibroblasts → healthy fibroblasts; Macrophages ITGA4+ → healthy ITGA4+. Add CD163-lo only if budget allows. **No monocyte or CXCL9/10+ contexts:** their only healthy reference is a different cell type, which conflicts with the identity check.
- **Shortlist (30–50 genes, pilot 20):** fixed quotas from S1, S2, S4 and S5 (not from S6), after filters and after removing "worsened" targets; each gene detected in ≥ 10% of inflamed cells of the context. Include 2–3 positive controls expressed there (e.g. OSMR, IL1R1 in fibroblasts) and 2–3 "marker-only" controls (top DE genes with no target evidence) to show what a pure marker does.
- **File per run:** columns `cell_id, donor, context, role, gene_edited, row_index`, roles:
  - reference: ~300 healthy cells per context, ≤ 10 per donor;
  - control: ~150 inflamed cells per context, donor-balanced;
  - knockout: copies of the controls with gene g = 0, one block per gene;
  - null: 10 random genes per tested gene, **matched on both expression level and DE effect size**, knocked out the same way (expression-only matching would let any DE gene look like a hit);
  - duplicate: a few unedited copies, to measure run noise.
- **One metric:** movement along the disease axis, from the inflamed centroid to the healthy centroid (centroids = mean of per-donor means). Gene score = z of its shift against its own nulls, averaged within donor then across donors.
- **Gates, fixed now:**
  1. The embedding separates inflamed from healthy in that context: donor-grouped CV AUROC ≥ 0.65 (logistic regression on control vs reference). Otherwise S3 is annotation only for that context.
  2. Rows in = rows out, order kept, duplicates agree.
  3. ≥ 95% of knocked-out cells still classify as their own cell type.
  4. A gene passes only if z ≥ 2 and the donor-bootstrap lower bound is > 0.
- **PCA comparison:** run the same knockouts through PCA on log-normalised counts (free, local). If Geneformer adds nothing, say so.
- **Run order:** (1) 100-row round trip; (2) pilot: 1 context, 20 genes, ~1,000 cells; (3) full run only if the pilot passes the gates and the quote fits.
- **Budget:** 5 free credits each (20 total) plus the coupon. Always get the quote and agree in the team chat before approving. Projects are per account; whoever runs a job uploads their own data.
- **How to describe it:** "a Geneformer-predicted shift toward a healthy-like embedding", not "a simulated treatment".

### S7. Network features (PATH) · Pat (during Helical waits) · needed for approach B

- **Network:** STRING v12, **experimental and database channels only** (text-mining edges come from papers and favour well-studied genes), combined score ≥ 0.7, mapped to Ensembl IDs. Remove ribosomal and respiratory-chain hubs first.
- **Disease signatures (fixed sizes):** top 200 S1 fibroblast genes, top 200 S1 macrophage genes (pooled best context), top 200 S2 marker genes, top 200 S5 genes.
- **Features per gene:** degree and PageRank; for each signature, fraction of neighbours in it, mean shortest-path distance to it, distance to its nearest member. **Leave the gene itself out** of every signature when computing its own features.
- **For the held-out test (§8.3):** write a function that rebuilds the signatures without a given set of genes, so the fold's genes can be removed.
- **Purpose:** reach targets that barely move in our data but sit next to disease genes (TNF, TL1A), which is what PATH found most predictive.
- Output: `results/s7_net.csv` (one column per feature) plus `s7_score` = mean percentile of the "fraction of neighbours" features, used only if B or D wins.

### Not doing (unless everything else is finished)

Random forests or model sweeps for B, scGPT / larger Geneformer, PerturbGen, fibroblast sub-clustering, pathway/TF activity, monocyte within-label DE, DE in non-focus cell types, manual curation of trial outcomes.

---

## 5. Filters ("avoiding certain genes")

Applied to the ranking only. Model inputs keep every gene. Every removed gene gets a reason in `results/exclusions.csv` (Seoyeon).

| Rule | Action | Examples |
|---|---|---|
| Not protein-coding | Remove | MALAT1, NEAT1, AL627309.1, LINC… |
| Mitochondrial-encoded | Remove | MT-ND1, MT-CO1 |
| Ribosomal proteins (curated list, not a prefix regex) | Remove | RPL11, RPS8, MRPL20 (keep RPS6KA1, a kinase) |
| Immunoglobulin and TCR segments (curated) | Remove | IGKC, IGHG1, TRBC1 (keep IGF1R) |
| Haemoglobin | Remove | HBB, HBA1 |
| Technical sex markers | Remove | XIST, RPS4Y1, DDX3Y |
| Blockade worsened IBD | Remove | IL17A, IL17RA |
| Stress, cell cycle, histones, housekeeping | ×0.5 | HSPA1A, FOS, JUN, MKI67, ACTB, GAPDH, B2M |
| DepMap common essentials | ×0.3 unless S5 or S6 evidence | POLR2A, PSMA1 |
| Ambient RNA (Batuhan's 246 flags) | Removed from S1 in that context only | TFF3, CLCA1 in fibroblasts |
| Duplicate symbols (`-1` suffix) | Resolve by Ensembl ID | RGS5 / RGS5-1 |

Apply only the strongest down-weight a gene qualifies for, not several. The atlas authors' 619-gene QC list (`data/data-variable_gene_filter.tsv`) is a starting point but includes IGF1R and RPS6KA1; check by eye.

---

## 6. Ranking: four approaches, one winner

### 6.1 The four approaches

All approaches read the same merged gene table, so building them in parallel costs little. Each produces a full ranking of every eligible gene. We pick the winner at the end with the fixed test in §8.3, never by taste and never by leaderboard feedback.

First, for every approach: per module and context, convert scores to percentiles (0–1) over the genes tested (missing = 0 with a `status` flag); per gene and module, keep the best context (record which).

| Approach | Idea | How the score is built | Needs | Owner |
|---|---|---|---|---|
| **A. Weighted** (default) | Hand-set weights over all evidence | `Σ weight × percentile / Σ weights of modules that ran`, weights below | S1, S2, S4, S5, S6 | Dae |
| **B. Learned (PATH)** | A model learns how much each kind of evidence predicts "is an IBD target"; clinical evidence added back on top | `0.85 × learned percentile + 0.15 × S6 percentile` (§6.5) | S1, S2, S4, S5, S7, S6 labels | Dae |
| **C. Atlas-only** | Fallback if disease databases are forbidden | A with S5 = S6 = 0 (weights renormalise) | S1, S2, S4 | Dae |
| **D. Blend** | Average of A and B | `0.5 × A percentile + 0.5 × B percentile` | A and B | Dae |

Weights for A (fixed now):

| Module | Weight |
|---|---|
| S1 DE | 0.20 |
| S2 myeloid states | 0.10 |
| S4 ligand–receptor | 0.15 |
| S5 genetics | 0.25 |
| S6 clinical | 0.15 |

**Applied to every approach, in this order:** §5 removals and down-weights → S3 bonus (§6.2) → diversity pass (§6.4) → tie-break by Ensembl ID.

**Which approach goes into which submission:**

- **Submission 1 (Saturday 20:00):** A (or C if staff forbid disease databases). B needs S7 and training, which will not be ready.
- **Submission 2 (Sunday 11:00):** the winner of the §8.3 test among A, B, D (or C if databases are forbidden; B and D then cannot be built, because their labels come from clinical data).

### 6.2 S3 bonus (Submission 2, any approach)

`+ 0.15 × S3 percentile`, only for genes that passed all S3 gates. Untested and failed genes get no bonus and no penalty. S3 is **never** a feature inside approach B: the tested genes were chosen by the other modules, so "was tested" would itself look predictive.

### 6.3 Merged gene table

`results/gene_table.csv`, built only by `80_merge.py`. One row per gene; columns come from the module files:

`ensembl_id, symbol, protein_coding, exclude_reason, downweight_reason,`
`s1_score, s1_direction, s1_context, s1_cohorts_agree,`
`s2_score, s2_state,`
`s4_score, s4_best_pair, s4_role,`
`s5_score, s5_gwas_finemapped,`
`s6_score, s6_best_drug, s6_stage, s6_status,`
`s3_z, s3_context, s3_pass, s3_status,`
`s7_score, learned_score, score_A, score_B, score_C, score_D, final_score, rank, mechanism`

(The individual S7 features live in `results/s7_net.csv` and are read directly by approach B.)

### 6.4 Diversity pass (functional score)

Seoyeon tags each of the top ~300 genes with one mechanism (Reactome/Hallmark + hand check). Walk down the ranking, cap any mechanism at 25 genes, and make sure every mechanism with credible candidates has ≥ 3. Keep both the raw and diversified top 100.

**Mechanism panel:** TNF signalling · IL-23/Th17 · JAK–STAT and cytokine receptors · IL-1/inflammasome · OSM/stromal activation · leukocyte and monocyte trafficking (integrins, chemokines, S1P, CCR2) · microbe sensing and autophagy (NOD2, ATG16L1, IRGM, TLRs) · epithelial barrier · interferon response · fibrosis and remodelling (IL11, TGF-β, MMPs) · regulatory/IL-10 axis · TL1A/DR3.

### 6.5 Approach B in detail (PATH, Baltušytė et al. 2026)

1. **Labels.** Positives = cleaned S6 targets at phase ≥ 2 or approved, expressed in ≥ 5% of cells of at least one focus label (drops neuronal symptom targets). Each positive gets a `mechanism` group (same panel as §6.4). Everything else = unlabelled background, not "negative".
2. **Features (all percentiles from the gene table):** S1 (best context + per-context), S2, S4, S5, and S7 network features. **Not allowed as features:** S3, S6 score, druggability, Open Targets overall score, anything derived from drug data.
3. **Model.** Logistic regression (L2, standardised features), the main model because its weights can be read and quoted in the rationale. One gradient-boosting model with default settings as a check only. No random forest, no tuning sweeps: with ~100 positives in ~20 mechanisms that is tuning to noise.
4. **Positive–unlabelled bagging.** 50 rounds: each round trains on all positives vs a random sample of 5× as many background genes; every gene's score = mean prediction over the rounds in which it was not used for training.
5. **Out-of-fold scores for positives.** 5 folds grouped by mechanism: each positive is scored by models that never saw its mechanism.
6. **Learned percentile → B.** `B = 0.85 × learned percentile + 0.15 × S6 percentile`. S6 is added back so known targets are not pushed below look-alikes.
7. **Report:** the logistic-regression weights per feature (this is the "learned ranking logic" for the rationale) and the top 20 genes with no clinical history.

---

## 7. Pipeline

```
00_prep.py        gene map (Ensembl ↔ symbol, biotype), QC covariates, donor×label pseudobulk,
                  per-cell detection rates                                → data/derived/
10_de.py          S1                                                      → results/s1_de.csv
11_baseline.py    plain DE replica (§8.1)                                 → results/baseline_top100.csv
20_expansion.py   S2                                                      → results/s2_expansion.csv
40_lr.py          S4                                                      → results/s4_lr.csv
50_genetics.py    S5                                                      → results/s5_gen.csv
60_clinical.py    S6                                                      → results/s6_clin.csv
65_exclusions.py  filters (§5)                                            → results/exclusions.csv
30_fm_build.py    S3 file → Helical embed → 31_fm_score.py                → results/s3_fm.csv
70_network.py     S7 network features                                     → results/s7_net.csv
80_merge.py       join everything                                         → results/gene_table.csv
85_learned.py     approach B (PU-bagged logistic regression)              → results/learned.csv
90_rank.py        approaches A, B, C, D → filters → S3 bonus → diversity  → results/rank_{A,B,C,D}.csv
                  degree-only control (§8.3)                              → results/rank_degree.csv
95_evaluate.py    checks §8.2 + held-out test and decision rule §8.3      → results/eval.json
                  copies the winner                                       → results/top100.csv
99_export.py      100 rows, ranks 1–100, unique genes, no blanks, header rank,gene
```

Scripts live in `pipeline/`, run with `.venv/bin/python pipeline/<script>.py`. Each reads only its inputs and writes only its outputs. Random seed 20261128. Commit code and small CSVs; keep the atlas and embeddings out of git.

---

## 8. Checks before each submission

We get no useful leaderboard feedback, so these are our only guide.

### 8.1 Baseline replica

`11_baseline.py`: pseudobulk DE, CD vs Healthy per focus label, `~ n_genes + sex + age + condition`, genes with mean CP10k ≥ 1, up-regulated genes ranked by padj then log2FC, merged across labels by best rank, no filters. Never submitted; everything is compared against it.

### 8.2 The checks

| Check | Pass |
|---|---|
| Export valid | 100 unique genes, ranks 1–100, header `rank,gene` |
| Junk count | 0 genes that §5 would remove |
| Positive controls: TNF, IL23A, IL12B, IL23R, ITGA4, ITGB7, MADCAM1, JAK1, TYK2, S1PR1, TNFSF15, OSM, OSMR, IL1B | Most in our top 100, all far higher than in the baseline; if all are below 500, a weight is wrong |
| Atlas-only positive controls | How many of the list above the atlas-only ranking still reaches; this is our honest, non-circular number |
| Proxy Hits@100 and AP@100 (proxy = cleaned S6 targets at phase ≥ 2 + strong S5 genes) | Reported, but circular: S5/S6 are built from the same evidence |
| Difference from baseline | Clearly different list, not a reshuffle |
| Mechanism coverage | ≥ 8 of 12 panel mechanisms with ≥ 3 genes |
| Cohort stability | Rank correlation of an expression-only ranking built on Discovery vs Replication |
| S3 (Submission 2) | AUROC gate, null margins, identity check, marker-only controls, PCA comparison |

### 8.3 Choosing the winning approach (fixed now, run Sunday 08:30)

The same test for A, B, C and D, so the comparison is fair. Two **control rankings** go through the same test but are never submitted:

- **Baseline replica** (§8.1): what plain DE achieves.
- **Degree-only:** every eligible gene ranked by its number of STRING connections (same network and filters as S7), nothing else. Network methods are known to partly learn "well studied" (drug targets have many known interactions). If B cannot beat this, its network features are mostly study bias.

1. **Held-out mechanism recovery (main number).** Split the B positives into 5 folds by mechanism. For each fold: blank S5 and S6 for that fold's genes, remove them from the S7 signatures and from B's training labels, rebuild every approach, and record how many of the fold's genes land in the top 100 and their median rank. Sum over folds.
2. **Positive controls** (§8.2 list): median rank in each approach.
3. **Hard requirements:** junk count 0, mechanism coverage ≥ 8 of 12, valid export.

**Decision rule:**

- Drop any approach that fails a hard requirement.
- Drop B and D if B does not recover **at least 3 more held-out genes than the degree-only control**.
- B or D replaces A only if it recovers **at least 3 more held-out genes** than A (summed over the 5 folds) **and** its positive-control median rank is not worse than A's by more than 10 places.
- If B and D both qualify, take the one with more held-out recovery; on a tie, take D (less extreme).
- Otherwise A wins. Ties always go to the simpler approach (A > D > B).
- Write the numbers for every approach into `results/eval.json` and one line in the rationale ("we compared hand-set and learned weighting; X won on held-out targets").

**Also report:** the two controls' numbers, and A + S3 vs A without S3, to show what Geneformer added.

---

## 9. Team, timeline, submissions

### 9.1 Roles

| Person | Owns | Files |
|---|---|---|
| **Batuhan** (expression + clinical) | S1, baseline replica, S2, S6 cleaning, push existing DE and Open Targets data | `s1_de`, `baseline_top100`, `s2_expansion`, `s6_clin` |
| **Pat** (foundation model + network) | Helical account and credits, S3 build → embed → score, PCA control, gates; S7 network features while Helical jobs run | `s3_fm`, `s7_net` |
| **Seoyeon** (communication + biology) | S4, exclusion table, mechanism tags (also used as B's fold groups), diversity pass, rationale and example target | `s4_lr`, `exclusions`, `mechanism` |
| **Dae** (evidence + ranking) | S5, merge, approaches A–D, held-out test, export | `s5_gen`, `gene_table`, `learned`, `rank_*`, `top100`, `eval` |

Swap freely, but one owner per file.

### 9.2 Timeline

**Saturday 28 November**

- [ ] **16:45** Agree this plan. Ask staff the §11 questions. Batuhan pushes DE + Open Targets data.
- [ ] **17:00–18:00** In parallel: S1 cohort combination + baseline (Batuhan); S5 (Dae); S6 cleaning (Batuhan, after S1); S4 + exclusions (Seoyeon); Helical round trip + pilot file with reference/control cells (Pat).
- [ ] **18:00** First merge + rankings A and C. S3 pilot shortlist (20 genes, fibroblasts) to Pat; pilot submitted. Pat starts S7 while it runs.
- [ ] **18:30** S2 in. Checks (§8.2). Mechanism tags + diversity. Rationale draft.
- [ ] **19:30** Final checks; export validated.
- [ ] **20:00 Submission 1:** approach A with filters and diversity, full rationale. C instead if staff said no to disease databases.
- [ ] **Evening:** if the pilot passes its gates, Pat sends the full S3 run (2 contexts, 30–50 genes; quote agreed in chat). Pat finishes S7; Dae builds B and D and the held-out test harness (§8.3).

**Sunday 29 November**

- [ ] **08:30** S3 scored. Run the §8.3 test on A, B, C, D (each + S3 bonus).
- [ ] **09:30** Apply the decision rule; **freeze**.
- [ ] **10:30** Final rationale with the S3 result and example target.
- [ ] **11:00 Submission 2** (one hour of margin).

### 9.3 What each submission is

- **Submission 1:** approach A, the strongest list we can build without the foundation model or training, with a complete rationale. It must stand on its own because feedback may never come.
- **Submission 2:** the §8.3 winner (A, B or D) + S3 bonus for gated genes. If S3 fails its gates, no bonus, and the rationale reports S3 honestly as exploratory. If B and D do not beat A by the rule, Submission 2 is A + S3. Never drop evidence that made Submission 1 work.

---

## 10. Rationale template (≈ half a page)

1. **Data use:** IBDverse terminal ileum, 343 donors, two cohorts. Donor-level pseudobulk DE in fibroblasts and three macrophage subtypes, combined across cohorts; expansion of inflammatory monocyte and macrophage states (monocyte recruitment into the inflamed ileum); ligand–receptor signalling between all 57 cell types and the focus cells.
2. **Model use:** Geneformer in silico knockout on Helical in fibroblasts and ITGA4+ macrophages. Gene removed from inflamed cells, scored by shift toward healthy cells of the same type against nulls matched on expression and disease change, with identity, marker-only and PCA controls. State the AUROC and how many genes passed.
3. **Ranking logic:** four rankings built in parallel: hand-weighted evidence, a PATH-style model trained on known IBD targets using expression, signalling, genetics and protein-network features, an atlas-only version, and a blend. A held-out test, fixed in advance, picked the one we submit; quote the numbers and the learned feature weights. Genetics and clinical precedence used openly; diversity across 12 mechanisms.
4. **Genes avoided:** non-coding, ribosomal/mitochondrial, immunoglobulin/TCR, haemoglobin, technical sex markers, ambient and stress genes; essentials down-weighted; IL17A/IL17RA removed because blocking them worsened Crohn's; failed-trial targets kept but down-weighted, because a failed drug is not always a failed target.
5. **Example target: OSMR.** Up in inflamed fibroblasts in both cohorts; its ligand OSM rises in expanding inflammatory monocytes, a monocyte → fibroblast loop linked to anti-TNF non-response; state the S3 result. Say honestly that vixarelimab (anti-OSMRβ) stopped for futility in UC, and why Crohn's fibroblast biology may differ. Swap for a stronger example if S3 points elsewhere.

---

## 11. Decisions, open questions, risks

### Decided

| Question | Decision | Why |
|---|---|---|
| Use external genetics and clinical data? | Yes, openly; atlas-only ranking always built as a fallback | Hidden list is built from that evidence; organisers have not yet confirmed |
| Cell types for targets | Any; monocytes allowed | Organisers: scored per gene, not per cell type |
| Tune on leaderboard? | No | Only 1–5 is shown; detailed scores come privately and maybe late |
| Failed-efficacy targets | Kept at half their stage score | Likely on the hidden list; failed drug ≠ failed target |
| Worsened-IBD targets | Removed (IL17A, IL17RA) | Strong human evidence against inhibition |
| UC-only approvals | Full score | The brief is Crohn's/IBD; UC drugs (e.g. S1P modulators) are IBD evidence |
| Open Targets overall score | Not used | Contains drug evidence; double-counts S6 |
| Druggability as a score | No, annotation only | Otherwise we rank "has a drug" |
| S1 cohorts | Combined by inverse-variance weighting; ×0.5 if directions disagree | More power than requiring significance in both |
| Down-regulated genes | Count, direction stored | Protective genes (IL-10 axis) can be targets |
| S3 scope | Geneformer 38M, 2 contexts, 30–50 genes, one metric, DE-matched nulls | A clean small result beats a noisy big one |
| S3 in the ranking | Bonus for gated genes only | Shortlist was chosen by other modules; untested ≠ failed |
| S4 senders | All 57 labels | Cheap, and reaches TNF, TL1A, MADCAM1 |
| How to combine evidence | Build four rankings (A weighted, B learned/PATH, C atlas-only, D blend) and pick by a fixed held-out test | Hand weights are guesses; learned weights may overfit ~100 positives. Let the data decide, with a rule set before we see results |
| Learned model (B) | Logistic regression with PU bagging; S6 added back at 0.15; S3 never a feature | Readable weights; keeps known targets high; avoids the "was tested" leak |
| S7 network | Planned (needed for B); joins the score only if B or D wins | PATH's strongest features; reaches TNF/TL1A-type genes |
| How much to trust network/PATH methods | Same as any other approach: only what the held-out test shows; must beat a degree-only control | Established method, not state of the art; human genetics is the best-validated predictor of clinical success, and network features partly learn study bias |
| Rejected from FINAL_PLAN2 / reviews | Outcome-only S6 scoring, manual trial curation, narrowed S4, ambiguity-proof direction rules, extra sensitivity analyses | Lower expected score or not feasible by Sunday |

### Ask Helical staff (now)

- [ ] Are disease-association and clinical databases (Open Targets, GWAS Catalog) allowed? If Open Targets is not, is the GWAS Catalog?
- [ ] Exact CSV header and whether symbols or Ensembl IDs are preferred.
- [ ] What exactly is the leaderboard DE baseline?
- [ ] Does "avoiding certain genes" mean technical genes, failed targets, or both?
- [ ] When do the private scores arrive, and are they split by category?
- [ ] Is a rationale required with each submission?
- [ ] Coupon amount and where to redeem it.

### Risks and fallbacks

| Risk | Fallback |
|---|---|
| Staff forbid disease databases | Submit the atlas-only ranking; rationale explains |
| Helical fails, slow, or out of credits | Submission 1 needs no model; pool accounts; fewer genes |
| Geneformer AUROC < 0.65 | S3 is annotation only; report honestly |
| PyDESeq2 breaks | Welch-test fallback within 30 minutes |
| List collapses onto one pathway | Diversity cap |
| B overfits or the held-out test is too noisy | The decision rule keeps A unless B/D clearly win |
| Too few positives or mechanisms for 5 folds (< 30 positives or < 8 mechanisms) | Skip B and D; Submission 2 = A + S3 |
| Time runs out | Drop in this order: D, B, S7, S3 second context, LIANA check. Never drop A, filters or the export check |

---

## 12. Glossary

| Term | Meaning |
|---|---|
| Pseudobulk | Summing raw counts per donor × cell type, so one donor = one sample |
| DE | Differential expression: genes whose level differs between inflamed and healthy |
| Inverse-variance weighting | Averaging two cohort estimates, trusting the more precise one more |
| Embedding | A few hundred numbers a foundation model uses to summarise a cell |
| In silico knockout | Setting a gene to 0 in a copy of a cell and re-embedding it |
| Null gene | A comparable random gene knocked out the same way, to measure how much "any edit" moves a cell |
| Disease axis | The line from the inflamed centroid to the healthy centroid |
| Ligand / receptor | Signal a cell releases / protein on another cell that receives it |
| Percentile fusion | Turning each module's scores into 0–1 ranks and adding them with weights |
| Atlas-only ranking | Our ranking with genetics and clinical evidence switched off |
| PATH | A published method (Baltušytė et al. 2026) that trains a model on known drug targets using network and expression features; our approach B |
| Degree-only control | Ranking genes purely by how many network connections they have; the bar a network method must clear |
| Study bias | Well-researched genes have more recorded interactions and more known roles, so methods can reward fame instead of biology |
| PU bagging | Training on known positives vs repeated random samples of all other genes, treated as "unlabelled" rather than "not a target" |
| Held-out mechanism test | Hide a group of known targets (one mechanism group at a time), rebuild every ranking without their genetics/clinical evidence, and count how many still reach the top 100 |
| Hit | A gene on the hidden answer list |
| AP@100 | Average precision over the top 100; high when hits are near the top |

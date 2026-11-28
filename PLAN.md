# IBD Target Ranker: team plan

Imperial BioHack × Anthropic, Helical track · 28–29 November 2026 · team of four (Batuhan, Dae, Pat, Seoyeon)

This is the one plan for the team. It merges the four plans from every branch (Seoyeon's concept guide, Batuhan's handover plan, Dae's learned-ranking proposal, Pat's reviewed implementation plan) and the organisers' participant brief. You should not need any other document to follow it.

---

## 0. The plan on one page

```
                     IBDverse atlas: 300k cells, 343 donors, Crohn's terminal ileum
                                              │
      ┌──────────────┬───────────────┬────────┴───────┬────────────────┬───────────────┐
      ▼              ▼               ▼                ▼                ▼               ▼
  S1 Donor-level  S2 Expansion    S3 Foundation-   S4 Ligand–       S5 Genetics     S6 Clinical
  DE in fibro +   of inflammatory  model knockout   receptor          (IBD GWAS,      precedence
  macrophages     myeloid states   (Geneformer on   communication     Open Targets    (drugs tested
  (PyDESeq2)      + their markers  Helical)         (any cell → focus genetic score)  in IBD, cleaned)
      │              │               │                │                │               │
      └──────────────┴───────────────┴───────┬────────┴────────────────┴───────────────┘
                                             ▼
                      one shared gene table (one row per gene, one column per signal)
                                             ▼
          filters: protein-coding, technical genes out, failed/harmful targets out, essentials down
                                             ▼
          fusion: weighted percentile score (+ learned ranker as a cross-check) → diversity pass
                                             ▼
          checks: beat DE baseline replica, mechanism-held-out recovery, cohort replication
                                             ▼
                        top-100 CSV (rank,gene) + half-page rationale
```

**The core problem in one sentence:** genes that *change most* in disease (what the DE baseline finds) are not the same as genes whose *blocking would help*; half the score rewards matching a hidden list built from genetic, clinical and experimental evidence, so we must add genetics, cell–cell signalling and a foundation-model "knockout" test on top of DE, and filter out genes that are not real targets.

**Two submissions:** Submission 1 (Saturday ~20:00) = everything except the foundation model. Submission 2 (Sunday ~11:00) = + Geneformer knockout screen + tuned weights. Best score counts.

---

## 1. Goal and scoring (from the organisers' brief)

A pharma company wants new Crohn's/IBD drug targets found fully in silico. We combine Helical's single-cell foundation models with the atlas and submit:

- **A CSV of our top 100 targets**, one row per target: `rank,gene` (gene symbol or Ensembl ID), ranks 1–100.
- **A biological rationale, about half a page.**
- **Two submissions allowed**; the Helical team scores each and the best counts. **Deadline: Sunday 29 Nov, 12:00.** Top 3 on the leaderboard win and present Sunday afternoon.

| Component | Points | What it rewards | What we do about it |
|---|---|---|---|
| Hit recovery: overlap | 35 | How many of our 100 are on the hidden IBD target list (genetic, clinical, experimental evidence) | Genetics and clinical-precedence signals; L–R to reach targets outside focus cells |
| Hit recovery: ranking quality | 15 | Hits placed high; "do you filter for the right targets?" | Strong evidence first; remove technical genes and targets that failed or worsened IBD |
| Functional score | 25 | How well the list covers the biology behind IBD | Diversity pass across a fixed mechanism panel (§7.3) |
| Biological rationale | 25 | Data use, model use, ranking logic, genes avoided, one example target | Template in §10 |
| Baseline | — | A simple differential-expression ranking is on the leaderboard from the start | We must beat it; we build a local replica to compare against (§8.1) |

**Focus cell types:** fibroblasts and macrophages (monocytes are kept in full too). **Models available through the Helical MCP:** single-cell transcriptomics foundation models only.

---

## 2. Data

### 2.1 What we have

`data/IBDverse_TI_atlas_300k_cells.h5ad` (2.2 GB, not in git). Download: `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`. SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a`.

- **300,000 cells × 33,538 genes**, `X` = unnormalised UMI counts (CellBender-processed, integer-valued, stored float32). 91% zeros, sparse CSR. Load in backed mode and pull only the cells you need (`ad.read_h5ad(path, backed="r")`).
- **Source:** IBDverse (Krzak et al., *Nature Genetics* 2026; ArrayExpress E-MTAB-16999), 1.18 M cells from 343 terminal-ileum biopsies, one per donor.
- **Donors:** 232 healthy, 111 Crohn's (64 inflamed, 47 uninflamed). **No ulcerative colitis.** The donor, not the cell, is the unit of replication.
- `var_names` = gene symbols (24 duplicated symbols got a `-1` suffix, e.g. `RGS5-1`); `var["gene_ids"]` = Ensembl IDs (Geneformer needs these). No layers, PCA, UMAP or embeddings are stored.

| `obs` column | Values | Use |
|---|---|---|
| `condition` | `Healthy` / `CD_uninflamed` / `CD_inflamed` | Main comparison |
| `label` | 57 fine cell types | Choose cells |
| `category` | 8 lineages | Coarse filter |
| `individual_id` | 343 donors (1:1 with `sanger_sample_id`) | Pseudobulk unit |
| `cohort` | `Discovery` / `Replication` | Build on one, check on the other |
| `sex`, `age_binned_10` | covariates | DE design |
| `chip_version` | `chip-g`, `chip-b`, literal string `NA` | Batch covariate (there is no `chip-a`) |
| `atlas`, `f2_f1_ratio`, lot columns | — | Do not use (undocumented or mostly `NA`) |

| Cohort | Healthy | CD_uninflamed | CD_inflamed |
|---|---|---|---|
| Discovery donors | 114 | 28 | 29 |
| Replication donors | 118 | 19 | 35 |

### 2.2 Focus cells (69,005, every one kept)

| Label | Healthy | CD_uninfl | CD_infl | Donors with ≥ 20 cells (H/U/I) | How we analyse it |
|---|---|---|---|---|---|
| Fibroblasts | 3,698 | 2,060 | 1,980 | 59 / 22 / 33 | Within-label DE |
| Macrophages CD163-lo | 8,871 | 4,294 | 7,178 | 129 / 40 / 55 | Within-label DE |
| Macrophages CD163-hi | 5,411 | 2,768 | 3,157 | 88 / 36 / 46 | Within-label DE |
| Macrophages ITGA4+ | 3,098 | 2,516 | 6,684 | 38 / 31 / 55 | Within-label DE |
| Macrophages CCL3/4+ CXCL9/10+ | 333 | 169 | 1,871 | 3 / 3 / 12 | Expansion + markers (S2) |
| Monocytes S100A8/9+ | 561 | 1,499 | 10,436 | 5 / 8 / 38 | Expansion + markers (S2) |
| Monocytes SOD2+ | 162 | 208 | 2,051 | 3 / 4 / 11 | Expansion + markers (S2) |

### 2.3 Facts and traps everyone must know

1. **The other 50 labels are capped** (≤ 1,915 cells per label per condition). Their expression per cell is valid; their abundance across conditions is not. Only focus-cell proportions can be compared.
2. **Inflammatory monocytes and CXCL9/10+ macrophages barely exist in healthy tissue** (3–5 healthy donors). Healthy-vs-inflamed DE *within* those labels is not possible; treat the state itself as the disease signal (S2).
3. **Batch:** Discovery has *no* healthy `chip-b` donors. Use `chip_version` as a covariate (`NA` as its own level) and run a `chip-g`-only sensitivity check.
4. **Covariates missing from the pack:** `n_genes_by_counts` and % mito must be computed from `X`; treatment and smoking are unavailable.
5. **Our blind spots.** Several proven targets are mostly expressed outside the focus cells: TNF (CD4+ CXCR6+ T 42%, but also CXCL9/10+ macrophages 30%, CD163-hi 20%, ITGA4+ 16%; only 1–4% in fibroblasts and monocytes), IL23R (ILCs, CD4+ T), TNFSF15/TL1A (epithelium), MADCAM1 (endothelium), IL23A/IL12B (barely detected anywhere). DE in focus cells alone will not find them; S4 and S5 must.
6. **"Percent detected" trap.** In a pseudobulk table the non-zero fraction is a fraction of *donors* (≈ 1 for nearly every gene). The useful detection rate is the fraction of *cells*, computed from the cell-level matrix. About 13,500 genes are detected in > 5% of cells of at least one focus type.
7. **Signals in our data already seen:** OSMR up in inflamed fibroblasts (31% → 51% detection, replicates in both cohorts); its ligand OSM up in S100A8/9+ monocytes (4% → 15%); IL1B up in monocytes (24% → 42%) with IL1R1 on 67% of inflamed fibroblasts; CXCL9, FCGR1A, FCGR3A up in macrophages.

### 2.4 External data we use

| Source | What for | Status |
|---|---|---|
| Open Targets Platform (GraphQL) | Per-datatype IBD/CD scores (genetic association, animal model, literature), and drugs tested in IBD with their targets | Batuhan pulled release 26.09 (10,778 genes) on his laptop; must be pushed to the repo. **IDs changed:** use `MONDO_0005265` (IBD), `MONDO_0005011` (CD), `MONDO_0005101` (UC); `disease.drugAndClinicalCandidates` replaces `knownDrugs`; targets sit under `drug.mechanismsOfAction.rows[].targets`; `isApproved` is gone (use `maximumClinicalStage`) |
| IBD GWAS (de Lange 2017, GCST004131/2/3; IIBDGC fine-mapping) | Genetic evidence | To fetch |
| Ligand–receptor resource (OmniPath/CellPhoneDB consensus, ships with `liana`) | S4 pairs | `pip install liana` |
| STRING v12 (confidence ≥ 0.4–0.7) | Network features (optional S7) | 83 MB download |
| DepMap common essentials, HGNC/Ensembl biotypes | Filters | To fetch |
| Atlas authors' code, `andersonlab/sc_ti_atlas` (pinned `33711e1`) | DE settings for the baseline replica | Read only; do not run their Nextflow pipeline |
| Kong et al. 2023 terminal-ileum data | Optional external validation | On Batuhan's laptop |

**Rule on external data:** the brief says "how you get there is up to you", so we use it, and we say so openly in the rationale. Ask Helical staff once on site whether disease-association/clinical priors are acceptable (§11); if they say no, set the S6 weight to 0 and keep S5 genetics only.

---

## 3. What "a good target" means for us

A gene ranks high if several independent lines say so:

| Question | Signal |
|---|---|
| Is it changed in disease in fibroblasts or macrophages, in both cohorts? | S1 |
| Does it mark the inflammatory myeloid states that expand in inflamed tissue? | S2 |
| If we switch it off in a diseased cell, does the foundation model place the cell closer to healthy, more than a random gene would? | S3 |
| Is it a ligand or receptor on a signalling line into or out of the focus cells that strengthens in disease? | S4 |
| Is it genetically linked to IBD? | S5 |
| Has a drug against it already worked (or been tested) in IBD? | S6 |

…and it passes the filters: protein-coding, not a technical/housekeeping gene, not a target whose blockade failed or worsened IBD.

The four outcomes of DE vs perturbation explain why we need more than DE:

| | Knockout moves cells to healthy | Knockout does nothing |
|---|---|---|
| **DE high** | Strongest candidate | Probably a consequence (marker, stress gene) |
| **DE low** | Candidate DE missed (receptors, hubs) | Drop |

---

## 4. Evidence modules: what to build and try

Each module outputs a table with the **shared schema** (§6.2) and must not depend on another module except where stated. Every module is run with fixed settings decided before we look at the evaluation list.

### S1. Donor-level differential expression (must have, 0 credits)

- **Contexts:** Fibroblasts, Macrophages CD163-lo, CD163-hi, ITGA4+ (each label separately; pooled macrophages only as a sensitivity check).
- **Pseudobulk:** sum raw counts per donor × label; keep groups with ≥ 10 cells (≥ 20 as sensitivity). Need ≥ 10 donors per arm or the contrast is skipped.
- **Genes:** protein-coding, detected in ≥ 5% of cells in that context, ≥ 10 counts in at least the smaller group's donor count.
- **Model:** PyDESeq2, design `~ n_genes_mean + sex + age_binned_10 + chip_version + condition` (`n_genes_mean` = mean detected genes per cell for that donor × label). Contrasts: **CD_inflamed vs Healthy** (main), CD_uninflamed vs Healthy and CD_inflamed vs CD_uninflamed (secondary).
- **Cohorts:** run Discovery and Replication separately. `replicates` = same sign and padj < 0.1 in both.
- **Score:** `|shrunken log2FC| × min(10, −log10 padj)`, keep the sign. Up-regulated genes are the natural inhibition targets; down-regulated genes stay in with direction "activate?" (e.g. IL10-type biology).
- **Fallback** if PyDESeq2 will not install within 30 min: donor-level log-CPM Welch t-test + BH, labelled as unadjusted.
- **Status:** Batuhan already ran a PyDESeq2 version (114 fibroblast and 806 macrophage genes replicate; 246 junk/ambient genes flagged). **First job: push his script and `de_summary.csv` to the repo**, check it matches the settings above, reuse it rather than rerun.

### S2. Expansion of inflammatory myeloid states (high, 0 credits)

- For each donor, the share of S100A8/9+ monocytes, SOD2+ monocytes and CXCL9/10+ macrophages among all retained macrophages + monocytes (donors with zero cells of the state still count if they have macrophages). Compare inflamed vs healthy donors (Wilcoxon or edgeR on counts), bootstrap donors for uncertainty.
- Marker genes of each expanding state: pseudobulk DE of the state vs resident macrophages (CD163-hi/lo) in the same donors.
- **Score:** expansion effect × marker enrichment. Finds IL1B, OSM, TREM1-type genes that within-label DE misses.
- Caveat for the rationale: a marker can identify a state without driving it.

### S3. Foundation-model in silico knockout (must have for model-use points; credits)

**Idea:** set one gene's counts to 0 in copies of inflamed cells, re-embed with a foundation model, and measure whether the cells move toward the healthy cells of the same type, more than when a random expression-matched gene is switched off. This is inference only: the platform embeds, we edit and score locally.

- **Model:** Geneformer `gf-12L-38M-i4096` (main; reads raw counts + Ensembl IDs, 4,096-gene window, cheapest Geneformer with that window). `gf-12L-104M-i4096` if credits allow. scGPT (`scgpt`) as an optional cross-check, never a hard requirement. Skip TranscriptFormer/C2S (20–40× price), Nicheformer (spatial), BulkFormer, mouse and `CLcancer` variants. PerturbGen (`triggerPerturbation`) only as a side experiment: it is trained on LPS-stimulated macrophages and can mask only a fixed 1,856-gene vocabulary.
- **Candidates:** ~100–150 genes from the union of S1, S2, S4 and S5, picked by quota per source (not by known-drug status), each detected in ≥ 10% of the inflamed cells of that context. Use full knockouts (Geneformer reads gene rank; partial knockdowns may not change the input).
- **Contexts and references:** fibroblasts → healthy fibroblasts; ITGA4+ and CD163-lo/hi macrophages → healthy cells of the same label; S100A8/9+ monocytes and CXCL9/10+ macrophages → healthy resident macrophages (state reversal, stated as such).
- **One combined file per model** with columns `cell_id, donor, context, role ∈ {reference, control, knockout, null, duplicate}, gene_edited, row_index`:
  - reference: ~300 healthy cells per context, donor-balanced (≤ 10 per donor);
  - control: ~100–200 inflamed cells per context, donor-balanced;
  - knockout: copies of the controls with gene g = 0, one block per candidate;
  - null: 5–20 expression-matched random genes knocked out the same way;
  - duplicate: a few unedited copies, to measure run noise.
- **Scores (all from the same embeddings, no extra credits):**
  1. **Disease-axis projection** (primary): movement along the line from the inflamed centroid D to the healthy centroid H (centroid = mean of per-donor means).
  2. **Classifier shift:** drop in P(inflamed) from a logistic regression trained on control vs reference embeddings with donor-grouped cross-validation.
  3. Cosine distance to H (simple, reported).
  - Gene score = z-score of the gene's shift against its matched nulls, averaged within donor then across donors.
- **Gates (decide before looking at results):**
  - The embedding must separate inflamed from healthy for that context: donor-grouped CV AUROC ≥ 0.65. Otherwise S3 for that context is annotation only.
  - Row count in = row count out, order preserved, duplicates agree (no hidden sampling noise).
  - Identity check: ≥ 95% of knocked-out cells still classify as their own cell type. A cell that "looks healthier" because it stopped looking like a fibroblast is not a hit.
  - A gene gets S3 credit only if z ≥ 2 and the donor-bootstrap lower bound is > 0.
- **Control comparison:** run the same knockouts through PCA on log-normalised counts. If Geneformer adds nothing over PCA, say so honestly in the rationale.
- **Run order:** (1) 100-row round-trip test; (2) 1,000-cell pilot with 20–30 genes; (3) full screen only if the pilot passes the gates and the live quote fits the budget.
- **Budget:** each of us has 5 free credits (20 total) plus the hackathon coupon (amount unknown). Charges = per-job fee + cells × per-cell price; a 3-context × 150-gene screen is ≈ 150–250k rows ≈ 2–3 credits on 38M. Always get the quote first and agree in the team chat before approving. Projects are per account, so whoever runs a job uploads their own data.

### S4. Ligand–receptor communication (must have, 0 credits)

- **Senders: all 57 labels; receivers: the focus labels** (and focus → any, for ligands the focus cells send). This is how TNF (T cells, macrophages), TNFSF15 (epithelium), MADCAM1 (endothelium) and OSM→OSMR enter the list.
- **Simple score first:** per donor, ligand mean log-CP10k in sender × receptor mean log-CP10k in receiver → geometric mean; then inflamed − healthy across donors (≥ 10 donors per arm, else pooled and marked exploratory). Complexes require every subunit detected in ≥ 5% of cells; complex expression = minimum subunit.
- **Optional:** LIANA `rank_aggregate` per condition for a consensus check; NicheNet-style ligand activity to test whether OSM/IL1B/TNF explain the inflamed-fibroblast programme.
- **Gene score:** for each ligand and receptor, its best differential pair. Note in the rationale that RNA co-expression shows potential signalling, not binding.

### S5. Genetics (must have, 0 credits)

- Open Targets **`genetic_association` datatype score only** for IBD and CD (take the max), plus IBD GWAS fine-mapped genes. Optionally `animal_model` as a separate small column.
- **Do not use the Open Targets overall score**: it includes the `known_drug` datatype, which would double-count S6 and turn the list into "anything with a drug".

### S6. Clinical precedence (high, 0 credits; weight 0 if organisers say no)

- Targets of drugs tested for IBD/CD/UC, one row per drug × target × indication × phase (from Open Targets `drugAndClinicalCandidates`; ~298 targets before cleaning).
- **Clean before use:** keep only drugs that act on the disease (drop symptom drugs: opioid/GABA receptors, sodium channels, antispasmodics, analgesics, thalidomide machinery, allopurinol, tirzepatide, etc.); keep a drug's stage and its selectivity from the *same* record; prefer drugs with ≤ 3 targets.
- **Score:** approved for IBD = 1.0; phase 3 = 0.8; phase 2 = 0.6; phase 1 = 0.4; stopped for lack of efficacy = 0.1 (hand-curated `NO_EFFICACY` list); **worsened IBD = remove** (IL17A, IL17RA).
- **Do not use the old local trial-mapping scripts** (`scripts/trial_targets/`, `scripts/fetch_ot_targets.py`) as-is: they merge different drugs into one (e.g. infliximab listed as an alias of vedolizumab) and lose phase/indication pairing. Rebuild from Open Targets rows directly.

### S7. Network proximity (optional, 0 credits, can start immediately)

- On STRING, for each gene compute: fraction of neighbours in a disease signature, mean and minimum shortest-path distance to the signature, plus PageRank. Signatures: S1 fibroblast genes, S1 macrophage genes, S5 genetics genes.
- Lifts hubs next to the disease genes (TNF, TL1A) even when they barely move. Respiratory-chain and ribosomal hubs must be excluded *before* this step or they float up.

### Deferred unless everything above is done

Inflammatory-fibroblast sub-clustering (IL11+/MMP3+/CHI3L1+ story for the rationale), PROGENy/CollecTRI pathway and TF activity, Geneformer fine-tuning on `condition`, gene-embedding rewiring, PerturbGen.

---

## 5. Filters ("avoiding certain genes")

Applied to the ranking only; model inputs keep every gene. Every removed gene gets a reason in an exclusion table.

| Rule | Action | Examples |
|---|---|---|
| Not protein-coding (lncRNA, unannotated, pseudogenes) | Remove | MALAT1, NEAT1, AL627309.1, LINC… |
| Mitochondrial-encoded | Remove | MT-ND1, MT-CO1 |
| Cytoplasmic and mitochondrial ribosomal proteins | Remove (curated family list, **not** a prefix regex) | RPL11, RPS8, MRPL20 (but keep RPS6KA1, a kinase) |
| Immunoglobulin and TCR genes | Remove (curated; keep IGF1R) | IGKC, IGHG1, TRBC1 |
| Haemoglobin | Remove | HBB, HBA1 |
| Sex-linked | Remove | XIST, RPS4Y1, DDX3Y |
| Targets that worsened IBD | Remove | IL17A, IL17RA |
| Dissociation/stress, cell cycle, histones, housekeeping | Down-weight ×0.5 | HSPA1A, FOS, JUN, MKI67, ACTB, GAPDH, B2M |
| DepMap common essentials | Down-weight ×0.3 unless S5/S6 evidence | POLR2A, PSMA1 |
| Ambient RNA from other cell types (Batuhan's 246 flags) | Remove from S1 | epithelial genes in fibroblasts (TFF3, CLCA1) |
| Duplicate symbols (`-1` suffix) | Map to one canonical Ensembl ID | RGS5 / RGS5-1 |

The atlas authors' 619-gene filter (`data/data-variable_gene_filter.tsv`) is a starting list, but it was built for QC and includes IGF1R and RPS6KA1, so check it by eye before using it.

---

## 6. Ranking

### 6.1 Main rule: weighted percentile score

1. Within each signal and context, convert positive scores to percentiles (0–1) over the genes that were tested. Missing or non-positive = 0, with a `status` flag.
2. Per gene and signal, take the max over contexts (record the winning context).
3. Combine:

| Signal | Weight | Note |
|---|---|---|
| S1 DE (×0.5 if it does not replicate across cohorts) | 0.20 | Fibroblasts and macrophages |
| S2 myeloid expansion markers | 0.10 | |
| S3 foundation-model knockout | 0.15 | Only for genes passing the S3 gates; others get 0, untested genes are not penalised beyond that |
| S4 ligand–receptor | 0.15 | |
| S5 genetics | 0.25 | |
| S6 clinical precedence | 0.15 | 0 if disallowed |
| S7 network | +0.05 bonus | Only if built |

`final = Σ weight × percentile` (divide by the sum of weights of modules that actually ran, so a missing module does not shrink everyone). Then apply the down-weights from §5, then tie-break by Ensembl ID.

Weights are a starting point. They may be changed **once**, after Submission 1, using the leaderboard score and the local evaluation in §8, and the change must be written down with its reason.

### 6.2 Shared gene table (the only interface between people)

One row per gene. Each owner writes only their own columns. File: `results/gene_table.parquet` (or CSV).

`ensembl_id, symbol, protein_coding, exclude_reason, downweight_reason,`
`de_score_fibro, de_score_cd163lo, de_score_cd163hi, de_score_itga4, de_direction, de_replicates,`
`s2_score, s2_state,`
`s3_z, s3_context, s3_pass, s3_status,`
`lr_score, lr_best_pair, lr_role,`
`gen_score, clin_score, clin_best_drug, clin_stage,`
`net_score, learned_score, final_score, rank, mechanism`

### 6.3 Cross-check: learned ranker (Dae)

Train a classifier (logistic regression or gradient boosting, balanced subsampling) to separate known IBD drug targets (cleaned S6 positives, restricted to genes expressed in focus cells to drop neuronal symptom targets) from other genes, using S1–S5 and S7 columns as features.

- **Never** use druggability, `known_drug` or the clinical score itself as features; that just learns "a drug exists".
- Score every gene out-of-fold (5 folds grouped by drug mechanism), so no known target is scored by a model that saw it.
- Use it in Submission 2 only if its out-of-fold AP@100 beats the weighted sum (§8.2). Otherwise it stays a cross-check: where the two disagree, look by hand.

### 6.4 Diversity pass (functional score)

Tag each of the top ~300 genes with one mechanism from the panel below (Reactome/Hallmark membership + hand check). Walk down the ranking and cap any one mechanism at 25 genes; make sure every mechanism with credible candidates has at least 3. Report both the raw and diversified top 100.

**Mechanism panel:** TNF signalling · IL-23/Th17 · JAK–STAT and cytokine receptors · IL-1/innate inflammasome · OSM/stromal activation · leukocyte trafficking (integrins, chemokines, S1P) · microbe sensing and autophagy (NOD2, ATG16L1, IRGM, TLRs) · epithelial barrier · interferon response · fibrosis and tissue remodelling (IL11, TGF-β, MMPs, collagen) · regulatory/IL-10 axis · TL1A/DR3.

---

## 7. Final pipeline

```
data/IBDverse_TI_atlas_300k_cells.h5ad
        │
 00_prep.py         gene map (Ensembl ↔ symbol, biotype), QC covariates, donor×label pseudobulk,
                    per-cell detection rates, exclusion table            → data/derived/
        │
 ├─ 10_de.py          S1  PyDESeq2 per context × cohort                 → results/s1_de.csv
 ├─ 11_baseline.py    plain DE replica (§8.1)                           → results/baseline_top100.csv
 ├─ 20_expansion.py   S2                                                → results/s2_expansion.csv
 ├─ 30_fm_build.py    S3 knockout file + manifest  → Helical upload/embed → 31_fm_score.py → results/s3_fm.csv
 ├─ 40_lr.py          S4                                                → results/s4_lr.csv
 ├─ 50_genetics.py    S5 (Open Targets genetic + GWAS)                  → results/s5_gen.csv
 ├─ 60_clinical.py    S6 (cleaned drug × target rows)                   → results/s6_clin.csv
 └─ 70_network.py     S7 (optional)                                     → results/s7_net.csv
        │
 80_merge.py         join everything into results/gene_table.parquet
 90_rank.py          filters → weighted score → (learned ranker) → diversity → results/top100.csv
 95_evaluate.py      metrics in §8 → results/eval.json
 99_export.py        validate: 100 rows, ranks 1–100, unique genes, no blanks, header rank,gene
```

Scripts live in `pipeline/`; run with `.venv/bin/python pipeline/<script>.py`. Each script reads only its inputs and writes only its outputs, so people work in parallel. Fixed random seed 20261128. Commit code and small result CSVs; keep the atlas and embeddings out of git.

---

## 8. How we evaluate before submitting

We only get two leaderboard reads, so we need a local stand-in.

### 8.1 The baseline to beat

`11_baseline.py` builds a "simple DE" top 100 the way the leaderboard baseline probably does: pseudobulk DE, CD vs Healthy per focus label (the atlas authors' settings: `~ n_genes + sex + age + condition`, genes with mean CP10k ≥ 1), up-regulated genes ranked by padj then log2FC, merged across labels by best rank, **no filters**. Never submit it. We compare every version of our list against it.

### 8.2 Local proxy answer list

The hidden list draws on genetic, clinical and experimental evidence, so our proxy is the union of (a) cleaned IBD drug targets at phase ≥ 2 and (b) strong IBD genetics genes. Keep the tiers separate in reports.

| Metric | Definition |
|---|---|
| Hits@100 | Proxy genes in our top 100 |
| AP@100 | Mean precision at each hit's rank, over min(100, #proxy genes in the universe); rewards hits placed high |
| Mechanism coverage | Mechanisms of the panel (§6.4) with ≥ 3 genes in the top 100 |
| Junk count | Genes in the top 100 that §5 would remove (should be 0) |

**Avoid fooling ourselves:** S5 and S6 are built from the same kind of evidence as the proxy, so a plain Hits@100 is circular. Report it two ways:

1. **Mechanism-held-out recovery (the honest number):** split proxy targets into 5 folds by drug mechanism; for each fold, blank S5/S6 for those genes, rerank, and count how many of the fold the data-driven signals (S1–S4, S7) still pull into the top 100. Use this to judge whether a module or weight change helps.
2. **Plain Hits@100 / AP@100**, for comparison with the baseline.

### 8.3 Comparisons to run (ablations)

Baseline replica · S1 only · S1+S2 · S1+S2+S4 · + S5 · + S6 · + S3 (Submission 2) · learned ranker · each leave-one-signal-out. A module earns its weight only if the held-out recovery or coverage improves.

### 8.4 Other checks

- **Positive controls:** where do TNF, IL23A, IL12B, IL23R, ITGA4, ITGB7, MADCAM1, JAK1, TYK2, S1PR1, TNFSF15, OSM, OSMR, IL1B land? They should move up compared with the baseline. If all sit below rank 500, a weight is wrong.
- **Cohort replication:** rank correlation and top-100 overlap of the expression-only ranking built on Discovery vs Replication; donor bootstrap for rank stability.
- **Difference from baseline:** our top 100 should differ meaningfully from the baseline replica, not just reorder it, and contain zero junk genes.
- **S3 sanity:** AUROC gate, null margins, identity check, PCA comparison (§4 S3).
- Optional external check: do our top genes also move in Kong 2023 inflamed vs non-inflamed ileum?

---

## 9. Team, timeline and submissions

### 9.1 Roles

| Person | Owns | Writes columns |
|---|---|---|
| **Batuhan**: expression | Push existing DE + Open Targets pull; S1, baseline replica, S2, cohort replication, Kong check | `de_*`, `s2_*` |
| **Pat**: foundation model | Helical account and credits, S3 build → upload → embed → score, PCA control, gates | `s3_*` |
| **Seoyeon**: communication and biology | S4 ligand–receptor, exclusion table (§5), mechanism tags and diversity pass, rationale and example target | `lr_*`, `exclude_reason`, `downweight_reason`, `mechanism` |
| **Dae**: evidence, ranking and evaluation | S5, cleaned S6 + `NO_EFFICACY` list, S7 network, `80_merge`/`90_rank`, learned ranker, `95_evaluate`, CSV export | `gen_*`, `clin_*`, `net_score`, `learned_score`, `final_score`, `rank` |

Swap roles freely, but keep one owner per column. Agree the column names in the first 15 minutes.

### 9.2 Timeline

**Saturday 28 November**

- [ ] 12:00–12:30 Agree this plan, the table columns and roles; everyone runs Helical `whoami`; redeem the coupon; ask staff the questions in §11.
- [ ] 12:30 Batuhan pushes DE + Open Targets outputs; Pat runs the 100-row Helical round trip; Dae starts S5/S6/S7 (no dependencies); Seoyeon starts the exclusion table and S4.
- [ ] 14:30 Baseline replica and S1 checked into `results/`; first merged gene table.
- [ ] 16:00 S2 and S4 in; candidate list (~150 genes) handed to Pat; Geneformer pilot (1,000 cells, 20–30 genes) running.
- [ ] 18:00 First ranking + local evaluation (§8); mechanism tags; draft rationale.
- [ ] 19:30 Final checks (100 unique valid genes, zero junk, beats baseline locally).
- [ ] **20:00 Submission 1**: S1+S2+S4+S5+S6 with filters and diversity. No foundation model yet (unless the pilot already passed its gates).
- [ ] Evening: if the pilot passes, approve the full S3 screen (quote agreed in chat); optional scGPT run on a second account.

**Sunday 29 November**

- [ ] 08:30 S3 scores in; learned ranker and ablations rerun.
- [ ] 09:30 Read the Submission-1 leaderboard score; make the single, documented weight change; **freeze**.
- [ ] 10:30 Final rationale with the example target and the S3 result.
- [ ] **11:00 Submission 2** (an hour of margin before 12:00).

### 9.3 What each submission is for

- **Submission 1** is the safe, model-free list: it gets us on the leaderboard and tells us how much genetics/clinical evidence and filtering are worth versus the baseline.
- **Submission 2** adds the foundation model and anything that improved the held-out evaluation. If the model adds nothing, keep it at its gated weight and say so; never drop the evidence that made Submission 1 work.

---

## 10. Rationale template (≈ half a page)

1. **Data use:** IBDverse terminal ileum, 343 donors; donor-level pseudobulk DE in fibroblasts and three macrophage subtypes with cross-cohort replication; inflammatory myeloid expansion; ligand–receptor signalling from all 57 cell types into the focus cells.
2. **Model use:** Geneformer in silico knockout on Helical: inflamed cells with gene g removed, scored by movement toward healthy cells of the same type, against expression-matched null genes, with identity and PCA controls. State the AUROC and how many genes passed.
3. **Ranking logic:** percentile fusion with the weights in §6.1, genetics and clinical precedence included openly; learned-ranker cross-check; diversity across the mechanism panel.
4. **Genes avoided:** non-coding, ribosomal/mitochondrial, immunoglobulin/TCR, haemoglobin, sex-linked, ambient and stress genes; essentials down-weighted; IL17A/IL17RA removed because blocking them worsened Crohn's.
5. **Example target:** OSMR. Up in inflamed fibroblasts in both cohorts; its ligand OSM rises in inflammatory monocytes (the OSM–OSMR loop linked to anti-TNF non-response); state the S3 result. Address honestly that vixarelimab (anti-OSMRβ) stopped for futility in UC, and why Crohn's fibroblast biology may still differ. Swap for a stronger example if S3 points elsewhere.

---

## 11. Decisions and open questions

**Decided in this merge**

| Question | Decision | Why |
|---|---|---|
| Use clinical/drug evidence in the ranking? | Yes, as S6 with weight 0.15, cleaned, and stated openly; set to 0 if organisers object | The hidden list draws on clinical evidence; but S6 alone would make a "known drugs" list and lose the functional and rationale points |
| Open Targets overall score? | Not used | It contains `known_drug`; double-counts S6 |
| Druggability as a score? | No; only used for down-weighting/annotation | Otherwise we rank "has a drug" instead of "matters in IBD" |
| Main model | Geneformer `gf-12L-38M-i4096`; 104M and scGPT optional | Cheapest 4,096-window Geneformer; raw counts + Ensembl IDs fit our data |
| Two-model agreement required? | No | scGPT samples inputs and has a 1,200-gene window; supporting evidence only |
| Fusion method | Weighted percentiles; RRF only as a sensitivity check; learned ranker as a cross-check | Simple, explainable, robust to missing modules |
| Rare inflammatory myeloid states | Expansion + markers vs resident macrophages, not within-label DE | 3–5 healthy donors |
| Batch | `chip_version` covariate, `chip-g`-only sensitivity | No healthy `chip-b` donors in Discovery |
| Replication | Required for full S1 weight (×0.5 otherwise); reported, not tuned on | Strengthens the rationale; we cannot claim an untouched test set |
| Essentials and stress genes | Down-weight, not blanket removal | Some drug targets are broadly expressed |
| Old trial-mapping scripts | Not used; S6 rebuilt from Open Targets rows | They merge distinct drugs and lose provenance |
| Scope | S1–S6 core, S7 optional, everything else deferred | Two days; validation time matters more than more modules |

**Ask Helical staff on site**

- [ ] Is using disease-association and clinical-trial databases (Open Targets) acceptable, or only general resources such as ligand–receptor lists?
- [ ] Exact CSV header (`rank,gene`?) and whether symbols or Ensembl IDs are preferred.
- [ ] What is the leaderboard DE baseline exactly (which cells, contrast, filters)?
- [ ] What does "avoiding certain genes" target: technical genes, failed targets, or both?
- [ ] How long until a submission's score appears?
- [ ] Coupon amount and where it is redeemed.

**Risks and fallbacks**

| Risk | Fallback |
|---|---|
| Helical run fails, queue is slow or credits run out | Submission 1 needs no model; pool accounts; drop to fewer genes/cells per gene |
| Geneformer does not separate inflamed from healthy (AUROC < 0.65) | S3 becomes annotation only; report it honestly; optionally try 104M or scGPT on one context |
| PyDESeq2 install fails | Welch-test fallback within 30 minutes, labelled |
| List collapses onto one pathway | Diversity cap (§6.4) |
| Learned ranker overfits (few positives) | Keep weighted sum; use learned ranker only to flag disagreements |
| Organisers forbid clinical priors | S6 weight 0; lean on S5, S4 and S3 |
| Time runs out | Drop in this order: S7, learned ranker, scGPT, S2 bootstrap, LIANA cross-check. Never drop filters or the export check |

---

## 12. Glossary

| Term | Meaning |
|---|---|
| Pseudobulk | Summing raw counts per donor × cell type so one donor = one sample in DE |
| DE | Differential expression: genes whose level differs between inflamed and healthy |
| Embedding | A few hundred numbers a foundation model uses to summarise a cell |
| In silico knockout | Setting a gene to 0 in a copy of a cell and re-embedding it |
| Null gene | A random gene with similar expression, knocked out the same way, to measure how much "any edit" moves a cell |
| Disease axis | The line from the inflamed centroid to the healthy centroid; we measure movement along it |
| Ligand / receptor | Signal a cell releases / protein on another cell that receives it |
| Percentile fusion | Turning each signal into 0–1 ranks and adding them with weights |
| Hit | A gene on the hidden answer list |
| AP@100 | Average precision over the top 100; high when hits are near the top |

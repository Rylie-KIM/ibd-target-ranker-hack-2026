# IBD Target Ranker: team plan

Imperial BioHack × Anthropic, Helical track · 28–29 November 2026 · Batuhan, Dae, Pat, Seoyeon

The only document we need. If it is not in here, it is not part of the plan. Updated Saturday 28 Nov, ~17:30.

---

## 1. What we are doing

**Deliver:** a CSV of 100 genes (`rank,gene`, ranks 1–100) and a half-page biological rationale. Two submissions, best counts. **Submission 1: Saturday 20:00. Submission 2: Sunday 11:00. Hard deadline Sunday 12:00.**

**Scoring:** 35 hit overlap with a hidden IBD target list (built from genetic, clinical and experimental evidence) · 15 hits ranked high and the right genes filtered out · 25 coverage of IBD biology · 25 rationale. A plain DE ranking is the baseline to beat.

**Confirmed by organisers:**
- Genes are scored as IBD targets **regardless of cell type**. Fibroblasts and macrophages are only the suggested focus; monocyte targets are fine (explain them in the rationale).
- The leaderboard only shows 1–5; real scores come privately, maybe late. **We never tune on leaderboard feedback.**

**The idea in one line:** genes that change most in disease are not the genes whose blocking helps, so we combine atlas evidence (DE, inflammatory cell states, signalling), prior knowledge (genetics, clinical precedence) and network propagation (genes next to disease genes in the protein network) into one gene table, remove non-targets, rank, and add a small, well-controlled Geneformer knockout as our model evidence.

```
                      IBDverse atlas (300k cells, 343 donors)        Open Targets / STRING
                                      │                                     │
         ┌────────────────────────────┼─────────────────┐        ┌──────────┴──────────┐
         ▼                            ▼                 ▼        ▼                     ▼
   ATLAS EVIDENCE              ATLAS EVIDENCE     ATLAS EVIDENCE   PRIOR KNOWLEDGE     PRIOR KNOWLEDGE
   S1 DE (fibro + macro)       S2 myeloid states  S4 signalling    S5 genetics         S6 clinical
         └────────────────────────────┴─────────┬───────┴────────┴──────────┘              │
                                                ▼                                          │
                         S7 network propagation (RWR on STRING, seeds = S1 + S2 + S5 genes) │
                                                ▼                                          │
                                  GENE TABLE (one row per gene)                            │
                                                ▼                                          │
                                  FILTERS (non-targets out)                                │
                                                ▼                                          ▼
                 RANKING LAYER:  A weighted sum (always)   │   B learned model (if it wins the test) + S6 on top
                                                ▼
                   S3 Geneformer deletion on a 20–50 gene shortlist → bonus for genes passing gates
                                                ▼
                                  DIVERSITY PASS → TOP 100
```

**Why this shape:** Geneformer can only test ~20–50 genes (credits), so it runs on a shortlist after the ranking, not as a feature for every gene. Clinical evidence always enters the final score, so known targets are not pushed below look-alikes. Network propagation reaches targets that barely change in our data (TNF, TL1A, MADCAM1). The learned model replaces the weighted sum only if a held-out test says it is better, not because labels exist.

---

## 2. Priorities (agree these, then stick to them)

| Tier | What | When |
|---|---|---|
| **Must** | S1 (reuse Batuhan's DE), S4 simple, S5, S6, filters, ranking A, export check, full rationale | Submission 1, 20:00 |
| **Should** | S2, diversity pass, atlas-only ranking C, S3 pilot (1 context, 20 genes), S7 network propagation | Submission 2 (into Submission 1 if ready) |
| **Could** | S3 second context, learned ranking B (§6) | Only if working by **Sunday 08:30**, otherwise dropped |
| **Not doing** | LIANA, scGPT/other models, PerturbGen, sub-clustering, pathway/TF activity, manual trial curation, extra sensitivity analyses | — |

S4 and S6 carry most of the score and are new code: get them right before anyone touches the Could tier.

---

## 3. Data essentials

`data/IBDverse_TI_atlas_300k_cells.h5ad` (2.2 GB, not in git; download `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`). Load with `ad.read_h5ad(path, backed="r")`.

- 300,000 cells × 33,538 genes, `X` = raw UMI counts. Symbols in `var_names` (duplicates have a `-1` suffix), Ensembl IDs in `var["gene_ids"]`.
- 343 donors, one biopsy each: 232 healthy, 47 CD uninflamed, 64 CD inflamed; two cohorts (Discovery, Replication). **The donor is the unit of replication.** No UC.
- Key `obs`: `condition`, `label` (57 cell types), `individual_id`, `cohort`, `sex`, `age_binned_10`, `chip_version` (`chip-g`/`chip-b`/literal `NA`).

| Focus label | Donors with ≥ 20 cells (healthy / uninfl / infl) | Used in |
|---|---|---|
| Fibroblasts | 59 / 22 / 33 | S1, S3 |
| Macrophages CD163-lo | 129 / 40 / 55 | S1 |
| Macrophages CD163-hi | 88 / 36 / 46 | S1 |
| Macrophages ITGA4+ | 38 / 31 / 55 | S1, S3 second context |
| Macrophages CXCL9/10+, Monocytes S100A8/9+, SOD2+ | 3–5 healthy only | S2 |

**Traps:**
1. The 50 non-focus labels are capped per condition: their expression is usable, their abundance is not.
2. Inflammatory monocytes/CXCL9/10+ macrophages barely exist in healthy tissue: no within-label DE, use S2.
3. Discovery has no healthy `chip-b` donors: `chip_version` as covariate, check the design matrix.
4. Detection rate must be per *cell*, not per donor in a pseudobulk table.
5. TNF, IL23R, TNFSF15, MADCAM1, IL23A/IL12B are mostly outside focus cells: S4 and S5 must bring them in.

**Already seen:** OSMR up in inflamed fibroblasts (both cohorts); OSM up in S100A8/9+ monocytes; IL1B up in monocytes with IL1R1 on inflamed fibroblasts.

**External:** Open Targets 26.09 (Batuhan has it: push it). IDs `MONDO_0005265` IBD, `MONDO_0005011` CD, `MONDO_0005101` UC; drugs via `disease.drugAndClinicalCandidates` → `drug.mechanismsOfAction.rows[].targets`, stage via `maximumClinicalStage`. Ligand–receptor pairs from OmniPath/CellPhoneDB (`pip install liana`, use its resource only). STRING v12 human links + aliases from `stringdb.org` (~83 MB) for S7. Do **not** use the old files in `resources/` or `scripts/trial_targets/`: they merge different drugs.

---

## 4. Evidence modules

Each module writes `results/sX_*.csv` with `ensembl_id, symbol, score, direction, context, status`. Settings are fixed now.

**S1 DE · Batuhan · Must.** Reuse the existing PyDESeq2 run (fibroblasts, CD163-lo, CD163-hi, ITGA4+; pseudobulk per donor × label, ≥ 10 cells; design `~ n_genes_mean + sex + age_binned_10 + chip_version + condition`; CD_inflamed vs Healthy; per cohort). Score = `|log2FC| × min(10, −log10 padj)` from the better-powered cohort, ×0.5 if the cohorts disagree in direction. Up and down genes both count; store direction. Remove Batuhan's 246 ambient flags. *Should:* combine cohorts by inverse-variance weighting instead.

**S2 myeloid states · Batuhan · Should.** Per donor, share of S100A8/9+ monocytes, SOD2+ monocytes and CXCL9/10+ macrophages among all macrophages + monocytes; inflamed vs healthy, Wilcoxon. Markers: pseudobulk DE of each state vs CD163-hi/lo macrophages in the same donors. Score = expansion effect × marker log2FC. Brings in IL1B, OSM, TREM1-type genes.

**S4 ligand–receptor · Seoyeon · Must.** Senders all 57 labels → receivers the focus labels, and the reverse. Per donor: `sqrt(ligand mean log-CP10k × receptor mean log-CP10k)`; complexes use the lowest subunit. Inflamed minus healthy across donors (≥ 10 per arm), Wilcoxon, BH. Each gene takes its best pair. This is how TNF, TNFSF15, MADCAM1 and OSM→OSMR enter.

**S5 genetics · Dae · Must.** Open Targets `genetic_association` datatype only, max of CD and IBD. Never the overall score (it contains drug data).

**S6 clinical · Batuhan · Must.** Drug × target × indication × stage rows from Open Targets. Drop symptom-only drugs (opioid/GABA receptors, sodium channels, antispasmodics, analgesics, etc.); don't credit every target of a drug with > 3 targets.

| Best record | Score |
|---|---|
| Approved for CD or UC | 1.0 |
| Phase 3 / 2 / 1 | 0.8 / 0.6 / 0.4 |
| Stopped for lack of efficacy | half its stage score (failed drug ≠ failed target; likely on the hidden list) |
| Blockade worsened IBD (IL17A, IL17RA) | removed |

**S3 Geneformer knockout · Pat · Should.** Set one gene to 0 in copies of inflamed cells, embed with Geneformer `gf-12L-38M-i4096` on Helical, and measure movement toward healthy cells of the same type versus null genes.
- **Pilot (Should):** fibroblasts only, 20 genes picked from S1/S4/S5 top lists after filters, incl. 2 positive controls (OSMR, IL1R1) and 2 marker-only controls (top DE genes with no target evidence). ~300 healthy reference + ~150 inflamed control cells, ≤ 10 per donor.
- **Nulls:** 10 per gene, matched on expression **and** DE size (otherwise any DE gene looks like a hit).
- **Metric:** shift along the inflamed → healthy centroid axis, as z against the gene's nulls.
- **Gates:** donor-grouped AUROC inflamed vs healthy ≥ 0.65; ≥ 95% of edited cells keep their cell type; pass = z ≥ 2 and donor-bootstrap lower bound > 0.
- Run order: 100-row round trip → pilot → second context (ITGA4+) only if the pilot passes. Get the quote and agree in chat before every paid run.
- Say "Geneformer-predicted shift toward a healthy-like state", not "simulated treatment".

**S7 network propagation · Pat (while Helical jobs run) · Should.** Spread the disease signal over the protein network so that genes next to many disease genes score high, even if their own expression barely changes.
- **Network:** STRING v12 human, **experimental and database evidence only** (text-mining edges favour famous genes), combined score ≥ 0.7, mapped to Ensembl IDs. Remove ribosomal and respiratory-chain hub genes first.
- **Seeds:** top 100 S1 genes (best context), top 50 S2 marker genes, top 100 S5 genes, each weighted by its percentile. For ranking C, seeds come from S1 and S2 only.
- **Method:** random walk with restart (restart probability 0.5), ~20 lines with `networkx`/`scipy`.
- **No self-credit:** split the seeds into 5 groups; run the walk 5 times, each time leaving one group out, and score that group's genes from the run that excluded them. Non-seed genes take the mean of the 5 runs.
- **Hub correction:** repeat with 100 random seed sets of the same size and degree profile; S7 score = z of the real score against these. Without this, RWR mostly rewards highly connected genes.
- **Check before use (§7):** S7 must rank the S6 targets (phase ≥ 2) that are *not* seeds better than a ranking by connection count alone. If not, S7 weight = 0.

---

## 5. Filters ("avoiding certain genes") · Seoyeon

Applied to the ranking only, each with a reason in `results/exclusions.csv`.

- **Remove:** non-protein-coding; mitochondrial-encoded; ribosomal proteins (curated list, keep RPS6KA1); immunoglobulin/TCR segments (keep IGF1R); haemoglobin; technical sex markers (XIST, RPS4Y1, DDX3Y); IL17A, IL17RA.
- **×0.5:** stress, cell cycle, histones, housekeeping (HSPA1A, FOS, JUN, MKI67, ACTB, GAPDH, B2M).
- **×0.3:** DepMap common essentials, unless S5 or S6 evidence.
- Only the strongest down-weight applies. Resolve `-1` duplicates by Ensembl ID.

---

## 6. Ranking · Dae

**A (Must, Submission 1):** per module, convert scores to percentiles (best context per gene), then

`A = (0.20 S1 + 0.10 S2 + 0.15 S4 + 0.25 S5 + 0.15 S6 + 0.10 S7) / sum of weights of modules that ran`

→ filters → S3 bonus → diversity → tie-break by Ensembl ID. Submission 1 runs without S7 if it is not ready; the formula renormalises.

**C atlas-only (Should):** A with S5 = S6 = 0 and S7 seeded from S1 + S2 only. Submit C instead if staff forbid disease databases.

**S3 bonus (Submission 2):** `+0.15 × S3 percentile` for genes passing all gates. Untested genes: no bonus, no penalty.

**Diversity pass (Should, Seoyeon):** tag the top ~300 with one mechanism; cap any mechanism at 25 genes in the top 100. Panel: TNF · IL-23/Th17 · JAK–STAT/cytokine receptors · IL-1/inflammasome · OSM/stromal · leukocyte and monocyte trafficking · microbe sensing/autophagy · epithelial barrier · interferon · fibrosis/remodelling · IL-10 axis · TL1A/DR3.

**B learned model (Could, Dae, only if ready by Sunday 08:30).** Instead of hand-set weights, learn them from known targets.
- Logistic regression (readable weights, quotable in the rationale) on the S1, S2, S4, S5, S7 percentiles. Positives = S6 targets at phase ≥ 2 expressed in focus cells; every other gene is unlabelled background, resampled 50 times. **Never** S3 or S6 as features: S3 covers only the shortlist (so "was tested" would leak), and S6 is the label.
- `B = 0.85 × learned percentile + 0.15 × S6 percentile`, so known targets stay near the top.
- **Use B for Submission 2 only if**, with positives held out in 5 folds by mechanism (their S5/S6 blanked, model retrained), it recovers ≥ 3 more held-out genes in the top 100 than A **and** than a ranking by STRING connection count alone. Otherwise A. The decision is made by this test, not by whether labels exist.

---

## 7. Checks before each submission · Dae

- 100 unique genes, ranks 1–100, header `rank,gene`, no blanks.
- 0 genes that the filters would remove.
- Positive controls (TNF, IL23A, IL12B, IL23R, ITGA4, ITGB7, MADCAM1, JAK1, TYK2, S1PR1, TNFSF15, OSM, OSMR, IL1B): most in our top 100, all far above the baseline. If all are below 500, a weight is wrong.
- Clearly different from the baseline replica (pseudobulk DE CD vs healthy per focus label, up-regulated by padj, no filters).
- ≥ 8 of 12 mechanisms with ≥ 3 genes (once the diversity pass exists).
- S7 (before it gets weight): median rank of non-seed S6 targets under S7 is better than under connection count alone.

---

## 8. Roles and timeline

| Person | Owns |
|---|---|
| **Batuhan** | Push DE + Open Targets data; S1, baseline replica, S6, S2 |
| **Seoyeon** | S4, filters/exclusions, mechanism tags + diversity, rationale |
| **Dae** | S5, merge, ranking A/C, checks, export; B if time |
| **Pat** | Helical, S3 round trip → pilot → second context; S7 network propagation while jobs run |

**Saturday**
- [ ] **17:30** Agree this plan. Ask staff §10 questions. Batuhan pushes data.
- [ ] **17:30–19:00** S1 scores, S6 (Batuhan) · S4, filters (Seoyeon) · S5, merge script (Dae) · Helical round trip, pilot file (Pat).
- [ ] **19:00** First ranking A; checks; rationale draft.
- [ ] **19:45** Export check. **20:00 Submission 1.**
- [ ] **Evening (stop by midnight):** S2, diversity, C (Batuhan, Seoyeon, Dae); S3 pilot run and scoring, S7 network propagation (Pat); Could tier only after these.

**Sunday**
- [ ] **08:30** Hard cut-off: anything not working is dropped. Apply S3 bonus; rerun checks; B decision if built.
- [ ] **09:30** Freeze the list.
- [ ] **10:30** Final rationale. **11:00 Submission 2.**

Submission 2 = Submission 1 + whatever Should/Could items passed their checks. If S3 fails its gates, no bonus, and the rationale says so honestly.

---

## 9. Rationale template (≈ half a page)

1. **Data:** IBDverse terminal ileum, 343 donors, two cohorts; donor-level DE in fibroblasts and macrophages; inflammatory monocyte/macrophage expansion (monocyte recruitment into the inflamed gut); ligand–receptor signalling between all 57 cell types and the focus cells.
2. **Model:** Geneformer in silico knockout on Helical with expression- and DE-matched null genes, identity and marker-only controls; state the AUROC and how many genes passed.
3. **Ranking:** atlas evidence + prior knowledge + network propagation (random walk with restart on STRING, corrected for hub genes, checked against a connection-count control) combined by weighted fusion; genetics and clinical precedence used openly; diversity across 12 mechanisms; (if used) the learned model, its feature weights and the held-out test it passed.
4. **Genes avoided:** non-coding, ribosomal/mitochondrial, Ig/TCR, haemoglobin, sex markers, ambient and stress genes; essentials down-weighted; IL17A/IL17RA removed because blocking them worsened Crohn's; failed-trial targets kept but down-weighted.
5. **Example: OSMR.** Up in inflamed fibroblasts in both cohorts; ligand OSM from expanding inflammatory monocytes; loop linked to anti-TNF non-response; S3 result; honest note that vixarelimab (anti-OSMRβ) stopped for futility in UC.

---

## 10. Open questions for staff (ask now)

- [ ] Are Open Targets / GWAS / clinical-trial databases allowed? (If not: submit ranking C.)
- [ ] Exact CSV header; symbols or Ensembl IDs?
- [ ] What exactly is the DE baseline?
- [ ] Is a rationale needed with each submission?
- [ ] When do private scores arrive?
- [ ] Coupon amount and where to redeem it.

**If things break:** Helical fails → submit without S3 · Geneformer AUROC < 0.65 → S3 is annotation only · PyDESeq2 breaks → donor-level Welch t-test + BH · running late → drop from the bottom of the tier table; never drop filters or the export check.

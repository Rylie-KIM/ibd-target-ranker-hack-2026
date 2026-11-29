# IBD Target Ranker: team plan

Imperial BioHack × Anthropic, Helical track · 28–29 November 2026 · Batuhan, Dae, Pat, Seoyeon

**This is the only document we need.** It replaces every earlier plan (`shared-docs/*.plan.md`, `dae.methodology.md`, `dae.pipeline.pdf`, `dae.databases.md`, `FINAL_PLAN*.md`). It takes Dae's pipeline (one network walk per evidence source, a null matched on connection count, clinical targets held out for testing) and keeps from the earlier plan what still holds (owners, tiers, filters, diversity, Geneformer gates, timeline). If it is not in here, it is not part of the plan. Updated Saturday 28 Nov: Geneformer now scores every gene in U and is a fifth evidence source (§4 S3). **Updated Sunday 29 Nov 10:40: S3 is annotation only (S3c, §4); the submission candidates are in §10 "Submission 2 status".**

---

## 1. What we are doing

**Deliver:** a CSV of 100 genes (`rank,gene`, ranks 1–100) and a half-page biological rationale. Two submissions, best counts. **Submission 1: Saturday 20:00. Submission 2: Sunday 11:00. Hard deadline Sunday 12:00.**

**Scoring:** 35 hit overlap with a hidden IBD target list (built from genetic, clinical and experimental evidence) · 15 hits ranked high and the right genes filtered out · 25 coverage of IBD biology · 25 rationale. A plain DE ranking is the baseline to beat.

**Confirmed by organisers:**
- Genes are scored as IBD targets **regardless of cell type**. Fibroblasts and macrophages are the suggested focus; monocyte or other-cell targets are fine if the rationale explains them.
- The leaderboard shows only 1–5; the real score is sent privately after submission. **We never tune on leaderboard feedback.** All tuning decisions are made by our own held-out test (§7).
- **Grading, as the organisers described it on 28 Nov:**
  - *Programme-graded:* **overlap** (how many of the top 100 are on their known-target list; order does not matter) and **ranking quality** (hits near the top, and the most important targets, score more).
  - *Graded by the judges in discussion:* the methodology description, stated honestly and not verbosely; how well we used the data; **how well we used bioFMs**; how well we filtered out targets that make no sense; how well we justify **one example target**. At the highest level: do the targets make sense for the disease?
  - Attach the biological rationale to every submission. The videos also inform the decision.
- **Organisers' warning:** "Seeing a lot of Open Targets priors, the biological-rationale score will be low: the method does not offer much on top of what Open Targets gives you. Pharma wants a system that isn't heavily injected with tailored biases."
- **Decision (28 Nov, Seoyeon): no tailored priors.**
  - The clinical block is removed (§6.2) and the learned model is dropped (§6.3).
  - Known clinical targets (S6) are used **only** to test the ranking (§7).
  - The essential-gene exemption no longer uses S6 (§8).
  - From Open Targets we keep **only the human genetic-evidence columns** (S5: GWAS and rare variants, never the drug or overall scores), as one source among five.

**The idea in one line:** genes that change most in disease are not the genes whose blocking helps, so we collect four independent lines of evidence (DE, inflammatory cell states, cell–cell signalling, genetics), spread each one over the protein network so genes next to the evidence also count, rank genes by **how many lines of evidence agree** (no hand-set weights), add well-controlled foundation-model knockout scores for every testable gene (Geneformer; a gene counts only if scGPT confirms its Geneformer hit) as a fifth line of evidence, and keep known clinical targets out of every input so they can test the ranking.

```
  IBDverse atlas (300k cells, 343 donors)                          Open Targets 26.09
                                                                   (genetic-evidence columns only)
  S1 DE ─────────────────────┐
  S2 myeloid states ─────────┤
  S3 bioFM knockout ─────────┼──► src/ranking/run.py ──► TOP 100 (evidence ranking, then diversity cap)
     (Geneformer + scGPT)    │          ▲           ▲
  S4 signalling ─────────────┤          │           └── results/filters/exclusions.csv (remove / demote)
  S5 genetics ───────────────┘          └────────────── results/network/network_z.csv
                                                         (one RWR per source from S1/S2/S4/S5 seeds)

  S6 clinical labels (known IBD drug targets) ──► src/eval/run.py ONLY (§7 held-out test)
                                                   never an input, never placed in the list
```

**Why this shape:**
- **No weighted sum.** A hand-set weight per module was arbitrary, broke on sparse modules (most genes have no genetic or clinical score, so their percentiles were one big tie) and changed meaning whenever a module was missing. Counting agreeing sources needs no weights, handles missing modules, and gives the rationale a plain sentence: "supported by 3 of 5 lines of evidence".
- **One network walk per source** (Dae). Each source counts once; genetics is no longer counted both directly and through the network. Genes that barely change in our data but sit next to disease genes (TNF, TNFSF15, MADCAM1) get reached.
- **No clinical block (decision 28 Nov).** Placing known drug targets at the top would raise overlap, but it injects exactly the tailored prior the organisers warned about, and the list would say nothing beyond Open Targets. Known targets now have to earn their rank from the evidence like any other gene, and their recovery becomes the test of the method (§7).
- **Clinical labels are held out** from every input. That makes our own test (§7) able to fail, which the previous positive-control check could not.
- **(29 Nov: S3 failed its pre-set S3c checks in both cell types and is annotation only; it moves no gene.)** **Geneformer scores every gene, so it can be an input.** A screen of only some genes would favour whichever genes happened to be tested; scoring all of U (split three ways, §4 S3) removes that problem, so S3 counts as a fifth source like the others. It is all-or-nothing: if its gates fail or the screen is incomplete, it is dropped as a source.

---

## 2. Priorities (agree these, then stick to them)

| Tier | What | When |
|---|---|---|
| **Must** | S1 (existing DE run), S4 simple, S5, labels (done), filters, evidence ranking with direct scores, export check, full rationale | Submission 1, 20:00 |
| **Should** | Network propagation for each source (§5), S2, S1 rerun with final settings, diversity pass, held-out test (§7), S3 pilot (fibroblasts, 20 genes) then the S3 full screen of U (three parts), atlas-only ranking C | Submission 2 (into Submission 1 if ready) |
| **Could** | S3 second context (ITGA4+ macrophages), PCA control for S3 (done), fine-tuned disease classifier as the knockout read-out | Only if working by **Sunday 08:30**, otherwise dropped |
| **Not doing** | LIANA scoring methods (resource only), a full scGPT screen (scGPT checks only the Geneformer hits, §4 S3b), other models, PerturbGen, sub-clustering, pathway/TF activity, sensitivity sweeps (restart probability, STRING cutoff), donor bootstrap, druggability/constraint databases (Pharos, DGIdb, gnomAD, HPA), manual trial curation beyond the existing lists | — |

S4 and the network step carry most of the new signal and are new code: get them right before anyone touches the Could tier.

---

## 3. Data and what already exists

**Atlas:** `data/IBDverse_TI_atlas_300k_cells.h5ad` (2.2 GB, not in git; download `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`). Load with `ad.read_h5ad(path, backed="r")`.

- 300,000 cells × 33,538 genes, `X` = raw UMI counts. Symbols in `var_names` (duplicates have a `-1` suffix), Ensembl IDs in `var["gene_ids"]`. **Ensembl ID is the gene key everywhere**; symbols are kept alongside.
- 343 donors, one biopsy each: 232 healthy, 47 CD uninflamed, 64 CD inflamed; two cohorts (Discovery, Replication). **The donor is the unit of replication.** No UC.
- Every fibroblast, macrophage and monocyte from the full 1.18M-cell atlas is in the sample; the other 50 labels are capped per condition.
- Key `obs`: `condition` (`Healthy` / `CD_uninflamed` / `CD_inflamed`), `label` (57 cell types), `individual_id`, `cohort`, `sex`, `age_binned_10`, `chip_version` (`chip-g`/`chip-b`/literal `NA`).

| Focus label | Donors with ≥ 20 cells (healthy / uninfl / infl) | Used in |
|---|---|---|
| Fibroblasts | 59 / 22 / 33 | S1, S3 |
| Macrophages CD163-lo | 129 / 40 / 55 | S1 |
| Macrophages CD163-hi | 88 / 36 / 46 | S1 |
| Macrophages ITGA4+ | 38 / 31 / 55 | S1, S3 second context |
| Macrophages CXCL9/10+, Monocytes S100A8/9+, SOD2+ | 3–5 healthy only | S2 |

**Already on `origin/main`** (Batuhan; `git merge origin/main` into your branch first):

| Folder | What | Status |
|---|---|---|
| `results/de/` | PyDESeq2 pseudobulk, 7 subtypes × 3 contrasts × cohorts; `de_summary.csv` with signed Wald scores, replication flags, 246 `exclude_reason` genes (180 junk, 57 ambient, 9 both) | First pass. Design `~ sex + cohort + condition`, ≥ 20 cells. Good enough for Submission 1; rerun with §4 settings for Submission 2 |
| `results/opentargets/` | Open Targets 26.09: per-datatype association scores for 10,778 genes, drug × target × trial table, `clinical_flag` | Final |
| `results/labels/` | `ibd_target_labels.csv`: 299 genes with an IBD trial, **92 positives in 63 mechanism groups** (14 approved, 21 phase 3, 45 phase 2, 12 phase 1; 12 of them failed for efficacy), `clin_score`, `mechanism_group`, `expressed_in_focus` | Final. Symptom drugs dropped, broad immunosuppressants not positive, IL17A/IL17RA removed. Its README's "restrict positives to focus-expressed genes" is superseded: we use all 92 (scoring is cell-type agnostic) |
| `src/`, `external/`, `results/<stage>/` | Pipeline skeleton (§10): `src/common.py` (paths, gene key, percentiles over U, `write_result()` contract checks, tested on the atlas), a `run.py` stub per stage, `external/<stage>/SOURCE.md` templates, empty result folders; `src/check_contracts.py` + `.githooks/pre-commit` + GitHub Actions keep the §10 contract table and `common.py` in sync | Done. Stubs raise `NotImplementedError` until owners fill them. **Everyone: merge `origin/main`, then `git config core.hooksPath .githooks` once** |

**Progress on `main` (28 Nov, ~21:00).** Everything except S3 is final; the ranking needs a rerun on these inputs.

| Stage | Status | Main file / key numbers | Notes |
|---|---|---|---|
| universe | Done (Batuhan) | 15,129 genes | |
| S1 DE | **Done** (Dae; review and main file by Seoyeon) | `s1_de.csv`: 15,578 genes, 200 seeds | Design kept after a check of the confounded chip term; 66 ambient genes untested; `results/s1_de/README.md` |
| S2 myeloid states | **Done** (Dae; reviewed and fixed by Seoyeon) | `s2_states.csv`: 2,713 genes, 50 seeds (all in U) | Ambient rule (66 list + per-state 20× rule); `src/s2_states/README.md` |
| S3 Geneformer | **Done, annotation only** (Pat, Dae, Batuhan; checks Seoyeon) | `s3_geneformer.csv`: 33,538 genes, 8,949 tested, 168 passed; `score` blank for every gene | AUROC 0.713; scGPT check and S3c at chance in fibroblasts and ITGA4⁺ macrophages (§4, §10 tasks 5–7b) |
| S4 signalling | **Done** (Seoyeon) | `s4_signalling.csv`: 805 genes, 100 seeds | 3,058 pairs; neuronal pairs removed; ambient rule; `src/s4_signalling/README.md` |
| S5 genetics | Done (Batuhan) | `s5_genetics.csv`: 1,989 genes, 150 seeds | |
| network | **Done** (Seoyeon) | `network_z.csv`: z for S1, S2, S4, S5 | §5; `src/network/README.md`; tests in `tests/test_network.py` |
| filters | **Done** (Seoyeon) | `exclusions.csv`: remove 14,531, demote 2,353 | DepMap 26Q3 essentials; ambient genes not removed (§8) |
| ranking, eval | **Done** (Batuhan; clinical block removed and network z wired by Seoyeon, 29 Nov) | `submission_2.csv` (direct scores, `--direct`), `submission_3.csv` (§6.1 with network z, default); `gene_table.csv` = the default run | §7 and §9 for submissions 1–3 in `results/eval/eval.md` (`python -m src.eval.run`) |
| rationale | **Done** (Seoyeon) | `rationale_2.md` for `submission_2.csv`, `rationale_3.md` for `submission_3.csv` (example target CCL2 in both) | Submit the pair that matches |

Replication so far (inflamed vs healthy): 114 fibroblast genes and 806 macrophage genes replicate in both cohorts. Early signals: OSMR up in fibroblasts (replicates); OSM up in S100A8/9+ monocytes; IL1B, CXCL9, FCGR1A, FCGR3A up in macrophages; CXCL1, CXCL6, PDPN, STAT1 up in fibroblasts; IL1R1 on inflamed fibroblasts.

**Traps:**
1. The 50 non-focus labels are capped per condition: their expression is usable, their abundance is not.
2. Inflammatory monocytes and CXCL9/10+ macrophages barely exist in healthy tissue: no within-label DE, use S2.
3. Discovery has no healthy `chip-b` donors: with `chip_version` as a covariate, check the design matrix is full rank.
4. Detection rate must be per *cell* from the cell matrix, not per donor from a pseudobulk table (the per-donor version is ~1 for nearly every gene and filters nothing).
5. TNF, IL23R, TNFSF15, MADCAM1, IL23A/IL12B are mostly outside focus cells: S4, S5 and the network must bring them in.
6. Open Targets IDs: `MONDO_0005265` IBD, `MONDO_0005011` CD, `MONDO_0005101` UC (the old EFO IDs return null silently). Never use the `*_overall` score: it contains drug data.
7. Do **not** use the old files in `resources/` or `scripts/trial_targets/`: they merge different drugs.

**External resources to download:**

| Resource | What we take | Used in |
|---|---|---|
| Ensembl BioMart / HGNC | Ensembl ID ↔ symbol, previous symbols, biotype | Map every source to one key |
| OmniPath/CellPhoneDB pairs via `liana` (`pip install liana`, resource only) | Ligand–receptor pairs incl. complexes | S4 |
| STRING v12 human (taxon 9606) `protein.links.detailed` + `protein.aliases` (~83 MB) | Per-channel edge scores, protein → Ensembl gene | §5 network. Record download date and checksum |
| GWAS Catalog, de Lange 2017 (GCST004131 IBD, GCST004132 CD, GCST004133 UC) | Lead SNPs → nearest/mapped genes | S5 fallback only if Open Targets is not allowed |
| DepMap common essentials | Essential gene list | Filters |
| van den Brink 2017 dissociation-stress genes | Stress gene list | Filters |

---

## 4. Evidence sources

Every source writes its main file `results/<stage>/<stage>.csv` with `common.write_result()` (e.g. `results/s4_signalling/s4_signalling.csv`; layout in §10) with `ensembl_id, symbol, score, direction, context, seed`. `score` is the source's own strength (higher = more evidence), `seed` marks the genes that start its network walk (§5). Settings are fixed now, before anyone looks at how known targets rank.

**Gene universe U:** protein-coding genes with an Ensembl ID, detected (≥ 1 UMI) in ≥ 5% of cells of at least one of the 57 labels. Percentiles are always taken over U; a gene with no score in a source gets percentile 0.

**S1 DE · Dae · Must.**
- *Submission 1:* existing `results/de/de_summary.csv`. Score = largest |Wald statistic| (`de_score_*`, CD_inflamed vs Healthy, all donors) over fibroblasts, the four macrophage subtypes and S100A8/9+ monocytes; ×0.5 if Discovery and Replication disagree in direction. Drop the 246 `exclude_reason` genes.
- *Submission 2 rerun:* pseudobulk per donor × label, ≥ 10 cells, ≥ 10 donors per arm; design `~ n_genes_mean + sex + age_binned_10 + chip_version + condition`; score = `|shrunken log2FC| × min(10, −log10 padj)`, same direction rule.
- Up and down genes both count; store direction.
- **Seeds:** the 200 highest-scoring genes among those that replicate (padj < 0.05 in both cohorts, same direction).
- *Status (28 Nov):* `results/s1_de/s1_de.csv` built by `src/s1_de/run.py` from the Sub 2 rerun (fibroblasts, CD163-lo/-hi, ITGA4⁺; the CXCL9/10⁺ and monocyte runs had < 10 healthy donors). Seeds are restricted to U. The 66 ambient genes are untested. `chip_version` is confounded with condition (chip-b donors are all inflamed); a five-design check showed the current design matches dropping those donors (29 vs 31 replicating fibroblast genes), so it is kept. Details: `results/s1_de/README.md`.

**S2 myeloid states · Dae · Should.** Per donor, share of S100A8/9+ monocytes, SOD2+ monocytes and CXCL9/10+ macrophages among all macrophages + monocytes; inflamed vs healthy, Wilcoxon. Markers: pseudobulk DE of each state vs CD163-hi/lo macrophages in the same donors. Score = expansion effect × marker log2FC (best state). **Seeds:** top 50 markers. Brings in IL1B, OSM, TREM1-type genes. *Status (28 Nov):* done; seeds are the top 50 in U. **Ambient rule:** a gene gets no score from a state if it is one of the 66 ambient genes, or if its CPM in a non-myeloid lineage is ≥ 20× its CPM in that state (7,977 gene–state pairs). The "S100A8/9⁺" and "SOD2⁺" monocyte labels carry a neutrophil profile, so the rationale calls them inflammatory cells with a neutrophil profile. Myeloid-to-myeloid ambient RNA is an open issue. Details: `src/s2_states/README.md`.

**S4 ligand–receptor · Seoyeon · Must · first version done (28 Nov).** Pairs: `external/s4_signalling/lr_pairs.csv`, 3,058 pairs = LIANA consensus confirmed by ≥ 2 curated resources ∪ CellPhoneDB v5.0.0, minus 721 definitely neuronal pairs (glutamate/GABA/glycine, synapse organisers; the atlas has no neurons). Senders all 57 labels → receivers the focus labels, and the reverse. Per donor × label **pseudobulk** log-CP10k (counts summed, then normalised; per-cell means were inflated by deeper inflamed cells); donors need **≥ 5 cells** of both labels (non-focus labels have ~8 healthy cells per donor, so 10 would drop 18 of 50 senders). **Expression filter:** ligand detected in ≥ 5% of sender cells and receptor in ≥ 5% of receiver cells, in either arm. **Ambient rule:** the 66 ambient-flagged genes (`results/de/de_summary.csv`) cannot pass the filter when measured in a focus label (contamination there), only in their own cell types. Signal = `sqrt(ligand × receptor)`; complexes use the lowest subunit. Inflamed vs healthy across donors (≥ 10 per arm), Wilcoxon, BH. Rationale and run results: `src/s4_signalling/README.md`, `external/s4_signalling/SOURCE.md`. Each gene takes its best pair: score = −log10 p of that pair, direction = sign, context = pair and role (ligand/receptor). **Seeds:** genes of pairs with BH < 0.1, top 100. This is how TNF, TNFSF15, MADCAM1 and OSM→OSMR enter.

**S5 genetics · Batuhan · Must.** Score = max of `IBD_genetic_association` and `Crohn_genetic_association` from `results/opentargets/ibd_gene_evidence.csv`. Genetic evidence only. **Seeds:** top 150 genes. *Fallback if Open Targets is not allowed:* GWAS Catalog de Lange 2017 mapped genes, score = −log10 p of the best lead SNP.

**S6 clinical labels · Batuhan · done.** `results/labels/ibd_target_labels.csv`. Used in **exactly one place**, the held-out test (§7), and **never as an input to the ranking or a filter** (decision 28 Nov; the clinical block and the learned model are gone):
- positives for the held-out test (§7).

`clin_score`: approved 1.0 · phase 3 0.8 · phase 2 0.6 · phase 1 0.4 · stopped for lack of efficacy 0.1 (a failed drug is not a failed target; it is likely on the hidden list) · harmful/symptom 0. Folds always group by `mechanism_group`, so JAK2 is never scored by a model that saw JAK1.

**S3 Geneformer knockout · Pat (set-up, merge) + Dae, Pat, Batuhan (screen) · Should.** A fifth evidence source with a score for **every gene in U**, used as an input to the evidence ranking (§6.1). Delete one gene (set its counts to 0) in copies of inflamed fibroblasts, embed with Geneformer `gf-12L-38M-i4096` on Helical, and measure the shift toward healthy fibroblasts versus null genes.
- **Shift:** Δ(g) = (z∖g − z) · (h − d)/‖h − d‖, where z is a cell's embedding, z∖g the same cell with g deleted, and h, d the healthy and inflamed centroids (mean of per-donor means). Gene score = mean Δ over the cells that express g, as a z-score against null genes in the same expression and DE-size bin.
- **Pilot (done, 28 Nov 18:22–18:47; `results/s3_geneformer/README.md`):** fibroblasts, 300 healthy reference + 300 inflamed control cells (≤ 10 per donor), 60 knockout cells per gene, three jobs at once (190 genes: top fibroblast DE genes incl. OSMR, IL1R1, plus random expressed genes) and one fix-test job. Code: `src/s3_geneformer/pilot_build.py`, `pilot_score.py`. Findings:
  - **Gate 1 passes:** donor-grouped AUROC inflamed vs healthy on unedited cells = 0.717 (0.713 with Ensembl names). **Identity gate passes:** 98–100% of edited cells stay closer to the fibroblast than to the macrophage centroid.
  - **Cost and time:** 0.3 credits per job + 9e-6 per cell; jobs run in parallel; ~3 min overhead + 50–100 cells/s per job; identical cells embed identically across jobs, so the three blocks can share one reference. Upload (~1.4 MB/s on venue wifi, ~9.6 KB per cell) is the slowest step. Only genes in Geneformer's vocabulary and detected in ≥ 10% of inflamed fibroblasts can be tested (8,949 of the 33,538: Pat 3,126, Dae 3,121, Batuhan 2,702 per `split/genes_<person>.csv`): at 60 cells each ~180k cells ≈ 1.7 GB and ~1.6 credits + 0.3 per job per person (~30 min upload each), ~5 credits in total.
  - **Helical reads gene symbols** from `var_names` and maps them itself; the atlas's outdated symbols (WARS, CYR61, WISP1, C16orf72, ...) map to nothing and silently drop out of every cell. Verified fix: with Ensembl IDs as `var_names` those genes move normally and out-of-vocabulary genes stay exactly 0. The knockout itself can still be located by `atlas_position`.
  - **Random nulls cannot match DE genes:** none of 95 random genes had |Wald| > 5, so 91 of 95 top-DE genes had no matched null. Fix in the Nulls rule below.
- **Full screen (Should, after the pilot passes):** every gene in the atlas (33,538, which covers U). The split is **only to share out the runs**: `src/s3_geneformer/split_genes.py` cuts the atlas genes into three consecutive blocks in atlas order (Pat 1–11,180, Dae 11,181–22,359, Batuhan 22,360–33,538; lists in `results/s3_geneformer/split/`). Everyone uses the **same cells, reference, null pool and settings**, then `--merge` joins the three results back into one table, which becomes `s3_geneformer.csv`. Genes detected in < 10% of inflamed fibroblasts cannot be knocked out meaningfully, and genes outside Geneformer's vocabulary (`external/s3_geneformer/token_dictionary_gc104M.pkl`, 20,271 genes) are invisible to it: both are `tested = 0`, no score (percentile 0, as for any source without a score), and need no Helical run.
- **Gene names:** every uploaded file uses **Ensembl IDs as `var_names`** (symbols kept in `var['symbol']`), so Helical does not map symbols and no gene drops out silently.
- **Nulls:** one shared pool of 150 genes from U, deleted once, **drawn evenly across DE-size bins** (|Wald| < 2, 2–5, > 5 in fibroblasts; 50 each, spread over detection 10–25 / 25–50 / > 50%), binned by expression **and** DE size (otherwise any DE gene looks like a hit; plain random draws leave the high-DE bins empty). Each gene is compared with the nulls in its own bin (≥ 5 nulls, else the nearest DE bin).
- **Gates:** donor-grouped AUROC inflamed vs healthy on the unedited embeddings ≥ 0.65; ≥ 95% of edited cells keep their cell type (closer to the fibroblast than to the macrophage centroid; each file carries 300 unedited macrophages for this). **If a gate fails, or the screen does not cover all of U by Sunday 08:30, S3 is dropped as a source** (a partial screen would favour whichever genes happened to be tested) and reported as annotation only.
- **Main file:** `s3_geneformer.csv`, one row per atlas gene (the joined table); percentiles are taken over U as for every source. Direct score = `z`; `passed` = z ≥ 2 and donor-bootstrap lower bound of mean Δ > 0. **Seeds:** not used; S3 enters the ranking by its direct percentile only (no network walk, so the §10 network contract is unchanged).
- **PCA control (Could):** same Δ in a PCA space of log-normalised expression. If PCA ranks genes the same way, say Geneformer adds little beyond expression.
- Run order: pilot (done; it served as the round trip) → full screen in three parts → second context (ITGA4+) only if time and credits remain. Use full knockouts (Geneformer reads gene rank, so partial knockdowns may not change its input). **Get the credit quote for all of U and agree in chat before every paid run.**
- Say "Geneformer-predicted shift toward a healthy-like state", not "simulated treatment".

**S3b scGPT check of the Geneformer hits · Seoyeon · Should (decided 29 Nov).** scGPT is not a sixth source. It decides which Geneformer hits count as S3 support.
- **Why:** the full S3 screen passed 168 of 8,949 genes (1.9%, about the chance rate of ~2.3%), and the ranking took the top 5% of S3 z over U as support: 732 genes down to z = 1.24, of which only 151 passed. So most S3 support was noise; it gave support to 48 of the top 100. A second model that sees the same knockouts independently separates real hits from chance ones.
- **Scope:** the **168 Geneformer-passed genes**, all of them (so no gene is picked by hand), plus the **same 150 null genes**. Not the other 8,781 testable genes: the full screen on scGPT would cost ~9 credits (4.5 at 30 cells per gene), more than the 5 credits on Seoyeon's account.
- **Same design as S3:** the same cells (`results/s3_geneformer/cells_sampled.csv`: 300 healthy reference, 300 inflamed control, 300 macrophages), the same knockout cells and per-gene seeds, the same Δ (projection on the inflamed → healthy axis, from scGPT's own embeddings), `ci_low`, DE × detection-matched z and identity check. Code reuses `src/s3_geneformer/knockout.py` and `score.py`; new code in `src/s3_scgpt/`, results in `results/s3_scgpt/`.
- **Gene names:** scGPT's vocabulary is gene symbols, and the atlas has outdated ones (WARS, CYR61, ...). Map atlas symbols to current HGNC symbols, then check every tested and null gene against scGPT's vocabulary locally (free) before uploading. Genes outside it are reported, not run.
- **Input length:** if Helical's scGPT reads only part of a cell's expressed genes, a knocked-out gene may not have been read anyway, and repeated jobs may differ. Each file carries 30 unedited control cells to check that jobs embed them identically (as in S3).
- **Runs (quote and agree in chat before each):**
  1. **Shared file:** reference + control + macrophages + the 150 null knockouts, ~10k cells, ~0.5 credit. Gates: donor-grouped AUROC inflamed vs healthy ≥ 0.65; ≥ 95% of null-knockout cells keep their cell type. **If a gate fails, stop**: report "scGPT does not separate the disease state in these cells", and S3 support falls back to Geneformer `passed` only.
  2. **Hits file:** the 168 knockouts (≤ 60 cells each) + 30 anchor cells, ~10k cells, ~0.5 credit. Only after run 1 passes.
- **Rule, fixed before the results:** a gene is **confirmed** if scGPT z > 0 and scGPT `ci_low` > 0 (moves toward healthy beyond its matched nulls and across donors). scGPT is asked only for the direction, not a second z ≥ 2: it is a confirmation of an already-selected gene.
- **Effect on S3's main file:** `score` = Geneformer z for confirmed genes and blank for every other gene (not passed, not confirmed, or one of the 66 ambient genes). So S3 support in the ranking = confirmed genes only (all rank in the top 5% of U). The extra columns `scgpt_z, scgpt_ci_low, scgpt_confirmed` are added to `s3_geneformer.csv`; `tested, delta, z, passed` keep the Geneformer values.
- **Report:** gates, how many of the 168 are confirmed, the scGPT z of the null genes (is the confirmation rate above the nulls' rate of z > 0 and ci_low > 0?), and how many top-100 genes change.
- Total ~1 credit, ~1.5 h (build and vocabulary check 45 min; ~200 MB upload; 10–20 min embedding; scoring).
- **Change made before the runs (input length):** Helical's scGPT reads at most 1,200 tokens (`MAX_LENGTH = 1200` in `helical` 1.8.3, not settable on the platform) and samples genes at random above that; 79% of the sampled fibroblasts express more. So every cell is capped at its top 1,199 vocabulary genes, and knockouts are **paired**: `base` = top 1,198 other genes + g, `ko` = the same without g, Δ = (ko − base) · axis. A plain cap would have dropped g from most of its cells (median 16 of 60). Code: `src/s3_scgpt/`.
- **Result (29 Nov, ~1.08 credits; `results/s3_scgpt/run_log.md`):**
  - Gates pass: AUROC 0.73; 98% of nulls keep identity; duplicated cells embed identically within and across jobs; every knockout changes its pair's embedding.
  - **6 of 164 tested hits confirmed (3.7%) vs 4.0% of nulls**: no better than chance (~6.6 expected, binomial p = 0.64). Spearman(Geneformer z, scGPT z) = 0.04. Not in scGPT's vocabulary: AC005154.6, AC027644.4, ZNF720, ODF3B.
  - Confirmed: CCL11 (scGPT z 10.2), CCL2 (4.0), APOE (3.2), ACTB, C1R, RORA. **CCL11, CCL2 and APOE also have PCA-control z ≥ 4**: the only genes that all three read-outs move toward healthy.
  - Applied with `src/s3_scgpt/apply.py`: S3 `score` is now set for those 6 genes only (was 8,949). `src/ranking/datasets.py` still uses Geneformer `s3_z` for all tested genes as a feature.
- **Diagnosis (why chance level; no code or run error found):**
  - *Signal is tiny:* one knockout moves cells 0.3–1.5% of the healthy–inflamed gap; cell-to-cell SD within inflamed cells is 1.2–1.5× the gap; the knockout shift is mostly off-axis (|cos| with the axis 0.10).
  - *The axis is unstable:* axes built from two donor halves agree only at cosine 0.62 (Geneformer) / 0.53 (scGPT); from two halves of the cells of the same donors, 0.71 / 0.59. So most of the instability is the small number of cells (300 + 300, ≤ 10 per donor), not the number of donors.
  - *Confounding:* chip-b is 20% of inflamed and 1% of healthy cells; inflamed donors are younger. Within inflamed cells, chip-b sits 40–52% of the gap further toward inflamed. The axis without chip-b cells is nearly the same (cosine 0.97–0.98).
  - *Models disagree:* scGPT gene effects replicate across donor halves (Spearman 0.39) but not across models (0.04).

**S3c Rebuild the healthy–inflamed axis from all fibroblasts · Seoyeon · Could (decided 29 Nov).** Tests whether S3 is at chance because the axis is noisy. Uses the S3b knockout embeddings as they are; only the axis changes.
- **Why:** the knockout shift is ~90% off-axis, so a small axis error mixes in much more noise than signal. The current axis is ~26° (Geneformer) / ~30° (scGPT) from the direction the cells imply. With all fibroblasts (≈ 7× more cells) the expected error is ~10–12°, which cuts the mixed-in noise from ~4× to ~1.7× the on-axis signal. It may still not be enough.
- **Cells:** every fibroblast in the atlas: healthy 3,698 cells (221 donors), CD inflamed 1,980 (64 donors). Now 300 (155) and 300 (62). Same 1,199-gene cap as S3b.
- **Steps:**
  1. One scGPT run on the ~5,700 fibroblasts (~0.45 credit; quote first).
  2. New axis h − d from these cells (mean of per-donor means, as before).
  3. Re-score S3b without new runs: project the saved `ko − base` pairs of the 164 hits and 150 nulls on the new axis; recompute Δ, `ci_low`, z, confirmed.
  4. Geneformer (optional, needs the S3 owners): the same cells embedded with Geneformer (~0.35 credit), and the per-cell knockout embeddings from Pat's, Dae's and Batuhan's accounts re-scored with the new axis.
- **Rules, fixed before the results:**
  - The new axis is used only if axes from two halves of its cells agree at cosine ≥ 0.85.
  - Confirmed stays z > 0 and `ci_low` > 0.
  - S3 is a **ranking source only if the hits' confirmation rate is above the nulls' (one-sided binomial p < 0.05)**. Otherwise S3 is annotation only (rationale: "CCL11, CCL2, APOE move toward healthy in Geneformer, scGPT and the PCA control").
  - Results on the old and the new axis are both reported.
- **Not doing:** making scGPT read all genes. Not possible on Helical, and since the cell embedding is the mean of its gene embeddings, chunking a cell would change only the chunk that holds g (the paired design already measures that).
- Total ~0.45 credit (scGPT only), ~1–2 h. Code: `src/s3_scgpt/axis.py` (new), results in `results/s3_scgpt/`.
- **What was run (29 Nov 02:25–02:35 UTC, Seoyeon's account; `results/s3_scgpt/run_log.md`):**
  1. `python -m src.s3_scgpt.axis --build` → `s3c_fibro_all.h5ad`: all 5,678 fibroblasts (3,698 healthy from 221 donors, 1,980 CD inflamed from 64 donors), unedited, same 1,199-gene cap and HGNC `var_names` as S3b (19 MB). The 600 S3b reference/control cells are among them and have identical input.
  2. Helical `scgpt` run `mcp-2026-11-29T02-25-24-597Z-57r11j` (quote 0.4455; 3 min).
  3. `python -m src.s3_scgpt.axis --score <emb>`: new axis from the 5,678 cells; its stability; the saved S3b `ko − base` pairs of 164 hits + 150 nulls projected on it; Δ, `ci_low`, z (same detection × DE null bins), confirmed; decision rule. Outputs `axis_gates.json`, `s3_scgpt_newaxis.csv`.
- **Result (scGPT):**

  | | Old axis (300 + 300 cells) | New axis (5,678 cells) |
  |---|---|---|
  | Same cells across jobs | — | max diff 1e-6 (identical) |
  | Axis stability (split-half cosine over cells) | 0.57 | **0.76** (gate ≥ 0.85: **fail**) |
  | Cosine new vs old axis | — | 0.75 |
  | Mean null Δ (toward healthy > 0) | −0.0045 | +0.0107 |
  | Nulls with `ci_low` > 0 | 4% | 39% |
  | Hits confirmed (z > 0, `ci_low` > 0) | 6 / 164 (3.7%) | 57 / 164 (34.8%) |
  | Nulls confirmed | 4.0% | 31.3% |
  | Hits vs nulls (one-sided binomial) | p = 0.64 | p = 0.19 |
  | z ≥ 2: hits / nulls | 6.1% / 2.0% | 4.9% / 2.0% |
  | Spearman(Geneformer z, scGPT z) | 0.04 | 0.03 |

  - **Decision by the fixed rules: S3 is not a ranking source** (axis gate fails, and hits do not beat nulls on either axis).
  - On the new axis almost every knockout, null or hit, moves cells toward healthy, so `ci_low` > 0 is common and "confirmed" no longer separates anything; the comparison with nulls is what counts. A likely cause: inflamed fibroblasts detect more genes (median 3,134 vs 2,466 healthy), so removing any gene looks slightly "healthier" (hypothesis, not tested further).
  - scGPT's gene ranking depends strongly on the axis (Spearman between old- and new-axis z = 0.40), so the old-axis S3b result was itself fragile.
  - Genes that stay toward healthy on both axes and in Geneformer: **APOE** (scGPT z 3.2 → 3.5), **CCL2** (4.0 → 2.3), ACTB. CCL11 drops on the new axis (not confirmed).
- **Geneformer axis (in progress):** `python -m src.s3_scgpt.axis_geneformer --build` → `s3c_gf_fibro_all.h5ad` (same 5,678 cells, Ensembl `var_names`, no cap, 40 MB); Helical `gf-12L-38M-i4096` run `mcp-2026-11-29T02-31-16-080Z-fbk135` (quote 0.3512). Result: the same 600 S3 cells embed identically to Pat's shared job (max diff 1e-6); **axis stability 0.70 → 0.87 (gate ≥ 0.85 passes)**; cosine new vs old axis 0.86. The axis is in `results/s3_scgpt/gf_axis.npz` (commit it). Re-scoring the Geneformer knockouts needs the per-cell knockout embeddings, which sit in Pat's, Dae's and Batuhan's accounts; see "S3c continued" (re-run on Seoyeon's account, `--rescore`).
- **Still to do after this:** set S3 `score` blank for every gene in `s3_geneformer.csv` (S3 = annotation only), unless the Geneformer re-score passes the same rules; tell Dae that `src/ranking/datasets.py` uses `s3_z` as a feature.

**S3c continued (29 Nov 02:35–, Seoyeon's account; decided with Seoyeon in chat).**
- **Why the old axes were unstable:** S3 built its axis from 300 healthy + 300 inflamed cells (`N_REF = N_CTRL = 300`, `PER_DONOR = 10` in `sample_cells.py`, a pilot setting kept for the screen; no other reason recorded). The atlas has every fibroblast of the full atlas: 3,698 healthy (221 donors) + 1,980 CD inflamed (64 donors). The axis cells cost little (~0.05 credit for all of them); the knockouts are what cost. Splitting the cells of the same donors in half gave nearly the same instability as splitting donors (cosine 0.71 / 0.59 vs 0.62 / 0.53), so the number of cells, not donors, was the limit.
- **Fibroblast Geneformer axis (done):** `gf_axis.npz`; stability 0.70 → **0.87 (passes)**; cosine with the old axis 0.86; the same 600 cells embed identically to Pat's shared job.
- **Fibroblast Geneformer knockouts re-run on Seoyeon's account (option B, done 03:44).** The per-cell knockout embeddings are in Pat's, Dae's and Batuhan's Helical accounts and cannot be read from another account, so the whole screen is embedded again (~9 credits, approved in chat) instead of waiting for them:
  1. Same input files rebuilt with `src/s3_geneformer/knockout.py` (`--shared`; `--person pat`; `--person dae`; `--person batuhan --max-cells 75000` as Batuhan did), run with `anndata.settings.allow_write_nullable_strings = False`. Cell and gene counts and every `*_genes.csv` are identical to the original screen (only gzip byte sizes differ; the original manifests were restored).
  2. 11 files, 5.2 GB, uploaded in parallel (~15–28 MB/s from home vs ~1.4 MB/s at the venue), then 11 `gf-12L-38M-i4096` jobs. Embeddings saved as `results/s3_geneformer/embeddings/screen/emb_<file>.npy`.
  3. `python -m src.s3_scgpt.axis_geneformer --rescore`: anchors checked against the shared job, all 8,949 genes re-scored on the new axis (nulls, z, `passed` as in `score.py`). Writes `results/s3_scgpt/gf_newaxis/{s3_geneformer_newaxis.csv, summary.json}`; nothing in `results/s3_geneformer/` is overwritten.
  4. Rule (fixed before): the screen counts as signal only if its pass rate beats the null genes' pass rate (one-sided binomial p < 0.05) on the passing axis. If it does, the new-axis hits get the same scGPT check (S3b) before they count.
- **Macrophage S3 (Dae's second context, merged 29 Nov 02:41):** ITGA4⁺ macrophages, 8,922 tested, **148 passed (1.7%, below the ~2.3% chance rate)**; same 300 + 300 axis design; correlation with fibroblast z 0.05; `src/ranking/datasets.py` adds `s3_macro_z` to `dataset_rwr`. The same three checks run on it:
  1. **scGPT check** of the 148 hits + 150 nulls (S3b; 148/148 hits and 149/150 nulls in scGPT's vocabulary, C4orf3 not): `s3bm_shared` 18,362 cells (~0.55 credit), then `s3bm_hits` 16,686 cells (~0.53) after the gates pass.
  2. **New axis** from every ITGA4⁺ macrophage: 3,098 healthy (225 donors) + 6,684 CD inflamed (64 donors) = 9,782 cells, embedded with scGPT (`s3cm_macro_all`, ~0.48) and Geneformer (`s3cm_gf_macro_all`, ~0.39).
  3. **Geneformer knockout re-score on the new axis (Dae):** needs Dae's 13 macrophage embedding files (`results/s3_geneformer/embeddings/macrophage/emb_s3m_*.npy`, his account and machine; 0 credits). The full prompt for Dae's Claude, with every command, the fallback if the axis is not pushed yet, the decision rule and how to update this PLAN, is **`src/s3_scgpt/HANDOFF_dae_macrophage.md`**. Result (Dae, 29 Nov): axis 0.97 (passes; cosine with the old axis 0.98); passed 1.6% (144) vs nulls 4.7%, p = 1.0; 124 of the 148 old hits pass again (Spearman old vs new z 0.98), so the macrophage screen is stable but at chance → annotation only. The axis is on main (`results/s3_scgpt/macrophage/gf_axis.npz`, split-half cosine 0.97).
  - Outputs: `results/s3_scgpt/macrophage/`. Same rules as fibroblasts.
- **Code:** `src/s3_scgpt/context.py` holds both contexts (fibro: `results/s3_geneformer/`, macro: `results/s3_geneformer/macrophage/`); `build.py`, `score.py`, `axis.py` and `axis_geneformer.py` take `--context fibro|macro` (default fibro; fibroblast outputs keep their paths, checked to reproduce the earlier results). `axis_geneformer.py --rescore` replaces the per-person `--nulls/--person/--merge` steps: it reads every screen file listed in the S3 manifests.
- **Credits (Seoyeon's account):** 33 at the start of S3b → 31.1 before the fibroblast re-run; planned: ~9 (fibroblast re-run) + ~1.9 (macrophage checks).
- **Final results (29 Nov 08:30 UTC; every run in `results/s3_scgpt/run_log.md`):**

  | Check | Axis stability (split-half cosine) old → new | Hits vs nulls on the new axis | Decision |
  |---|---|---|---|
  | Fibroblast, scGPT (164 Geneformer hits) | 0.57 → 0.76 (gate fails) | confirmed 34.8% vs 31.3% (p = 0.19) | not a source |
  | **Fibroblast, Geneformer full screen re-scored (8,949 genes)** | 0.70 → 0.87 (passes) | **passed 2.6% (230) vs nulls 3.3% (p = 1.0)** | **not signal** |
  | Macrophage, scGPT (148 Geneformer hits) | 0.78 → 0.95 (passes) | confirmed 16.2% vs 22.1% (p = 0.97); old axis 11.5% vs 6.7% (p = 0.02) | not a source |
  | Macrophage, Geneformer full screen re-scored (8,922 genes; Dae, branch `dae/s3c-macro-rescore`) | — → 0.97 (passes) | passed 1.6% (144) vs nulls 4.7% (p = 1.0); 124 of 148 old hits pass again, Spearman old vs new z 0.98 | not signal |

  - Fibroblast re-run: the same input reproduces Pat's shared job exactly (max diff 0.0) and every anchor matches, so the result is not a run artefact. On the stable axis 72 of the 168 old hits pass again and 158 new genes pass; Spearman(old z, new z) = 0.63. The top new-axis passes are mitochondrial and ribosomal genes (MT-CO1, MT-ATP6, RPS8, RPS3A), which the filters remove, then interferon genes (MX1, OAS1, ISG15, IFIT3, GBP1) and CCL2.
  - Macrophage: the old-axis scGPT result (p = 0.02) does not hold on the stable axis (p = 0.97), so it was an axis artefact.
  - **Decision (rules fixed in §4 S3c before the results): S3 is annotation only, in both cell types.** `src/s3_scgpt/apply.py` now blanks `score` for every gene in `results/s3_geneformer/s3_geneformer.csv` (0 scored genes; was 8,949 before S3b), keeps `tested, delta, z, passed` and adds `scgpt_z, scgpt_ci_low, scgpt_confirmed, gf_z_newaxis, gf_passed_newaxis` for the rationale. `results/s3_geneformer/macrophage/s3_macrophage.csv` (Dae's) is not changed; it is not a ranking input.
  - **For the ranking (Batuhan) and the learned-ranker datasets (Dae):** rerun `src/ranking/run.py` (S3 now supports no gene); `src/ranking/datasets.py` should drop `s3_z` and `s3_macro_z` as features, or keep them only as a stated ablation.
  - **For the rationale:** "Geneformer knockouts, re-scored on a stable axis built from every fibroblast and checked with a second model (scGPT) against expression- and DE-matched null genes, did not separate candidate genes from chance in either fibroblasts or ITGA4⁺ macrophages, so the bioFM screen is reported as a negative control rather than used to rank. Genes moved toward healthy by both models and the PCA control: CCL2, APOE." The bioFM work stays central as the method's check, not as a ranking input.
  - Credits on Seoyeon's account: ~11 used for S3b/S3c (S3b 1.08, S3c axes 0.80, fibroblast re-run 7.15, macrophage checks 1.95).
---

## 5. Network propagation · Seoyeon · Should · done (28 Nov)

One random walk with restart (RWR) **per source** (S1, S2, S4, S5), each spreading that source's evidence over the protein network.

- **Network:** STRING v12 human, **experimental and database channels only** (text-mining edges favour famous genes). Edge score s = 1 − (1 − experiments)(1 − database); keep s ≥ 0.7; if fewer than 8,000 genes in U are connected, use s ≥ 0.4 instead (one fixed fallback, not a sweep). Map proteins to Ensembl IDs; drop ribosomal and respiratory-chain genes before the walk (they are hubs). Column-normalise to the transition matrix W. Genes missing from STRING keep their direct score only; a missing edge is not negative evidence.
- **Walk:** p₀ = equal weight over the source's seeds; iterate p ← (1 − r) W p + r p₀ to convergence, restart r = 0.5. ~20 lines with `scipy.sparse`.
- **Hub correction:** 1,000 random seed sets per source, same size, seeds drawn from the same STRING degree bins (10 quantile bins), fixed random seed. z_k(g) = (p_k(g) − μ_null(g)) / σ_null(g). Run all null restart vectors as one sparse matrix product.
- **Output:** z₁, z₂, z₄, z₅ per gene, plus degree. Report Spearman ρ(final evidence score, degree); a strong positive ρ means hub bias remains.
- **Result (28 Nov):**
  - Graph: s ≥ 0.7 (no fallback needed), 11,199 genes (9,664 in U), 88,556 edges, 271 hubs removed.
  - Seeds in the graph: S1 137/200, S2 29/50, S4 96/100, S5 122/150.
  - ρ(z, degree) is −0.38 to −0.66, so hubs are not favoured.
  - The network adds 418–670 genes per source to the top 5% of U, so each source now supports about 1,170–1,430 genes. Among them it reaches TNF, TNFSF15, MADCAM1, IL23R, OSM, OSMR, JAK1, TYK2 and ITGA4/B7.
  - S3 is not walked (direct percentile only).
  - Tests: `tests/test_network.py` (graph, RWR exact solution, degree-matched null, output, reproducibility).

---

## 6. Ranking · Batuhan

### 6.1 Evidence ranking (no weights)

For each source k ∈ {S1, S2, S3, S4, S5}:
- s_k(g) = max(percentile of direct score, percentile of z_k), both over U. Before the network is ready, s_k = direct percentile only. S3 has no network walk: s₃ = percentile of its `score` (blank since S3c, so S3 supports no gene).
- **Implementation note (29 Nov):** `src/ranking/run.py` did not read `network_z.csv` until 29 Nov 10:40, so `submission_2.csv` uses direct percentiles only. It now does by default; `--direct` rebuilds `submission_2.csv` exactly.
- Source k **supports** g if s_k(g) ≥ 0.95 (top 5%).

Then:
1. **Primary key:** n(g) = number of supporting sources (0–5; 0–4 if S3 is dropped).
2. **Tie-break:** reciprocal rank fusion, RRF(g) = Σ_k 1/(60 + rank_k(g)), with rank_k by s_k.
3. Final tie-break: Ensembl ID.

Filters (§8) are applied before ranking. Genes in the demote list lose one supporting source.

### 6.2 Final list

- **Top 100 = the evidence ranking (§6.1) after filters (§8), then the diversity cap.** There is no clinical block: known drug targets are ranked by their evidence like every other gene (decision 28 Nov).
- **Diversity cap (Should, Seoyeon; not applied in Submission 2, `mechanisms.csv` was not written):** tag the top ~300 with one mechanism; no mechanism gets more than 25 genes in the top 100 (genes over the cap are replaced by the next ones down). A cap, not a quota: we never force genes in. Panel: TNF · IL-23/Th17 · JAK–STAT/cytokine receptors · IL-1/inflammasome · OSM/stromal · leukocyte and monocyte trafficking · microbe sensing/autophagy · epithelial barrier · interferon · fibrosis/remodelling · IL-10 axis · TL1A/DR3.

**Ranking C, atlas only (Should):** sources S1, S2, S3, S4 only, no S5. Submit C instead if staff forbid disease databases; with GWAS allowed but Open Targets not, use the S5 fallback and keep the rest.

### 6.3 Learned model: dropped (28 Nov)

The PATH-style logistic regression would learn from the 92 known drug targets what evidence pattern they share, then score every gene by that pattern. It is dropped because:
- it trains on known clinical targets, which is the tailored prior the organisers warned about;
- with only about 81 usable positives (81 in U and STRING), it would mainly learn what is already known (e.g. genetics-heavy patterns);
- the labels would then no longer be a clean test (§7).

The feature list agreed earlier is kept in git history. A purely descriptive comparison, such as "which evidence lines do known targets carry?", may still go in the rationale, but nothing from it feeds the ranking.

---|---|---|
  | DE | `de_lfc_fibro` | Shrunken log2 fold change in fibroblasts, inflamed vs healthy |
  | DE | `de_p_fibro` | −log10 adjusted P in fibroblasts, capped at 10 |
  | DE | `de_lfc_myeloid` | Shrunken log2FC in the macrophage or monocyte subtype with the strongest change |
  | DE | `de_p_myeloid` | −log10 adjusted P for that same subtype (same subtype as `de_lfc_myeloid`), capped at 10 |
  | Expression | `expr_max` | log(1 + CPM), highest across the focus cell types |
  | Expansion states | `s2_score` | Best marker score in an expanding inflammatory state |
  | Signalling | `lr_score` | −log10 P of the gene's best ligand–receptor pair (0 if in no pair) |
  | Genetics | `gen_score` | Open Targets genetic-association score (max of IBD and Crohn's) |
  | Network | `rwr_score` | Mean degree-corrected RWR percentile across the four sources |
  | Network | `net_degree` | log(1 + STRING connections) |
  | Geneformer | `s3_z` | Knockout shift toward healthy as a z-score against null genes; 0 for untested genes. Left out if S3 is dropped |

- Kept in the table, never features: `label`, `mechanism_group` (fold grouping), S3 `tested`/`passed` flags, druggability, essentiality, clinical stage, exclusion reason.
- Normalisation, fitted on the training folds only inside a scikit-learn `Pipeline`: clip fold changes to ±5; cap −log10 P at 10; log-transform CPM and degree; then z-score every column with the training fold's mean and SD.
- Positives: the 92 S6 positives. Background: 50 random draws of 10× as many unlabelled genes from U.
- 5 folds grouped by `mechanism_group`. Positives get out-of-fold scores; unlabelled genes get the mean over folds.
- The seeds come from atlas and genetics, not labels, so network features need no rebuilding per fold.
- Used either as the tie-break in §6.1 or as the whole evidence ranking, **only if it wins the §7 test**.

---

## 7. Held-out test · Batuhan · Should

Run once the evidence ranking exists, before Submission 2. It answers "is our evidence ranking better than simpler alternatives?" using known targets the ranking never saw.

- **Candidates** (all over U, filters applied, no clinical block):
  1. DE baseline replica (pseudobulk DE CD vs healthy per focus label, up-regulated by padj, no filters);
  2. degree only (STRING connection count);
  3. **evidence count + RRF (default) = the final list before the diversity cap**.
- **Metric:** how many of the 92 S6 positives land in the top 100, and the median rank of all positives. With no clinical block, the final list itself is tested.
- **Decision, fixed now:** if 3 does not beat 2, network z gets dropped from s_k (direct scores only).
- **If Open Targets is not allowed** there are no labels: report only cohort agreement and leave-one-out stability (§9), and claim no predictive accuracy.

---

## 8. Filters ("avoiding certain genes") · Seoyeon

Applied before ranking, each with a reason in `results/filters/exclusions.csv`. Resolve `-1` duplicates by Ensembl ID.

- **Remove:** non-protein-coding; mitochondrial-encoded; ribosomal proteins (curated list, keep RPS6KA1); immunoglobulin/TCR segments (keep IGF1R); haemoglobin; technical sex markers (XIST, RPS4Y1, DDX3Y); IL17A, IL17RA (blockade worsened Crohn's). **Not** the 66 ambient-flagged genes in `results/de/de_summary.csv` (changed 28 Nov, Seoyeon): that flag marks likely contamination in the *focus-cell DE*, which S1 already drops; removing the genes from the ranking would also drop real targets of other cell types (CD3D, CD6, CDH1, BACH2), and targets are scored regardless of cell type.
- **Demote (lose one supporting source):** van den Brink dissociation-stress genes, cell cycle, histones, housekeeping (HSPA1A, FOS, JUN, MKI67, ACTB, GAPDH, B2M); DepMap common essentials (26Q3 `CRISPRInferredCommonEssentials.csv`, 2,263 genes) unless they have S5 support (genetic evidence in the top 5% of U; S6 is no longer used, decision 28 Nov). A gene is demoted at most once.
- Druggability, essentiality and inhibition-vs-activation are noted in the rationale for the top genes, never used to rank.

---

## 9. Checks before each submission · Batuhan

- 100 unique genes, ranks 1–100, header `rank,gene`, no blanks; 0 genes the filters remove.
- Report (as a test, not a target): how many S6 positives are in the top 100 and where TNF, IL23A, IL12B, ITGA4, ITGB7, JAK1, TYK2, S1PR1 and TNFSF15 rank.
- Evidence ranking: non-label genes OSM, IL23R, NOD2 and labelled OSMR, IL1B, MADCAM1 mostly in its top 300. If all are below 500, something is wrong in S4 or the network.
- Clearly different from the DE baseline replica (top-100 overlap reported).
- Spearman ρ(evidence score, degree) reported; ρ > 0.5 means hub bias remains: drop network z from s_k.
- **Cohort agreement:** rebuild S1 (and S2, S4) from Discovery only and from Replication only; report the overlap of the two evidence-block top 100s.
- **Leave one source out:** rebuild without each source in turn; report how many top-100 genes change.
- **S3 coverage:** every gene in U has a row in `s3_geneformer.csv` (tested or flagged untested); report how many top-100 genes change when S3 is left out.
- ≥ 8 of 12 mechanisms with ≥ 3 genes (once the diversity pass exists).
- §7 test result written into `results/eval/eval.md` (Submission 2).

---

## 10. Roles and timeline

| Person | Owns |
|---|---|
| **Dae** | S1 (Submission 1 from existing run, rerun for Submission 2), DE baseline replica, S2 myeloid states; one third of the S3 screen |
| **Batuhan** | Drug status: labels (done, test only); S5 genetics; gene universe + ID mapping, merge into the gene table, evidence ranking, §7 test, checks, export; one third of the S3 screen |
| **Seoyeon** | STRING network + per-source RWR with null (§5); S4; filters/exclusions, mechanism tags + diversity cap, rationale |
| **Pat** | Helical: S3 pilot (done) → shared set-up (cells, reference, null pool, gates) → one third of the screen → merge; second context if time |

### Code layout: `src/`, `external/`, `results/`

From now on we work in parallel, so **each stage has its own folder, and the stage's main CSV is the only interface between people**. Every stage uses the same name in three places:

| Folder | Holds | In git |
|---|---|---|
| `src/<stage>/` | the code for that stage: `run.py` (entry point, writes the main file) plus any helper modules only that stage uses | yes |
| `external/<stage>/` | **input data** that stage downloads or curates (databases, gene lists), plus `SOURCE.md`: URL, version, download date, SHA-256 | small files yes; files > 50 MB no (`SOURCE.md` says how to re-download) |
| `results/<stage>/` | **outputs** of that stage: the main file (named in the stage table below; usually `<stage>.csv`), any intermediate tables, and `README.md` (command, inputs used, date, row counts) | yes, except large binaries (h5ad, embeddings) |

```
ibd-target-ranker-hack-2026/
├── PLAN.md                         this plan
├── README.md
├── data/                           git-ignored: the atlas h5ad (shared by all stages)
├── scripts/                        existing one-off scripts (Open Targets pulls, labels, first-pass DE, exploration)
│
├── src/                            pipeline code: one folder per stage, run.py writes the main file
│   ├── __init__.py
│   ├── common.py                   Batuhan   the only shared module: paths, helpers, write_result()
│   ├── universe/                   Batuhan   run.py
│   ├── s1_de/                      Dae       run.py (score), pseudobulk.py (Sub 2 rerun)
│   ├── baseline_de/                Dae       run.py
│   ├── s2_states/                  Dae       run.py, proportions.py, markers.py
│   ├── s3_geneformer/              Pat       run.py (score), sample_cells.py, knockout.py, helical_jobs.py, split_genes.py
│   ├── s4_signalling/              Seoyeon   run.py, lr_pairs.py, donor_scores.py
│   ├── s5_genetics/                Batuhan   run.py
│   ├── network/                    Seoyeon   run.py, string_graph.py, rwr.py, null.py
│   ├── filters/                    Seoyeon   run.py
│   ├── mechanisms/                 Seoyeon   run.py
│   ├── ranking/                    Batuhan   run.py (rank + submission)
│   └── eval/                       Batuhan   run.py (§7 test), check_submission.py (§9)
│
├── tests/                          tests per stage, e.g. test_network.py (run: python -m tests.test_network, or pytest)
│
├── external/                       input data per stage (each folder has SOURCE.md)
│   ├── universe/                   Ensembl BioMart, HGNC
│   ├── s4_signalling/              LIANA consensus ligand–receptor pairs
│   ├── s5_genetics/                GWAS Catalog de Lange 2017 (fallback only)
│   ├── network/                    STRING v12 links + aliases (large files git-ignored)
│   ├── filters/                    DepMap essentials, van den Brink stress genes, Rb/Ig/TCR lists
│   └── mechanisms/                 hand-curated 12-mechanism panel
│
└── results/                        outputs per stage (main file + intermediates + README.md)
    ├── de/                         existing: first-pass DE, de_summary.csv          (do not overwrite)
    ├── opentargets/                existing: Open Targets 26.09 tables               (do not overwrite)
    ├── labels/                     existing: ibd_target_labels.csv (S6)               (do not overwrite)
    ├── universe/                   universe.csv
    ├── s1_de/                      s1_de.csv, pseudobulk/ (Sub 2 rerun)
    ├── baseline_de/                baseline_de.csv
    ├── s2_states/                  s2_states.csv, proportions_per_donor.csv, markers_<state>.csv
    ├── s3_geneformer/              s3_geneformer.csv, cells_sampled.csv, null_genes.csv, run_log.md, split/
    ├── s4_signalling/              s4_signalling.csv, pair_scores_per_donor.csv, pair_tests.csv
    ├── s5_genetics/                s5_genetics.csv
    ├── network/                    network_z.csv, graph_summary.md
    ├── filters/                    exclusions.csv
    ├── mechanisms/                 mechanisms.csv
    ├── ranking/                    gene_table.csv
    ├── eval/                       eval.md
    └── submissions/                submission_<n>.csv, rationale_<n>.md
```

The atlas (`data/`) is shared by all stages and is not copied anywhere. The existing `results/de/`, `results/opentargets/` and `results/labels/` stay where they are (written by `scripts/`, read by several stages); treat them as finished inputs and do not overwrite them.

| Stage | Owner | `src/<stage>/` | `external/<stage>/` (inputs) | `results/<stage>/` (outputs; main file first) |
|---|---|---|---|---|
| `universe` | Batuhan | `run.py` | Ensembl BioMart, HGNC | `universe.csv` |
| `s1_de` | Dae | `run.py`, `pseudobulk.py` | — (atlas, `results/de/`) | `s1_de.csv`; `pseudobulk/` = Sub 2 rerun tables (first pass in `results/de/` is kept) |
| `baseline_de` | Dae | `run.py` | — (atlas) | `baseline_de.csv` |
| `s2_states` | Dae | `run.py`, `proportions.py`, `markers.py` | — (atlas) | `s2_states.csv`; `proportions_per_donor.csv`, `markers_<state>.csv` |
| `s3_geneformer` | Pat | `run.py`, `sample_cells.py`, `knockout.py`, `helical_jobs.py`, `split_genes.py` | — (atlas, Helical; gene blocks written by `split_genes.py` to `results/s3_geneformer/split/`) | `s3_geneformer.csv`; `cells_sampled.csv`, `null_genes.csv`, `run_log.md` (job IDs, credits); knockout h5ad and embeddings git-ignored |
| `s4_signalling` | Seoyeon | `run.py`, `lr_pairs.py`, `donor_scores.py` | LIANA consensus pairs | `s4_signalling.csv`; `pair_scores_per_donor.csv`, `pair_tests.csv` |
| `s5_genetics` | Batuhan | `run.py` | GWAS Catalog de Lange 2017 (fallback only) | `s5_genetics.csv` (Open Targets read from `results/opentargets/`) |
| `network` | Seoyeon | `run.py`, `string_graph.py`, `rwr.py`, `null.py` | STRING v12 `protein.links.detailed`, `protein.aliases` | `network_z.csv`; `graph_summary.md` (cutoff used, genes connected, degree bins) |
| `filters` | Seoyeon | `run.py` | DepMap common essentials, van den Brink stress genes, ribosomal/Ig/TCR lists | `exclusions.csv` |
| `mechanisms` | Seoyeon | `run.py` | hand-curated panel of the 12 mechanisms (§6.2) | `mechanisms.csv` |
| `ranking` | Batuhan | `run.py` | — | `gene_table.csv` (every gene: all s_k incl. S3, n(g), RRF, block, final rank) |
| `eval` | Batuhan | `run.py`, `check_submission.py` | — | `eval.md` (§7 test, §9 checks) |
| `submissions` | Batuhan | (written by `src/ranking/run.py`) | — | `submission_<n>.csv`, `rationale_<n>.md` |

Helper modules inside a stage folder are imported only by that stage (`from src.network import rwr`), never by another stage. Run a stage from the repo root: `.venv/bin/python -m src.s4_signalling.run`. Each `run.py` docstring states what it reads and writes, as in `scripts/`. Helper file names above are suggestions; the owner may split their folder differently, but `run.py` is fixed. Existing `scripts/` stay where they are (their paths are hard-coded); new code for a stage goes in its `src/` folder, e.g. the Sub 2 DE rerun in `src/s1_de/pseudobulk.py`.

#### `src/common.py`: the one shared module · Batuhan

Every stage imports it; nothing else is shared. It holds only what all stages must do **the same way**, so the files can be joined by `src/ranking/run.py` without surprises:

| Part | Functions | Why it must be shared |
|---|---|---|
| Paths | `ROOT`, `ATLAS`, `external_dir(stage)`, `results_dir(stage)`; `DE_FIRST_PASS`, `OPENTARGETS`, `LABELS` for the existing folders | Nobody hard-codes paths |
| Gene key | `clean_ensembl()` (drops `.3` version suffixes), `atlas_genes()`, `symbol_to_ensembl()`, `ensembl_to_symbol()` (the 24 atlas `-1` duplicates map back to their true symbol; real symbols such as NKX2-1 stay) | One key everywhere, or genes fail to match when sources are joined |
| Universe U | `load_universe()`, `percentile_over_universe(scores)` (over every gene in U, ties averaged, no score = 0) | §4 rule; otherwise percentiles mean different things in different sources |
| Main files | `write_result(df, stage)`, `read_result(stage)`, `write_submission(genes, n)` | `write_result` refuses a file with missing columns, non-Ensembl or blank IDs, duplicated genes or out-of-range values (`direction`, `seed`, `action`, `mechanism`), so a broken file fails at its owner, not at the merge. `read_result` returns `None` for a stage not run yet. `write_submission` enforces 100 unique genes as `rank,gene` |

Usage in a stage:

```python
from src.common import ATLAS, external_dir, write_result
pairs = pd.read_csv(external_dir("s4_signalling") / "liana_pairs.csv")
...
write_result(df, "s4_signalling")   # → results/s4_signalling/s4_signalling.csv, checked
```

**Who changes it:** **nobody edits `common.py` on their own branch.** It is not frozen for ever: it changes when the contract changes (a new column, a new stage, a new check). Then (1) the contract table above is edited first and the team is told, (2) Batuhan makes the matching change in `common.py`, (3) everyone merges `origin/main`. If you need a helper only your stage uses, put it in your own stage folder instead. If `write_result` rejects your file, fix the file, not the check.

**When `common.py` must change with this table:** a required column is added, removed or renamed; an allowed value changes (`direction`, `seed`, `action`, the 12 mechanisms in §6.2); a stage or main file is added or renamed. **No change needed** for extra columns you append to your own main file (kept after the required ones) or for intermediate files in your stage folder.

**Sync check (automatic).** `src/check_contracts.py` reads the contract table above and the §6.2 mechanism panel, and compares them with `common.MAIN_FILES`, `SUBMISSION_COLS`, `DIRECTIONS`, `SEED_VALUES`, `ACTIONS` and `MECHANISMS` (en dashes and hyphens treated alike). It runs:
- **before each commit** that touches `PLAN.md` or `src/common.py`, via `.githooks/pre-commit`. **One-time setup per clone:** `git config core.hooksPath .githooks`. A mismatch blocks the commit; `--no-verify` only in an emergency;
- **on GitHub** for every push or pull request touching those files (`.github/workflows/contracts.yml`), so a clone without the hook is still caught;
- by hand: `.venv/bin/python -m src.check_contracts`.

So a contract change is one commit with both files: edit this table, edit `common.py`, run the check, commit, tell the team to merge `origin/main`.

#### Working rules and cautions (summary)

1. **Start of every block:** `git merge origin/main`. First time only: `git config core.hooksPath .githooks`.
2. **Write only in your own stage folders** (`src/<stage>/`, `external/<stage>/`, `results/<stage>/`). Read other stages only through their main file, via `common.read_result()`.
3. **Always save the main file with `common.write_result(df, stage)`**, never `df.to_csv` directly: the check is the point.
4. **Gene key is `ensembl_id` without version.** Map symbols with `common.symbol_to_ensembl()`; atlas `-1` names (RGS5-1) are duplicates, not genes.
5. **Never overwrite `results/de/`, `results/opentargets/`, `results/labels/`** (finished inputs from `scripts/`). The Sub 2 DE rerun goes to `results/s1_de/pseudobulk/`.
6. **Every external file gets a row in `external/<stage>/SOURCE.md`** (URL, version, date, SHA-256) before use. Files over 50 MB stay out of git (`.gitignore` covers STRING downloads and `*.h5ad`).
7. **Commit a header-correct main file early**, even with a few rows, so ranking can be wired up.
8. **Contract changes:** PLAN table first, then `common.py` (Batuhan), in one commit; the sync check must pass.
9. **Keep `results/<stage>/README.md` current:** command, inputs, date, row counts.
10. **`run.py` files are stubs** that raise `NotImplementedError` until their owner writes them; `src/ranking/run.py` must treat a missing main file as "source not available", not as an error.


**Main-file contracts** (key = `ensembl_id` without version; `symbol` always alongside; one row per gene):

| Main file | Columns |
|---|---|
| `universe.csv` | `ensembl_id, symbol, biotype, max_detect_frac, best_label` |
| `s1_de.csv`, `s2_states.csv`, `s4_signalling.csv`, `s5_genetics.csv` | `ensembl_id, symbol, score, direction, context, seed` (§4; `direction` ∈ up/down/none, `seed` ∈ 0/1) |
| `baseline_de.csv` | `ensembl_id, symbol, rank` |
| `network_z.csv` | `ensembl_id, symbol, degree, in_string, z_s1, z_s2, z_s4, z_s5` (blank z = source not run yet) |
| `exclusions.csv` | `ensembl_id, symbol, action, reason` (`action` ∈ remove/demote) |
| `mechanisms.csv` | `ensembl_id, symbol, mechanism` (one of the 12 in §6.2) |
| `s3_geneformer.csv` | `ensembl_id, symbol, tested, delta, z, ci_low, passed` |
| `gene_table.csv` | `ensembl_id, symbol`, then any columns `src/ranking/run.py` adds (all s_k, n(g), RRF, block, final rank) |
| `submission_<n>.csv` | `rank, gene` |

Intermediate files inside a stage folder are free-form: only the owner reads them.

**Rules that keep us independent:**
- **Write only inside your own stage folders** (`src/`, `external/`, `results/`). Read other stages only through their main file.
- **Commit a header-correct main file early**, even with a few rows, so `src/ranking/run.py` can be wired up before the real numbers exist.
- `src/ranking/run.py` treats a missing or empty main file as "source not available" (s_k = 0, no network z, no filters of that kind) and prints which inputs it used. The ranking must always run end to end.
- A schema change goes through the contract table first (edit PLAN.md, tell the team), then the code.
- Every new external file gets a line in that stage's `SOURCE.md` before it is used.
- One branch per person (`dae/…`, `batuhan/…`, `seoyeon/…`, `pat/…`); merge into `main` in small commits; merge `origin/main` before you start each block.
- **Tests** go in `tests/test_<stage>.py` and must run without pytest (`python -m tests.test_<stage>`); tests that need git-ignored files skip when those files are missing.
- **Ambient rule (all expression-based stages):** the 66 genes flagged `ambient` in `results/de/de_summary.csv` are contamination when measured inside focus cells. S1 leaves them untested, S2 and S4 ignore them in focus cells, and the filters do not remove them (§8).
- **No dependency file yet.** Versions differ between laptops: the project `.venv` has pandas 3.1, and `pydeseq2` 0.7 needs Python ≥ 3.12. Write code that runs on pandas 2 and 3.

**Saturday**
- [ ] **17:30** Agree this plan. Ask staff the §12 questions. Everyone merges `origin/main`.
- [ ] **17:30–19:00** S1 scores from existing run (Dae) · universe, S5, merge and ranking script (Batuhan) · STRING download and RWR, S4, filters (Seoyeon) · Helical round trip (Pat; done as the S3 pilot).
- [ ] **19:00** First ranking (direct scores, + network if ready); checks; rationale draft.
- [ ] **19:45** Export check. **20:00 Submission 1.**
- [ ] **Evening (stop by midnight):** network for all sources (Seoyeon), S2 and S1 rerun (Dae), diversity cap (Seoyeon), §7 test and ranking C (Batuhan); S3 pilot (Pat), then the full S3 screen split three ways (Dae, Pat, Batuhan) as soon as the pilot passes. Could tier only after these.

**Sunday**
- [ ] **08:30** Hard cut-off: anything not working is dropped. S3 in only if its gates passed and the screen covers all of U; rerun checks.
- [ ] **09:30** Freeze the list.
- [ ] **10:30** Final rationale. **11:00 Submission 2.**

Submission 2 = Submission 1 + whatever Should/Could items passed their checks. If S3 fails its gates or is incomplete, it is dropped as a source, and the rationale says so honestly.

**Submission 2 plan (decided 28 Nov, after the organisers' feedback).** Goal: a method that finds known targets *without being told about them*, makes the bioFMs central, and justifies one new target.

| # | Task | Owner | Grade | Status |
|---|---|---|---|---|
| 1 | Remove the clinical block in `src/ranking/run.py`: top 100 = evidence ranking + diversity cap; S6 read only by `src/eval/run.py` | Batuhan (or Seoyeon) | Must | ✅ Seoyeon 29 Nov: no S6 in `run.py`; `submission_2.csv` = evidence ranking after filters, S3 annotation only; diversity cap coded, applied once task 9 writes `mechanisms.csv`. S6 positives in top 100: 15 (Submission 1 with the clinical block: 43). Network z wired 10:40 → `submission_3.csv` (see "Submission 2 status") |
| 2 | Filters: drop the S6 part of the essential-gene exemption (genetics only); rerun | Seoyeon | Must | ✅ this change |
| 3 | §7 test on the final list (now testable): S6 hits@100 and median rank against the DE baseline and degree-only rankings; §9 checks incl. ρ(final score, degree) | Batuhan | Must | ✅ Seoyeon 29 Nov (in memory, `eval.md` not rewritten): table in "Submission 2 status" |
| 4 | S3 Geneformer: Dae's third → merge → review (blank the 66 ambient genes' S3 scores, coverage, gates) | Dae, then Seoyeon | Must | ✅ merged 29 Nov (8,949 tested, 168 passed); review found S3 support is mostly noise → task 5 |
| 5 | **scGPT check of the 168 Geneformer hits** (§4 S3b): same cells and nulls; S3 `score` kept only for confirmed genes. ~1 credit, quote first | Seoyeon | Should | ✅ 29 Nov: 6 of 164 confirmed (3.7%) vs nulls 4.0%, chance level; CCL11, CCL2, APOE agree in all three read-outs → task 5b |
| 5b | **Rebuild the S3 axis from all fibroblasts** (§4 S3c): one scGPT run (~0.45 credit), re-score the S3b knockouts; S3 stays a source only if hits beat nulls (binomial p < 0.05) | Seoyeon (Geneformer part: Pat, Dae, Batuhan) | Could | scGPT ✅ 29 Nov: axis stability 0.57 → 0.76 (gate 0.85 fails); hits 34.8% vs nulls 31.3% confirmed (p = 0.19) → S3 not a source. Geneformer axis ✅ stability 0.70 → 0.87 (passes); fibroblast screen re-run (7.15 credits) and re-scored: passed 2.6% vs nulls 3.3% (p = 1.0) → **S3 annotation only** |
| 6 | **Direction of intervention:** Geneformer *overexpression* screen for genes **down** in inflamed fibroblasts (do they move cells toward healthy?); report inhibit vs activate per top gene | Seoyeon / Pat | Should | ⬜ |
| 7 | Second cell context: knockout in inflammatory macrophages / S100A8/9⁺ cells | Pat | Could | ✅ Dae, 29 Nov: ITGA4⁺ macrophages, 148/8,922 passed (1.7%, chance level) → task 7b |
| 7b | **Check the macrophage screen like the fibroblast one** (§4 S3c continued): scGPT check of the 148 hits, new axis from all 9,782 ITGA4⁺ macrophages (scGPT + Geneformer), Geneformer re-score on it (Dae's embeddings) | Seoyeon (re-score: Dae) | Should | ✅ scGPT: stable axis 0.95, hits 16.2% vs nulls 22.1% (p = 0.97) → not a source; Geneformer re-score (Dae): 1.6% vs nulls 4.7%, p = 1.0 → **annotation only** |
| 8 | **Tractability and safety annotation** of the top 100 (location: surface / secreted / intracellular, protein class, broad essentiality): annotation only, never a ranking input | Seoyeon | Should | ⬜ |
| 9 | Mechanism tags (12 panel) and diversity cap | Seoyeon | Should | ❌ dropped (time); the Submission 2 top 100 spans 14 S6 mechanism groups without it |
| 10 | **Example target**: pick by the §11 criteria from the final list; write its story | Seoyeon | Must | ✅ CCL2: not an S6 positive; supported by S1, S2, S4, S5; the only top-100 gene confirmed by Geneformer, scGPT and the rebuilt axis; rank 3 (Sub 2) / 22 (Sub 3) |
| 11 | Rationale rewrite for the new framing (no tailored priors; bioFMs; filtering; example target); attach to the submission; prepare the video | Seoyeon (+ all) | Must | ✅ `rationale_2.md` (for `submission_2.csv`); video ⬜ |
| 12 | Fine-tuned Geneformer inflamed-vs-healthy classifier as an alternative knockout read-out | — | Could | ⬜ |

**Submission 2 status (29 Nov 10:40, Seoyeon).** Two candidates, one submission left. Both: filters applied (0 removed genes), S3 annotation only, no diversity cap, no S6 input.

| | `submission_2.csv` (direct scores) | `submission_3.csv` (§6.1, network z) | DE baseline | Degree only |
|---|---|---|---|---|
| S6 hits@100 / @300 | 15 / 23 | 16 / 32 | 4 / 10 | 1 / 7 |
| S6 mechanism groups@100 | 14 | 14 | 4 | 1 |
| S6 median rank | 1,610 | 738 | 7,072 | 3,763 |
| Top-100 overlap with DE baseline | 9 | 9 | | |
| ρ(RRF, STRING degree) | 0.11 | 0.39 (< 0.5) | | |
| Top-100 change, leave one source out (S1/S2/S4/S5) | 46/43/36/39 | 26/41/30/32 | | |
| Broad proxy hits@100 (S6 + Open Targets genetic/animal ≥ 0.5) / without genetics | 54 / 22 | 46 / 24 | 8 / 5 | 4 / 4 |

- The two lists share 44 genes. Network z brings in chemokines and their receptors (CXCL1/2/3/5/11/12, CCL5/8/11, CCR1/5, CXCR3), T cell signalling (CD28, CTLA4, PDCD1, ZAP70, IL2, IFNG), kinases (JAK3, SYK, PIK3CD, FYN, LYN) and NF-κB (NFKB1, RELA). It drops genes backed by DE and states alone (S100A8/9, LCN2, TGM2, AREG, EREG, GBP1/5) and NOD2, RIPK2, TNFSF15, PTGER4, CCR6. Watch genes: OSM 155→29, JAK1 3,326→111, TNF 1,051→551; NOD2 73→327, TNFSF15 76→333, OSMR 38→86.
- **`submission_4.csv` (29 Nov 11:10):** Dae's evidence-weighted RWR with S5 genetics added and the Geneformer weights left out (`src/network/evidence_rwr_s5.py`, variant `no_gf`, Dae's primary parameters; outputs in `results/network/evidence_rwr_s5/`). S6 hits@100 15, @300 28, 12 groups, median rank 901, broad proxy 61 (flattered: its genetic part is the same Open Targets data as the S5 weight), DE-baseline overlap 3, 0 interferon-response genes, 5 dissociation-stress genes kept (Dae's rule keeps demoted genes except housekeeping); 42 genes shared with Submission 3. With Geneformer kept (`with_gf`): 11 hits, 16 interferon-response genes. Rationale: `rationale_4.md` (example CCL2, rank 8).
- **`submission_5.csv` (29 Nov 11:15):** the same with the Geneformer weights kept (variant `with_gf`: DE, S2, LR, genetics, Geneformer fibroblast and macrophage). Reproduces Dae's main result exactly when genetics is left out. S6 hits@100 11, @300 20, 9 groups, median rank 996, broad proxy 52, DE-baseline overlap 12, 16 interferon-response genes, 12 demoted genes kept; 29 genes shared with Submission 3. Rationale: `rationale_5.md` (example CCL2, rank 38).
- **Network support in Submission 3 is liberal:** the top 5% of network z over U starts at z ≈ 0–0.1, so only 16–24% of network-supported genes have z ≥ 1.96. Requiring z ≥ 1.96 (checked afterwards, not adopted) gives 14 S6 hits@100 and median rank 1,471.
- Dae's evidence-weighted RWR (`results/network/evidence_rwr*.csv`, 29 Nov 03:29) is **not** a submission candidate: one walk on hand-weighted node scores that include the Geneformer z (annotation only since S3c), no S5, demotions not applied; 11 S6 hits@100.

**Cost (Helical price list):**
- scGPT (0.4 credits per job + 8e-6 per cell): check of the 168 Geneformer hits ~1 credit (done, 1.08); axis rebuild ~0.45 credit (§4 S3c); all testable genes would be ~9 credits (~4.5 at 30 cells per gene).
- Overexpression of about 2,000 down-regulated genes: about 1 credit.
- A second cell context: about 5 credits.
- The embedding runs on Helical's GPUs, so a local GPU does not speed it up. The bottlenecks are the upload (1.6 GB took 31 min) and the queue. Running scGPT ourselves on a Modal GPU is an alternative that uses no Helical credits.
- Get a credit quote and agree in chat before every paid run.

**After S3 lands (checklist, by Sunday 08:30):**
1. **S3 owners (Pat, Dae, Batuhan):** merge the three blocks into `results/s3_geneformer/s3_geneformer.csv` with `write_result` (one row per atlas gene; contract `ensembl_id, symbol, tested, delta, z, ci_low, passed`). Record the gates in `results/s3_geneformer/README.md`: donor-grouped AUROC ≥ 0.65, ≥ 95% of edited cells keep their identity, coverage of U. **If a gate fails or U is not fully covered, S3 is not merged as a source.**
2. **Review (Seoyeon, as for S1/S2):**
   - the contract and coverage of U;
   - that null genes and seeds are not filter-removed genes;
   - **the ambient rule**: knockouts of the 66 ambient genes in fibroblasts measure contamination, so their S3 score should be blank;
   - how many genes pass, and whether OSMR and IL1R1 (positive controls) do.
3. **Batuhan:** rerun the ranking and eval with S3 (direct percentile only; no network walk for S3). Report §9 leave-one-source-out, including **how many top-100 genes change without S3**, and the §7 test.
4. **Seoyeon:** rerun the diversity cap on the new top ~300. Fill the remaining rationale `[TBD]` slots: S3 AUROC, genes passed, top-100 change without S3, OSMR's S3 result and final rank.
5. **Batuhan:** export check (`check_submission.py`: 100 unique genes, `rank,gene`), then write `submission_2.csv`.
6. **Everyone:** freeze the list at 09:30; final rationale at 10:30; **Submission 2 at 11:00**.

---

## 11. Rationale template (≈ half a page)

1. **Data:** IBDverse terminal ileum, 343 donors, two cohorts; donor-level DE in fibroblasts, macrophages and monocytes; inflammatory monocyte/macrophage expansion; ligand–receptor signalling between all 57 cell types and the focus cells; IBD genetics.
2. **Ranking:** each line of evidence spread over the STRING network (experimental and database edges, random walk with restart, z-scored against degree-matched random seeds); genes ranked by how many independent lines agree, no hand-set weights; **no known targets injected**: clinical targets were held out and used only to test the list (state how many it recovers against DE-only and degree-only rankings); diversity across 12 mechanisms.
3. **bioFMs:** Geneformer in silico deletion on Helical of every testable gene in the atlas, with each Geneformer hit re-tested in scGPT and counted only if scGPT agrees, against expression- and DE-matched null genes, with identity and marker-only controls, used as a fifth line of evidence; state the AUROC, how many genes passed, and how many top-100 genes change without it.
4. **Genes avoided:** non-coding, ribosomal/mitochondrial, Ig/TCR, haemoglobin, sex markers, ambient and stress genes; essentials demoted; IL17A/IL17RA removed because blocking them worsened Crohn's; symptom-only drug targets not counted; failed-trial targets kept but ranked lower.
5. **Example target: a data-driven candidate, not a known drug target.** Criteria: not an S6 positive; support from several atlas lines (DE, myeloid states, signalling); a knockout shift toward healthy in both bioFMs; genetic or network support; replicated across cohorts; a tractable protein (surface, secreted or enzyme). Tell its story: cell type, signal, direction of intervention, risks. OSMR (known, failed in UC) is the fallback example.

---

## 12. Open questions for staff (ask now)

- [ ] Are Open Targets / GWAS / clinical-trial databases allowed? (Open Targets out → GWAS fallback for S5, no §7 test. All out → ranking C.)
- [ ] Exact CSV header; symbols or Ensembl IDs?
- [ ] What exactly is the DE baseline?
- [ ] Is a rationale needed with each submission?
- [ ] Coupon amount and where to redeem it (Pat's Helical account: 33 credits before the S3 pilot, ~31.7 after; the full screen needs ~5–6 in total).

**If things break:** Helical fails → submit without S3 · Geneformer AUROC < 0.65, or the screen cannot cover all of U → S3 dropped as a source, annotation only · STRING/RWR not ready → direct scores only (s_k = direct percentile) · PyDESeq2 rerun breaks → keep the first-pass DE · running late → drop from the bottom of the tier table; never drop filters or the export check.

---

References: PATH, doi.org/10.1038/s42004-026-02049-9 · RWR (Köhler 2008), doi.org/10.1016/j.ajhg.2008.02.013 · STRING scores, string-db.org/help/scores · Geneformer in-silico perturber, geneformer.readthedocs.io · IBDverse (Krzak et al., *Nat Genet* 2026), doi.org/10.1038/s41588-026-02634-7

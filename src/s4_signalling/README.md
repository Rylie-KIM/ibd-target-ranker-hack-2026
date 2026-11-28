# S4 ligand–receptor signalling: method notes

Owner: Seoyeon. PLAN §4 S4 is the specification; this note explains it and records decisions still open. The pair list and its sources are in `external/s4_signalling/SOURCE.md`.

## The question

**Which cell-to-cell signals become stronger or weaker in inflamed Crohn's tissue than in healthy tissue?** A gene taking part in such a signal gets S4 evidence. This is how genes made mostly outside the focus cells (TNF, TNFSF15, MADCAM1) enter the ranking.

## Inputs

1. **The pair list** `external/s4_signalling/lr_pairs.csv`.
   - It is a dictionary of ligand ("key") → receptor ("lock"), e.g. OSM → `IL6ST_OSMR`.
   - It has 3,058 pairs: LIANA `consensus` confirmed by ≥ 2 curated resources, plus CellPhoneDB v5, minus 721 definitely neuronal pairs (see below).
   - It holds no patient data and no cell types.
   - Rows with `ligand_type = small_molecule_via_enzyme` (e.g. PTGES → PTGER4 for prostaglandin E2) are scored the same way. The "ligand" value is the expression of the synthesising enzyme(s), and a multi-gene ligand such as `NT5E_SLC29A1` takes its lowest gene, like a complex.
2. **The atlas** `data/IBDverse_TI_atlas_300k_cells.h5ad`, opened directly as `common.ATLAS`. An `.h5ad` is one file that holds several tables, so there is nothing inside it to extract separately. S4 uses:

| Part of the h5ad | Content | Used for |
|---|---|---|
| `X` | raw UMI counts, 300,000 cells × 33,538 genes | expression of each ligand and receptor |
| `obs["individual_id"]` | donor of each cell | one value per donor |
| `obs["condition"]` | Healthy / CD_uninflamed / CD_inflamed | the two groups compared |
| `obs["label"]` | 57 cell types | sender and receiver cell types |
| `obs["cohort"]` | Discovery / Replication | cohort agreement check |
| `var["gene_ids"]` | Ensembl IDs | gene key |

The atlas is git-ignored (2.2 GB, above GitHub's limit). Each team member downloads it into `data/` from the URL in PLAN §3 and checks SHA-256 `cf1fbbb1115745fc4e7515f873e0c7a93c0cd9fde1c2c52379ff5f265dba979a` (`docs/data-pack.md`).

## Which cell pairs

The pair list is not cell-specific: **cell types are chosen at analysis time** (PLAN §4).
- **Direction 1:** sender = any of the 57 labels → receiver = a focus label.
- **Direction 2:** sender = a focus label → receiver = any of the 57 labels.
- Focus labels: Fibroblasts, Macrophages CD163-lo / CD163-hi / ITGA4+ / CCL3/4+ CXCL9/10+, Monocytes S100A8/9+ / SOD2+.

So one side is always a focus cell type: T cells → fibroblasts is included, T cells → B cells is not.

## The signal value: units and calculation

**Units: log-CP10k.** This is a relative expression scale, not a physical quantity; only the difference between groups is interpreted.

Worked example, OSM → OSMR, donor A, monocytes → fibroblasts:

1. **Raw counts.** Monocyte cell 1 has 3 OSM UMIs out of 5,000; cell 2 has 0 out of 2,000.
2. **CP10k**, to correct for how many RNAs each cell captured: cell 1 = 3 / 5,000 × 10,000 = 6.0; cell 2 = 0.
3. **log(1 + x)**, so a few very high cells do not dominate: cell 1 = 1.95; cell 2 = 0.
4. **Mean over that donor's cells of that type.** Donor A's monocyte OSM = 0.8; donor A's fibroblast receptor = 1.2.
   - The receptor is the complex `IL6ST_OSMR`, so it takes the lower of its subunits' means: the complex works only if every part is there.
5. **Signal = √(ligand × receptor)** = √(0.8 × 1.2) = 0.98.
   - It is 0 if either side is 0: no key or no lock, no signal.
   - The square root keeps the value on the log-CP10k scale.
6. **Repeat for every donor**, then compare inflamed (64) with healthy (232) donors with a Wilcoxon test. The 47 CD-uninflamed donors are not in this contrast.
7. **Repeat for every pair × cell-type combination.** Apply BH correction across all tests.
8. **Per gene**, take its best pair: `score` = −log10 p, `direction` = sign of the change, `context` = pair, cell types and role (ligand/receptor). Seeds: genes of pairs with BH < 0.1, top 100.

## Decided: minimum 5 cells per donor × cell type

A donor's mean over very few cells is noisy. PLAN §4 S4 requires ≥ 10 donors per arm but sets **no minimum number of cells per donor**. Counted on the atlas (28 Nov; full table in `results/s4_signalling/donor_cell_counts.csv`), only Healthy and CD_inflamed donors:

| Labels | Min cells 5 | Min cells 10 | Min cells 20 |
|---|---|---|---|
| 50 non-focus labels usable (≥ 10 donors per arm) | **48 / 50** | 32 / 50 | 8 / 50 |
| Fibroblasts, CD163-lo, CD163-hi, ITGA4+ macrophages | usable | usable | usable |
| Monocytes S100A8/9+ (healthy donors) | 26 → usable | 9 → **not usable** | 5 → not usable |
| Macrophages CXCL9/10+, Monocytes SOD2+ (healthy donors) | 8 / 4 → not usable | not usable | not usable |

**Why the non-focus labels collapse at 10:**
- The organisers capped each non-focus label at 1,915 cells per condition and spread them evenly over donors.
- That leaves **about 8 cells per healthy donor** (1,915 ÷ 232).
- So at a threshold of 10, many labels keep almost no healthy donors. CD4 memory T cells have 229 healthy donors with ≥ 5 cells but **none** with ≥ 10. This is a sampling artefact, not biology.

**Proposal: minimum 5 cells per donor × label, and ≥ 10 donors per arm (PLAN).**
- It keeps 48 of 50 senders and S100A8/9+ monocytes as a receiver.
- A noisier donor mean mainly costs power: it adds variance and does not bias the comparison toward false hits.
- The donor-level Wilcoxon test is robust to that noise.

CXCL9/10+ macrophages and SOD2+ monocytes barely exist in healthy tissue at any threshold. They cannot be compared inflamed vs healthy here; S2 covers them (PLAN trap 2).

**Approved 28 Nov (Seoyeon).** S1 uses ≥ 10 cells for pseudobulk DE; S4's per-donor values are a different calculation, so the thresholds need not match. Tell Dae.

## Decided: expression filter at 5%

**Rule.** Before testing, keep a pair × sender × receiver combination only if:
- the ligand is detected (≥ 1 UMI) in ≥ **5%** of the sender cells, and
- the receptor in ≥ **5%** of the receiver cells,
- in either Healthy or CD_inflamed.

For a complex, every subunit must pass. Not in PLAN; **approved 28 Nov (Seoyeon)**.

**Why a filter at all:**
1. **Fewer tests.** `lr_pairs.csv` is a whole-body dictionary (3,058 pairs after removing 721 neuronal ones), and there are about 57 × 7 × 2 cell-type combinations. Testing everything adds a large number of tests on signals that are not present in the gut, which makes the BH correction harsher on the real ones.
2. **No hits from near-empty genes.** For a gene seen in < 5% of cells, most donor means are exactly 0. A Wilcoxon test on mostly zeros can turn significant because of a handful of cells in a few donors.
3. **Standard practice.** CellPhoneDB and LIANA both default to a 10% expression proportion.

**Why 5% and not the usual 10%.** Measured on the atlas, 28 Nov. Values are the highest detection fraction over the 57 labels, taking the better of the two conditions. Full table: `results/s4_signalling/key_gene_detection.csv`.

| Gene | Highest detection (cell type) | Labels ≥ 10% | Labels ≥ 5% |
|---|---|---|---|
| TNF | 42% (T cells CD4+ memory CXCR6+) | 17 | 20 |
| TNFSF15 | 43% (Enterocytes mid villus) | 16 | 21 |
| MADCAM1 | 38% (Endothelial cells) | 1 | 3 |
| OSM | 24% (Monocytes SOD2+) | 3 | 3 |
| OSMR | 57% (Endothelial cells) | 3 | 3 |
| PTGES | 28% (Fibroblasts) | 4 | 6 |
| IL11RA | 13% | 5 | 21 |
| IL23A | 6.4% (T cells CD4+ naive) | **0** | 2 |
| IL12B | 1.2% | 0 | 0 |
| IL11 | 2.3% (Fibroblasts) | 0 | 0 |

- **TNF is safe.** It is low in the focus cells (`docs/data-pack.md`: ≤ 3%) but well detected in T cells, which are senders in direction 1. The main S4 axes (TNF, TL1A, MAdCAM-1, OSM–OSMR, PGE2–EP4) pass at either threshold.
- **5% matches the gene universe U** (PLAN §4: detected in ≥ 5% of cells of at least one label). The same rule then applies across the pipeline, and 5% keeps more borderline signals than 10% (e.g. IL11RA: 21 labels instead of 5).
- **What no threshold rescues.** IL-23 (`IL12B_IL23A`: IL12B reaches only 1.2%) and IL11 (2.3%) are barely captured by 10x in this atlas. Without a filter their tests would rest on a few cells. They should not come from S4: IL23A/IL12B are in the clinical block, and IL-23 genetics (IL23R) is in S5. The rationale should state this honestly.

**Alternative considered: no filter.** It keeps IL11 and IL-23 in the tests but cannot make them reliable, and it pays the full multiple-testing cost of thousands of absent signals. Rejected.

## First runs (28 Nov) and the neuronal-signal decision

`run.py` works end to end in about 30 s, using a cached per-donor table in `data/cache/`.

**Expression is pseudobulk.** Counts are summed per donor × cell type and normalised once, not averaged per cell. Reason: inflamed cells capture more RNA (median 1.12×, fibroblasts 1.45×), which raises per-cell averages of almost every gene. Results barely changed after the switch, so depth was not the main driver.

**Run 1, with the full 3,779-pair list:**
- 81,350 tests, 851 scored genes, 100 seeds.
- About 49% of tests had BH < 0.1, and about 89% of those were "up". With 64 inflamed and 232 healthy donors the test has a lot of power, and inflamed tissue shifts many genes. Each gene has a median of 83 chances (pairs × cell types) to find a "best" test.
- **14 seeds were neuronal synapse genes:** GLS/SLC1A3 → GRIN1/GRIN2B/GRIN2D, NRXN/NLGN/CLSTN, GRIK. For example, GRIN2B in bottom-villus goblet cells rises from 1.1% to 5.5% detection and only just passes the 5% filter.
- **Requiring both cohorts did not fix it.** Neuronal tests replicated in Discovery and Replication (254 of 665), while OSM→OSMR (0 of 3) and MAdCAM-1 (0 of 16) did not.
- **A 10% filter was a poor trade.** It left 5 neuronal seeds but dropped IL1B from rank 20 to 514.

### How neuronal genes became seeds in an atlas without neurons

Worked case: `GLS_SLC1A3 → GRIN1_GRIN2B`, ITGA4+ macrophages → bottom-villus goblet cells. Four effects add up.

1. **Neuronal genes are detected at low levels outside neurons.** In goblet cells, GRIN1 (NMDA receptor) is detected in 10.9% of healthy cells and 12.0% of inflamed cells. GRIN2B rises from **1.1% to 5.5%**, which only just passes the 5% filter. Whether this is real expression or measurement noise cannot be told from this data.
2. **The "ligand" is a ubiquitous metabolic enzyme.** CellPhoneDB v5 represents glutamate by the genes that make or export it, glutaminase (GLS) and a glutamate transporter (SLC1A3). In ITGA4+ macrophages GLS is detected in 79–82% of cells and SLC1A3 in 11–17%. GLS is present in almost every cell type, so "cell X sends glutamate" passes the filter for almost any sender.
3. **A change on one side is enough, and power is high.** The signal is √(ligand × receptor), so a rise in the receptor alone raises it. With 64 inflamed against 232 healthy donors, the small GRIN2B rise reaches p ≈ 10⁻²⁵.
4. **Many chances, and the whole pair shares the score.**
   - There were 400 glutamate pairs: several GRIN/GRIK subunits × many sender cell types. The median gene had 83 tests, and S4 keeps each gene's single best test, so extreme values get picked.
   - Every gene in a significant pair receives that pair's score, ligand and receptor alike. GLS and SLC1A3 became seeds through GRIN2B even though they barely changed themselves. This is how 14 genes entered at once.

**Conclusion.** A small, uncertain receptor change in goblet cells, combined with an enzyme read as "glutamate secretion", produced a signal that looks neuronal but is not. If the GRIN2B change is real, S1 (DE) captures it; S4 has no basis to call it neuronal signalling.

### Decision: remove definitely neuronal signals (applied in `lr_pairs.py`, rule C; approved 28 Nov, Seoyeon)

**Does the gut have neurons? Yes.** The gut has its own nervous system, the enteric nervous system, with hundreds of millions of neurons in the submucosal and myenteric plexuses. **This dataset has none.** None of the 57 atlas labels is a neuron or a glial cell. The samples are mucosal biopsies, and the neuron cell bodies sit deeper, in the submucosa and muscle layer. Their nerve fibres reach the mucosa, but dissociated single-cell sequencing captures cell bodies, not fibres.

**Why removing them is still right.**
- S4 can only test signals between cell types that are in the atlas. A glutamate "synapse" from a macrophage to a goblet cell is not neuronal transmission: GLS is a metabolic enzyme present almost everywhere, used here as a proxy for glutamate.
- Real neuron–immune signalling in IBD (e.g. acetylcholine, VIP and CGRP from nerves) cannot be tested here, because the neurons that send it are missing. **The rationale should say this is out of reach of the dataset**, not that it does not matter.

**"Neuronal" does not mean "impossible in gut cells".** The removed classes are glutamate, GABA and glycine signalling, plus synapse organisers (neurexin, neuroligin, LRRTM, SLITRK, calsyntenin, teneurin). They are neuronal in the sense that their main known role is transmission at synapses between neurons. Some of them are also reported outside neurons, for example glutamate and GABA receptors on T cells and macrophages. So the removal is a **trade-off, not a claim that these signals cannot exist in the gut**:
- **What we lose:** possible real non-neuronal glutamate or GABA signals among immune and epithelial cells.
- **Why we accept it:** in this resource the "ligand" is inferred from ubiquitous metabolic genes (GLS for glutamate), so a positive result cannot be told apart from an artefact. The first run showed exactly that, with 14 non-credible seeds.
- **What still captures real changes:** if a receptor gene such as GRIN2B truly changes in goblet cells, S1 (DE) still sees it. Only its interpretation as a cell–cell signal is dropped.
- Synapse organisers (neurexin–neuroligin and similar) are the clearest case: they physically build synapses between neurons.

**What was removed: 721 pairs**

| Removed by | Pairs |
|---|---|
| CellPhoneDB v5 class "Signaling by Glutamate" | 400 |
| "Signaling by GABA" | 238 |
| "Signaling by Neuroligin" | 15 |
| "Signaling by Leucine-Rich Repeat Transmembrane Neuronal Protein" (LRRTM) | 14 |
| "Signaling by SLIT and NTRK-like protein" (SLITRK) | 12 |
| "Signaling by Teneurin" | 12 |
| "Signaling by Neurexin" | 10 |
| "Signaling by Calsyntenin" | 9 |
| "Signaling by Glycine" | 8 |
| Gene family match on remaining rows (GRIN, GRIK, GRIA, GRID, GRM, GABR, GLRA/B, NRXN, NLGN, LRRTM, SLITRK, CLSTN) | 3 |
| **Total** | **721** |

**Kept on purpose**, because atlas cells make them or they have known non-neuronal roles:
- serotonin and melatonin (enterochromaffin cells);
- acetylcholine and choline acetyltransferase (tuft cells);
- histamine (mast cells);
- somatostatin, neurotensin and other gut peptides (enteroendocrine cells);
- catecholamines, ephrins, semaphorins, neurotrophins.

SLURP1→CHRNA7 is also kept: an epithelial ligand acting on a macrophage nicotinic receptor, not neuronal. TENM2/3 remain as seeds through teneurin–latrophilin (ADGRL) pairs that are not classed as teneurin signalling. Latrophilins are also expressed outside neurons, so these were left in.

### Run 2, with the cleaned 3,058-pair list (current results)

| | Run 1 (3,779 pairs) | **Run 2 (3,058 pairs)** |
|---|---|---|
| Genes in the pair list | 1,426 | 1,337 |
| Tests | 81,350 | 79,389 |
| Scored genes | 851 | 808 |
| Neuronal seeds | 14 | **0** |

**Rank of key genes:**

| Run | CXCL9 | IL1B | ITGA4 | ITGB7 | PTGER4 | TNF | TNFSF15 | MADCAM1 | OSM | OSMR |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | 20 | 66 | 155 | 200 | 309 | 385 | 501 | 660 | 685 |
| 2 | 1 | 14 | 52 | 135 | 179 | 282 | 357 | 472 | 628 | 652 |

**Run 2 seeds** include CXCL9/10/2/3 and CXCR2/3, IL1B–IL1R1/IL1RAP/IL1RN, ICAM1/2, ITGA4, ITGAM, ITGB2, CD274 (PD-L1), PDCD1 (PD-1), CTLA4, CD80, IL7–IL7R, SAA1–FPR2, LCN2, ALOX5/ALOX5AP, LTC4S, THBS1 and WNT5A–ROR1/2. Full list: `seed == 1` in `results/s4_signalling/s4_signalling.csv`.

**Still open:**
- IL23R is not scored: its ligand IL12B_IL23A fails the 5% filter.
- OSM/OSMR rank low: their best tests (S100A8/9+ monocytes → fibroblasts) have few healthy donors.

**Note for the ranking (Batuhan).** S4 scores only about 800 genes. In the evidence ranking a source "supports" a gene in the top 5% of U (PLAN §6.1), and 5% of U may be about as many genes as S4 scores at all. If so, almost every S4-scored gene counts as support, so which genes pass the filter matters more than their order. Check this once U exists.

## Ambient rule (28 Nov, review of S1/S4/S5)

**Problem.** The 66 genes flagged `ambient` in `results/de/de_summary.csv` are at least 20× higher in another lineage than in the focus cells. RNA from the cells that really make them, for example antibody RNA from plasma cells, floats into the focus-cell droplets. Measured **inside fibroblasts or macrophages**, their signal is contamination. Measured in their own cell types, it is real.

**What happened.** S4 had no rule for this, and 5 genes got their best S4 test from contamination inside a focus cell:
- CD2, a seed, measured in ITGA4⁺ macrophages;
- CDH1 and CD22, also in ITGA4⁺ macrophages;
- CD96 and CATSPERB, in fibroblasts.

**Rule.** A pair whose ligand (or receptor) contains an ambient gene cannot pass the expression filter when the sender (or receiver) is a focus label. In every other label it is tested as usual. Code: `ambient_genes()` and the `lig_pass` / `rec_pass` masks in `run.py`.

**Effect.**
- Scored genes go from 808 to 805 (lost: CATSPER2, CATSPERB, CCR4).
- Seeds: CD2 and CD58 out, CD38 and EPHA4 in.
- The remaining ambient genes are now measured in their own cell types: CD2 in plasma cells, CDH1 in enterocytes, CD6 in T cells, CCL5 in B cells.

**Same rule elsewhere.**
- **S1** measures only focus cells, so all 66 genes should have their DE evidence set to 0. The ranking's S1 fallback (first-pass DE) already drops them; Dae's rerun (`origin/DE`) does not yet.
- **S2** also measures focus cells and needs the same rule.
- S5 uses no expression.
- The filters stage does not remove these genes (PLAN §8).

## No train/test split, and why

S4 fits no model: it compares two groups of donors with a statistical test, so there is nothing to train and nothing to overfit in the machine-learning sense. Its safeguards are:

1. **Donors as the unit.** One value per donor, not per cell.
2. **Cohort agreement** (PLAN §9). Rerun S4 on Discovery donors only and on Replication donors only, and report how far the top genes overlap.
3. **The held-out test** (PLAN §7). The final ranking is scored against the 92 clinical targets it never saw.

The only real train/test split in the plan is the learned model (§6.3). It splits **genes**, grouped by mechanism, not donors.

## Output

`results/s4_signalling/s4_signalling.csv` via `common.write_result(df, "s4_signalling")`, with columns `ensembl_id, symbol, score, direction, context, seed`. Intermediate tables, all free-form and in the same folder:
- `pair_scores_per_donor.csv`
- `pair_tests.csv`
- `donor_cell_counts.csv`

# S4 ligand–receptor signalling: method notes

Owner: Seoyeon. PLAN §4 S4 is the specification; this note explains it and records decisions still open. The pair list and its sources are in `external/s4_signalling/SOURCE.md`.

## The question

**Which cell-to-cell signals become stronger or weaker in inflamed Crohn's tissue than in healthy tissue?** A gene taking part in such a signal gets S4 evidence. This is how genes made mostly outside the focus cells (TNF, TNFSF15, MADCAM1) enter the ranking.

## Inputs

1. **The pair list** `external/s4_signalling/lr_pairs.csv`.
   - It is a dictionary of ligand ("key") → receptor ("lock"), e.g. OSM → `IL6ST_OSMR`.
   - It has 3,779 pairs: LIANA `consensus` confirmed by ≥ 2 curated resources, plus all of CellPhoneDB v5.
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

## Open decision: minimum cells per donor × cell type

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

**To agree with Dae** (S1 uses ≥ 10 cells for pseudobulk DE; S4's means are a different calculation, so the thresholds need not match).

## Open proposal: expression filter

Before testing, keep a pair × cell-type combination only if the ligand is detected (≥ 1 UMI) in ≥ 10% of the sender cells and the receptor in ≥ 10% of the receiver cells, in either group. This drops signals that are not there (e.g. neurotransmitter pairs in immune cells), reduces the number of tests and so the BH burden. Not in PLAN; to agree with Dae.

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

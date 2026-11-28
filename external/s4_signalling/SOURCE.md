# external/s4_signalling: sources

Ligand–receptor pairs for S4 (PLAN §4). Owner: Seoyeon. Last updated 28 Nov 2026.

How S4 uses these pairs (signal per donor, units, thresholds) is in `src/s4_signalling/README.md`.

## Files

| File | Source | Version | Downloaded | SHA-256 | In git |
|---|---|---|---|---|---|
| `lr_pairs.csv` | **S4 input.** Built by `src/s4_signalling/lr_pairs.py`: (A) LIANA `consensus` pairs confirmed by ≥ 2 curated resources ∪ (B) CellPhoneDB v5 original interactions, minus (C) 721 definitely neuronal pairs | liana 1.10.0 + CellPhoneDB v5.0.0 | 2026-11-28 | `b55f4a4d612e663b0c3d882246da9dadba346ede453ceee6e0d247de629ede8e` | yes |
| `lr_pairs_all.csv` | Every LIANA `consensus` pair with `n_curated`, `curated_in` (audit trail for filter A) | liana 1.10.0 | 2026-11-28 | `ed540fc875905d7d51a9e0969d76b7d4abbdc004366324396ae1f5c30ca23a61` | yes |
| `cellphonedb_v5/interaction_input.csv` | github.com/ventolab/cellphonedb-data, release `v5.0.0` (2023-10-31), `data/` | v5.0.0 | 2026-11-28 | `3cf0ceace45dcb42478f0e6a7be9a50104794eac68d731f7c82d4c13325175ab` | yes |
| `cellphonedb_v5/complex_input.csv` | same | v5.0.0 | 2026-11-28 | `c761b75f5438d5b23f9fefa5ddaac84acb127fe5dd72fe931d5c07d8a557b362` | yes |
| `cellphonedb_v5/gene_input.csv` | same | v5.0.0 | 2026-11-28 | `538fff62a77d9077e0307337552bed087817632da015c620f17666d088066623` | yes |
| `cellphonedb_v5/protein_input.csv` | same | v5.0.0 | 2026-11-28 | `322f277963ca2fc879c97660eb1409478603a3d2d7442c6606bce79a45f14ae2` | yes |

Download URL pattern: `https://raw.githubusercontent.com/ventolab/cellphonedb-data/v5.0.0/data/<file>`.

## What the files are

They contain **no patient data**. Each is a dictionary of which ligand ("key") binds which receptor ("lock") in humans, compiled by other research groups from published experiments. Rows say nothing about cell types. Cell types and patients come in only when S4 looks up each gene's expression in the atlas (`data/IBDverse_TI_atlas_300k_cells.h5ad`).

| File | Rows | Use |
|---|---|---|
| `lr_pairs.csv` | **3,058 pairs, 1,337 genes** | **The list S4 reads** |
| `lr_pairs_all.csv` | 4,620: the whole LIANA `consensus` list | Audit only: which curated resources confirm each consensus pair, i.e. why it was kept or dropped |
| `cellphonedb_v5/` | CellPhoneDB's own release tables | Raw input for part B |

**`lr_pairs.csv` columns:**

| Column | Meaning |
|---|---|
| `ligand`, `receptor` | Genes. Complex subunits are joined by `_` in alphabetical order (`IL6ST_OSMR` = OSMR + gp130; `IL12RB1_IL23R`). PLAN's rule "a complex takes its lowest subunit" applies |
| `source` | `consensus`, `cellphonedb_v5`, or both |
| `n_curated`, `curated_in` | How many and which of the 4 curated resources (CellChatDB, ICELLNET, connectomeDB2020, CellPhoneDB v5) list the pair |
| `ligand_type` | `protein`, or `small_molecule_via_enzyme` (see below) |
| `v5_directionality`, `v5_classification` | CellPhoneDB v5 annotation, e.g. `Ligand-Receptor` / `Signaling by Prostaglandin` (blank for consensus-only rows) |

**Composition** (after removing neuronal pairs):
- By source: 1,314 rows in both sources, 1,261 in CellPhoneDB v5 only, 483 in consensus only.
- By ligand type: 2,676 protein ligands and 382 small-molecule ligands.
- 11 genes are absent from the atlas, so S4 cannot measure them: CMKLR2, GNRHR2, KIR2DL2, KIR2DL5A, KIR2DS4, KIR3DS1, MT-RNR2, PRXL2B, TAFA1, TAFA4, TAFA5.

**Neuronal pairs removed (rule C, 28 Nov): 721 of 3,779.**
- Of these, 718 are CellPhoneDB v5 rows classed as glutamate, GABA or glycine signalling, or as synapse organisers (neuroligin, neurexin, calsyntenin, LRRTM, SLITRK, teneurin). The other 3 matched neuronal gene families.
- Reason: the atlas contains no neurons (mucosal biopsies). The first S4 run nevertheless made 14 seeds out of these pairs, such as GLS/SLC1A3 → GRIN.
- The gut does have neurons (the enteric nervous system), but they sit below the mucosa and are not in this dataset.
- This reverses the earlier "keep neurotransmitter rows" choice. Details and the list of signals deliberately kept are in `src/s4_signalling/README.md`.

**Small-molecule ligands.** CellPhoneDB v5 represents a non-protein signal by the genes of the enzymes or transporters that make it. For example, prostaglandin E2 is shown as PTGES, PTGES2 or PTGES3, and adenosine as NT5E + SLC29A1. **The enzyme's expression stands in for the amount of the molecule; the molecule itself is not measured.** The rationale must say so.

## What LIANA is

LIANA (LIgand-receptor ANalysis frAmework; Saez-Rodriguez lab, Dimitrov et al., *Nature Communications* 2022; `pip install liana`) packages two things.

1. **Resources:** 17 ligand–receptor lists, among them CellPhoneDB, CellChatDB, ICELLNET, connectomeDB2020 and `consensus`. `consensus` is LIANA's merge of several lists, built on the OmniPath database.
2. **Scoring methods:** CellPhoneDB-style, CellChat-style, rank aggregate and others.

**We use only the resources** (PLAN §2: "LIANA scoring methods (resource only)"). LIANA's methods score cell-type clusters with cells as the unit. PLAN requires the donor as the unit: one signal value per donor, then inflamed donors against healthy donors. S4 therefore does its own scoring (`src/s4_signalling/README.md`).

## Choice and rationale

**`lr_pairs.csv` = (A) LIANA `consensus`, keeping pairs that at least 2 of 4 curated resources also list, ∪ (B) every interaction in CellPhoneDB v5 original.**

### Step 1: comparing the LIANA resources

Ten resources bundled in liana 1.10.0 were compared on 18 IBD-relevant pairs:
- **Drug-target axes:** TNF→TNFR1, TNF→TNFR2, TL1A→DR3, MAdCAM-1→α4β7, IL-23 (single subunit and full complex).
- **Signals already seen in this data:** OSM→OSMR (single subunit and with gp130), IL1B→IL1R1, CXCL9→CXCR3.
- **Other standard cytokines and adhesion:** IL6→IL6R, IL11→IL11RA, IL13→IL13RA2, VCAM1→α4β1, IFNG→IFNGR, IL10→IL10R, IL22→IL22RA1, CSF1→CSF1R.

The 18 pairs are a **sanity checklist, not the set of IBD pairs**. S4 tests every pair in the list, and the data decide which ones change in disease. The checklist only makes sure a resource does not miss axes known for decades. It deliberately does **not** use the 92 held-out clinical labels (PLAN §7): choosing the resource by them would leak the test into the ranking. The rationale should say "the resources were checked for the presence of well-known IBD axes only".

| Resource | Pairs | Genes | Rows with complexes | Checklist pairs found |
|---|---|---|---|---|
| consensus | 4,620 | 1,876 | 24% | 18/18 |
| cellchatdb | 1,912 | 944 | 48% | 17/18 (no VCAM1–α4β1) |
| cellphonedb (liana copy) | 1,223 | 924 | 36% | 15/18 (**no TNF→TNFR1/TNFR2**) |
| icellnet | 738 | 567 | 56% | 18/18 |
| connectomedb2020 | 2,266 | 1,412 | 0% | 18/18 |
| ramilowski2015 | 1,889 | 1,227 | 0% | 18/18 |
| celltalkdb | 3,392 | 1,592 | 0% | 18/18 |
| baccin2019 | 1,648 | 1,037 | 6% | 16/18 |
| cellcall | 1,123 | 457 | 30% | 15/18 |
| guide2pharma | 665 | 536 | 0% | 15/18 |

**Why `consensus`, filtered:**

1. **Coverage.** It contains all 18 checklist pairs. This matters because S4 is how genes expressed mostly outside the focus cells (TNF, TNFSF15, MADCAM1) enter the ranking (PLAN §3, trap 5).
2. **Complexes are encoded.** IL-23, OSM and α4β7 are kept as complexes, so the lowest-subunit rule can be applied. Resources with 0% complex rows cannot do this.
3. **The raw list is noisy.**
   - 1,482 of its 4,620 pairs appear in no curated resource. Examples are TNF→TRAF2 and TNF→TRADD, which are intracellular adaptors, not receptors.
   - S4 scores each gene by its *best* pair, so a gene with many spurious partners gets many chances at a small p value.
   - Keeping only pairs confirmed by ≥ 2 curated resources leaves TNF with TNFR1 and TNFR2 only.
4. **No single curated resource is enough on its own.**
   - LIANA's CellPhoneDB copy lacks TNF→TNFR1/TNFR2.
   - CellChatDB lacks VCAM1→α4β1.
   - ICELLNET is cytokine-focused and small.

### Step 2: CellPhoneDB v5 original (audited 28 Nov, adopted)

LIANA's CellPhoneDB copy looked wrong: it lacks TNF→TNFR1/2 and pairs TNF with FFAR2, FLT4 and NOTCH1. The original release was therefore checked.

| | LIANA's CellPhoneDB copy | **CellPhoneDB v5 original** |
|---|---|---|
| Interactions | 1,223 | **2,911** (2,508 ligand–receptor, 242 adhesion, rest other) |
| Genes | 924 | **1,354** |
| 16 key IBD pairs | TNF→TNFR1/2 missing | **16/16** |
| TNF partners | FFAR2, FLT4, NOTCH1 and others | **TNFR1, TNFR2 only** (correct) |
| Non-protein ligands | none | **yes** (189 entries, via enzymes) |

**What v5 adds.** Before the merge, 1,562 of v5's 2,911 interactions were missing from our list. 870 of them are neurotransmitter signals. The other 692 include **IBD-relevant signals S4 could not see before**:

| Signal | Entry (enzyme → receptor) | Why it matters |
|---|---|---|
| Prostaglandin E2 → EP4 | PTGES / PTGES2 / PTGES3 → **PTGER4** | PTGER4 is a **Crohn's disease GWAS risk gene** |
| Retinoic acid | ALDH1A1 → RARA (+RXRA) | Imprints gut-homing of immune cells |
| Adenosine | NT5E (CD73) + SLC29A1 → ADORA2A and others | Anti-inflammatory axis |
| Leukotrienes | DPEP1/2 → CYSLTR1/2 | Inflammatory mediators |

**How the merge is done:**

1. **The vote uses the v5 original.** In filter A, LIANA's CellPhoneDB copy is replaced by the v5 original. With the faulty copy, 1,536 consensus pairs passed; with the original, 1,816 pass.
2. **All v5 interactions are added without a second source.** v5 is manually curated per interaction (curator, PMID). The "≥ 2" rule exists only to clean LIANA's automatically merged `consensus`.
3. **Orientation.** For v5 `Ligand-Receptor` rows, `partner_a` is the ligand and `partner_b` the receptor; the protein annotation agrees in 2,002 rows against 79. Adhesion, ligand–ligand, receptor–receptor and gap-junction rows are symmetric and are kept in both directions (e.g. MAdCAM-1 ↔ α4β7).
4. **Neurotransmitter rows were first kept, then the definitely neuronal ones were removed** (rule C). The first S4 run showed they do not drop out on their own: 14 of 100 seeds came from glutamate and synapse pairs. See "Neuronal pairs removed" above.
5. **Duplicates are merged.** Subunits are sorted alphabetically, so the same pair from both sources becomes one row (`source` = both). No duplicate (ligand, receptor) rows remain.

The script stops with an error if any of 17 required pairs is missing: the 16 checklist pairs plus PTGES→PTGER4.

## Known gaps: these targets cannot come from S4

- **S1PR1** (ozanimod, etrasimod): its ligand S1P is a lipid. Neither the LIANA resources nor CellPhoneDB v5 include S1P signalling.
- **JAK1, TYK2**: intracellular kinases, not ligands or receptors.
- **IL23A**: present in the pair list, but barely detected in the atlas (`docs/data-pack.md`), so its S4 score will be weak.

These enter through S5 genetics, the network walk (§5) and the clinical block (§6.2). The rationale should say so. IL-17A/F, IL-36G, IL-33 and IL-18 were checked: they are in `lr_pairs.csv`.

## Other options considered

| Option | Status |
|---|---|
| CellPhoneDB v5 original | **Adopted** (Step 2) |
| CellChatDB v2 original (CellChat package) | Not checked. Newer than LIANA's copy; reportedly adds some non-protein signals |
| OmniPath queried directly | Not checked. It is the raw material of LIANA `consensus`, so little difference is expected |
| NicheNet ligand–target prior | Different purpose: it models downstream target genes. Out of scope (PLAN §2) |
| Metabolite signalling resources (e.g. MEBOCOST) | Not checked. Would be the route to S1P/S1PR1; uncertain value for the time |

## Reproduce

```bash
pip install liana==1.10.0              # not in the project .venv by default
python -m src.s4_signalling.lr_pairs   # from the repo root; rewrites lr_pairs.csv and lr_pairs_all.csv, prints SHA-256
```

The CellPhoneDB v5 tables are read from `cellphonedb_v5/` in this folder. If they are missing, re-download them with the URL pattern above and check the SHA-256 values in the Files table.

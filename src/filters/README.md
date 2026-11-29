# Filters: method notes

Owner: Seoyeon. The specification is PLAN §8; sources and checksums are in `external/filters/SOURCE.md`. Run with `.venv/bin/python -m src.filters.run` (about 3 s).

## What it does

Every atlas gene (33,538) is checked against fixed rules. Genes that match are written to `results/filters/exclusions.csv` with columns `ensembl_id, symbol, action, reason, rule, hgnc_match`. The ranking (`src/ranking/run.py`, Batuhan) then acts on them:

| Action | Effect in the ranking (PLAN §6.1) |
|---|---|
| `remove` | Gene is never ranked |
| `demote` | Gene loses one supporting source (at most once) |

**Gene identity comes from HGNC**, the official human gene catalogue: protein-coding or not, and gene families (ribosomal, histone, haemoglobin, immunoglobulin, TCR). Atlas genes are matched by Ensembl ID (25,707), then symbol (85), then previous symbol (100). The 7,646 with no HGNC record are mostly clone-named non-coding genes such as `AL627309.1`, and count as not protein-coding.

## Rules and counts (28 Nov run)

| Action | Rule | Source | Genes |
|---|---|---|---|
| remove | not protein-coding | HGNC locus group | 14,416 |
| remove | immunoglobulin / TCR segment | HGNC locus type | 642 |
| remove | cytoplasmic ribosomal protein | HGNC "L/S ribosomal proteins" | 89 |
| remove | mitochondrially encoded | `MT-` symbols | 13 |
| remove | haemoglobin subunit | HGNC "Hemoglobin subunits" | 10 |
| remove | technical sex marker | XIST, RPS4Y1, DDX3Y | 3 |
| remove | blockade harmful in Crohn's | IL17A, IL17RA | 2 |
| demote | common essential gene | DepMap 26Q3 `CRISPRInferredCommonEssentials` | 2,116 |
| demote | dissociation stress | van den Brink 2017 | 134 |
| demote | histone | HGNC H1/H2A/H2B/H3/H4 | 95 |
| demote | cell cycle | Tirosh 2016, + MKI67 | 94 |
| demote | housekeeping | PLAN list (HSPA1A, FOS, JUN, MKI67, ACTB, GAPDH, B2M) | 7 |
| | **Total** | | **remove 14,531, demote 2,348** (a gene can match several rules) |

19,007 protein-coding atlas genes remain after removal. RPS6KA1 and IGF1R are protected explicitly (PLAN §8). Rules overlap: a gene removed by any rule is never also demoted, and a gene matching several demote rules gets one row with the reasons joined.

**Essential-gene exemption** (PLAN §8: "unless S5 support or S6 positive"). Essentials are exempt if they are S6 clinical positives or their genetic evidence is in the top 5%.
- S5 and the gene universe U do not exist yet. Genetic support is therefore taken from the Open Targets genetic-association score (what S5 is built from), as a percentile over the non-removed protein-coding atlas genes.
- Once `results/s5_genetics/` and `results/universe/` exist, the script uses them automatically. Rerun it then.
- 69 essentials are exempt, e.g. IBD GWAS genes UBE2L3, CUL2, PTPN11 and JAZF1.

## Decisions

0. **No tailored priors (28 Nov, after the organisers' feedback).** S6 clinical labels no longer exempt essential genes. Only genetic evidence does: S5 in the top 5% of U. DHODH, HDAC3, NCBP1 and NCBP2 are now demoted as essential like any other gene, and the leakage point below no longer applies. S6 is read only to report which positives a filter touches. Demoted: 2,357.

1. **Ambient genes are not removed** (28 Nov, Seoyeon; PLAN §8 updated).
   - The 66 genes flagged `ambient` in `results/de/de_summary.csv` are at least 20× higher in another lineage than in the focus cells. Their focus-cell DE is therefore probably contamination, and S1 already drops that DE.
   - Removing the genes themselves would also drop real targets of other cell types, which the organisers score: CD3D (anti-CD3, a clinical positive), CD6 (itolizumab), CDH1 and BACH2 (IBD GWAS), CCL5 and others.
2. **DepMap 26Q3 common essentials** (as PLAN says). DepMap's download blocks scripts, so the file was downloaded by hand. Hart CEGv2 stays as a fallback; the comparison of the two lists is in SOURCE.md.
3. **Cytoplasmic ribosomal proteins only.** Mitochondrial ribosomal proteins (MRPL/MRPS) are left to the essential rule.

## Open points (for Batuhan, ranking and §7 test)

- **Clinical positives demoted as stress genes: IL6, PDE4B, RIPK1.**
  - They are on the van den Brink list because dissociation induces them.
  - PLAN exempts S6 positives only from the essential rule, so they keep this demotion.
  - In the clinical block they still sort by `clin_score` first, so the effect is small.
- **Possible label leakage in the essential exemption.** Exempting S6 positives uses the held-out clinical labels inside the evidence ranking. For the §7 held-out test, the exemption should come from genetics only; otherwise positives get a small built-in advantage.
  - Exempt genes simply have no `essential` row; `results/filters/README.md` lists them.
  - In the 28 Nov run, **4 of the 69 exempt essentials are S6 positives: DHODH, HDAC3, NCBP1, NCBP2.** For these the exemption may rest on the held-out label, so they are the leakage case. For the §7 test, either drop the S6 part of the exemption or add a flag column so the test can switch it off.

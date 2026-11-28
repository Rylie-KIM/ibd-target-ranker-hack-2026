# Open Targets IBD evidence (release 26.09)

Pulled 28 Nov 2026 from the Open Targets Platform GraphQL API by `scripts/pull_opentargets.py`. Diseases: IBD `MONDO_0005265`, Crohn's `MONDO_0005011`, UC `MONDO_0005101`.

Rerun from the repo root (about 2 minutes, needs `pandas`):

```bash
python scripts/pull_opentargets.py
```

## Files

| File | Rows | What it holds |
| --- | --- | --- |
| `ibd_gene_evidence.csv` | 10,778 genes | Main table: `associations.csv` joined with `gene_clinical.csv`, one row per gene |
| `associations.csv` | 8,732 IBD / 6,355 Crohn's genes | Overall and per-datatype scores: `genetic_association`, `clinical`, `animal_model`, `literature`, `rna_expression`, ... |
| `trials_by_drug.csv` | one row per drug × target × disease | Max trial stage, trial statuses, stop-reason categories and the stated reasons |
| `gene_clinical.csv` | 299 genes with any IBD trial | Best stage, drugs, `clinical_flag`, note |
| `unmapped_drugs.txt` | 171 drugs | Drugs with no target in Open Targets, left out (mostly antibiotics, vitamins, iron, probiotics) |

## `clinical_flag`

| Flag | Genes | Meaning |
| --- | --- | --- |
| `boost` | 18 | Target of an approved IBD drug, or phase 3 with no recorded efficacy/safety stop |
| `neutral` | 221 | Early phase, or stopped for other reasons (enrolment, business) |
| `caution_broad` | 22 | Target of a broad or supportive drug (thalidomide machinery, allopurinol, tirzepatide, painkillers), not IBD biology |
| `lower` | 36 | Trial stopped for efficacy or safety, or on the hand-curated no-efficacy list |
| `remove` | 2 | IL17A, IL17RA: blocking them made Crohn's worse |
| `no_trials` | rest | No IBD trial (only in `ibd_gene_evidence.csv`) |

## Caveats

- Open Targets records why trials **stopped early**, not trials that **finished without benefit**. Those are added by hand in the script (`NO_EFFICACY`: CCR9, IL13, IFNG, ICAM1, MMP9, CD80/CD86, CSF2RA/B). Extend it when you spot one.
- One failed trial does not make a failed target: TNF, JAK1 and S1PR1 each have a failed trial but are approved targets.
- For S5 genetics use `IBD_genetic_association` / `Crohn_genetic_association`, **not** `*_overall`: the overall score includes known-drug evidence and would double-count S6 (PLAN §4 S5).
- Anti-TL1A antibodies (duvakitug, tulisokibart, afimkibart) have no mechanism in Open Targets and are mapped to TNFSF15 by hand.

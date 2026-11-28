# Cleaned IBD drug-target labels (S6 and learned ranker)

Built 28 Nov 2026 by `scripts/build_target_labels.py` from `results/opentargets/trials_by_drug.csv` (Open Targets 26.09; IBD, Crohn's and UC). Implements the S6 cleaning in PLAN §4 and the positive class for the learned ranker in §6.3.

```bash
python scripts/build_target_labels.py
```

## Files

| File | Rows | What it holds |
| --- | --- | --- |
| `ibd_target_labels.csv` | 299 genes | One row per gene with any IBD trial: status, stage, `clin_score`, `label_positive`, `mechanism_group`, `expressed_in_focus` |
| `drug_categories.csv` | 202 drugs | Each drug's category, number of targets, `selective` flag, best stage |

## How drugs were classified (hand lists in the script)

| Category | Drugs | Examples | Use |
| --- | --- | --- | --- |
| `disease_modifying` | 118 | anti-TNF, anti-IL-12/23, JAK, S1P, integrin, anti-TL1A, trial drugs | Can be a positive label |
| `broad_immunosuppressant` | 36 | steroids, thiopurines, methotrexate, calcineurin inhibitors, aminosalicylates | Flagged, not positive by default |
| `symptom_or_comorbidity` | 46 | metformin, topiramate, naltrexone, antidepressants, antihistamines, statins, omeprazole, bone/weight drugs, transplant conditioning, cancer drugs, thalidomide | Dropped |
| `harmful` | 2 | secukinumab, brodalumab | IL17A, IL17RA removed |

Metformin alone would have added 50 mitochondrial genes and topiramate about 35 brain receptors to the positives.

## Gene table columns

| Column | Meaning |
| --- | --- |
| `status` | Category of the best drug reaching the gene (`disease_modifying` > `broad_immunosuppressant`; any `harmful` drug wins) |
| `label_positive` | **True** = hit by at least one selective disease-modifying drug (≤ 4 targets). Failed targets stay positive, as in Baltušytė et al. 2026: someone judged them worth a trial |
| `clin_score` | PLAN S6 score: approved 1.0 · phase 3 0.8 · phase 2 0.6 · phase 1 0.4 · failed for efficacy 0.1 · harmful/symptom 0 |
| `failed_efficacy` | On the hand-curated no-efficacy list, or every selective trial stopped for efficacy/safety |
| `mechanism_group` | Genes linked by a shared selective drug, named after the most advanced member (e.g. `JAK1_group` = JAK1, JAK2, JAK3, TYK2). **Use it for grouped cross-validation folds** |
| `expressed_in_focus` | Gene passed the DE count filter in at least one focus subtype (`results/de/`) |
| `max_focus_cpm` | Highest CPM across the 7 focus subtypes |

## Counts

| | Genes |
| --- | --- |
| Positive labels | **92** (63 mechanism groups) |
| … of which expressed in focus cells | 65 |
| … approved / phase 3 / phase 2–2/3 / phase 1–1/2 | 14 / 21 / 45 / 12 |
| Disease-modifying but only via promiscuous drugs (not positive) | 46 (pentoxifylline PDEs, sotrastaurin PKCs, givinostat HDACs, ritlecitinib TEC kinases, amiselimod S1PR2/3) |
| Broad immunosuppressant | 12 (NR3C1, IMPDH1/2, PPAT, DHFR, FKBP1A, PPIA, PTGS1/2, ALOX5, MC2R, NR3C2) |

Multi-gene groups among positives: JAK (4), PDE4 (4), HDAC (4), IL-12/23 (3), α4/β1/β7 integrins (3), S1P receptors (3), CD3 (3), IL-2 receptor (3), and nine pairs.

## Notes for the learned ranker

- 92 positives in 63 groups is enough for a simple balanced classifier, not for anything complex. Group folds by `mechanism_group` so JAK2 is never scored by a model that saw JAK1.
- PLAN §6.3 restricts positives to genes expressed in focus cells: filter on `expressed_in_focus` (65 genes).
- Never use `clin_score`, `status` or druggability as features: the model would learn "a drug exists".
- The hand lists reflect one reading of each drug's purpose. Edit them in the script if you disagree, and rerun.

# Evaluation: submissions 1, 2 and 3

Positives: 91 S6 genes in 63 mechanism groups, held out of every input. Broad proxy for the hidden list: S6 + Open Targets genetic or animal-model score >= 0.5 (598 genes; its genetic part overlaps S5, so S5-based rankings are flattered). Proxy without genetics: 298 genes.
Sources: s1_de, s2_states, s3_geneformer, s4_signalling, s5_genetics; S3 is annotation only (blank `score`, supports no gene). Network z (Submission 3) for: s1_de, s2_states, s4_signalling, s5_genetics. Diversity cap not applied (no mechanisms.csv).

| ranking | S6 hits@100 | S6 hits@300 | S6 groups@100 | S6 median rank | broad proxy hits@100 | proxy w/o genetics hits@100 |
|---|---|---|---|---|---|---|
| DE baseline replica (no filters) | 4 | 10 | 4 | 7072 | 8 | 5 |
| degree only (STRING connections) | 1 | 7 | 1 | 3763 | 4 | 4 |
| s1_de alone (direct) | 3 | 9 | 3 | 5861 | 8 | 4 |
| s2_states alone (direct) | 5 | 10 | 4 | 6690 | 15 | 10 |
| s3_geneformer alone (direct) | 0 | 0 | 0 | 10017 | 1 | 0 |
| s4_signalling alone (direct) | 10 | 19 | 9 | 3107 | 21 | 14 |
| s5_genetics alone (direct) | 9 | 15 | 8 | 10091 | 100 | 23 |
| ranking C, atlas only, direct | 11 | 16 | 10 | 1617 | 26 | 15 |
| ranking C, atlas only, network z | 11 | 27 | 9 | 1216 | 28 | 20 |
| **Submission 2**: evidence count, direct scores | 15 | 23 | 14 | 1610 | 54 | 22 |
| **Submission 3**: evidence count, network z (PLAN 6.1) | 16 | 32 | 14 | 738 | 46 | 24 |
| Submission 1 list (clinical block, not a test; top 100 only) | 43 | - | 28 | - | 80 | 46 |

## §9 checks

### Submission 1 (clinical block first; submitted Saturday)

- 100 unique genes, header rank,gene, ranks 1-100: True
- Genes the filters remove: 0
- Top-100 overlap with the DE baseline replica: 9/100

### Submission 2

- 100 unique genes, header rank,gene, ranks 1-100: True
- Genes the filters remove: 0
- Top-100 overlap with the DE baseline replica: 9/100
- Top-100 overlap with Submission 1: 43/100
- Spearman rho(RRF, STRING degree): 0.11 (> 0.5 = hub bias)
- Supporting sources in the top 100: {2: 43, 3: 52, 4: 5}
- Leave one source out, top-100 genes changed: s1_de 46, s2_states 43, s4_signalling 36, s5_genetics 39
- Evidence rank of key targets: TNF 1051, IL23A 13155, IL12B not in U, ITGA4 61, ITGB7 1708, JAK1 3326, TYK2 414, S1PR1 14400, TNFSF15 76
- Evidence rank of watch genes: OSM 155, IL23R 408, NOD2 73, OSMR 38, IL1B 69, MADCAM1 1911
- CCL2 (example target): rank 3

### Submission 3

- 100 unique genes, header rank,gene, ranks 1-100: True
- Genes the filters remove: 0
- Top-100 overlap with the DE baseline replica: 9/100
- Top-100 overlap with Submission 1: 34/100
- Top-100 overlap with Submission 2: 44/100
- Spearman rho(RRF, STRING degree): 0.39 (> 0.5 = hub bias)
- Supporting sources in the top 100: {3: 28, 4: 72}
- Leave one source out, top-100 genes changed: s1_de 26, s2_states 41, s4_signalling 30, s5_genetics 32
- Evidence rank of key targets: TNF 551, IL23A 1471, IL12B not in U, ITGA4 77, ITGB7 653, JAK1 111, TYK2 335, S1PR1 4216, TNFSF15 333
- Evidence rank of watch genes: OSM 29, IL23R 1038, NOD2 327, OSMR 86, IL1B 81, MADCAM1 1753
- CCL2 (example target): rank 22

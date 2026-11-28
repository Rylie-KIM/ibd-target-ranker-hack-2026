# Evaluation, submission 1

Sources used: s1_de, s4_signalling, s5_genetics (S2, S3, network not available yet).
Positives: 91 S6 genes in 63 mechanism groups. Broad proxy for the hidden list: S6 + Open Targets genetic or animal-model score >= 0.5 (598 genes; its genetic part overlaps S5, so S5-based rankings are flattered). Proxy without genetics: 298 genes.

| ranking                                           |   S6 hits@100 |   S6 hits@300 |   S6 groups@100 |   S6 median rank |   broad proxy hits@100 |   proxy w/o genetics hits@100 |
|:--------------------------------------------------|--------------:|--------------:|----------------:|-----------------:|-----------------------:|------------------------------:|
| DE baseline replica (no filters)                  |             4 |            10 |               4 |             7072 |                      8 |                             5 |
| s1_de alone                                       |             4 |             6 |               4 |             6409 |                      9 |                             5 |
| s4_signalling alone                               |            10 |            19 |               9 |             3367 |                     21 |                            14 |
| s5_genetics alone                                 |             9 |            15 |               8 |             8382 |                    100 |                            23 |
| ranking C, atlas only (s1_de+s4_signalling)       |             8 |            16 |               8 |             1713 |                     18 |                            12 |
| evidence count + RRF (default, no clinical block) |            10 |            23 |              10 |             1832 |                     61 |                            15 |
| FINAL list L (clinical block + evidence)          |            43 |            46 |              28 |              242 |                     80 |                            46 |

## §9 checks

- 100 unique genes, header rank,gene: True
- Clinical block has the expected targets: missing = none
- Evidence rank of watch genes: OSM 1823, IL23R 203, NOD2 202, OSMR 7, IL1B 230, MADCAM1 1711
- Top-100 overlap with the DE baseline replica: 9/100

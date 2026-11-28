# Network propagation: method notes

Owner: Seoyeon. The specification is PLAN §5; the code is in `string_graph.py` and `run.py`; sources are in `external/network/SOURCE.md`. Run with `.venv/bin/python -m src.network.run` (about 15 s).

## What it does

For each evidence source (S1, S2, S4, S5), a random walk with restart starts from that source's seeds and spreads over the STRING protein network. Genes close to many seeds score high even if their own evidence is weak. Each gene's walk score is then compared with 1,000 walks from random seed sets of the same connectivity, giving a z-score.

In the ranking (PLAN §6.1), a source's strength for a gene is the larger of its direct percentile and its z percentile, so the network can add support but never take it away.

## Settings

| Step | Setting |
|---|---|
| Edges | STRING v12 experimental and database channels only, s = 1 − (1 − exp)(1 − db), **s ≥ 0.7** (fallback 0.4 if fewer than 8,000 U genes are connected; not needed) |
| Gene mapping | STRING `Ensembl_gene` aliases; a gene pair keeps its highest s |
| Hubs removed | 271 genes: HGNC cytoplasmic and mitochondrial ribosomal proteins, respiratory-chain complexes I–V |
| Walk | Column-normalised weights, restart 0.5, until the change is < 1e-10 (21–30 iterations) |
| Null | 1,000 random seed sets per source, each seed drawn from the same STRING degree decile as a real seed, RNG seed 20261128 |
| Output | `results/network/network_z.csv`: z per source plus the raw walk score `p_<source>`; genes in U but not in the graph have `in_string` = 0 and blank z |

## Results (28 Nov)

**Graph:** 11,199 genes (9,664 of the 15,129 U genes) and 88,556 edges.

| Source | Seeds | In graph | Direct support | z support | Added by the network | Median degree of added genes |
|---|---|---|---|---|---|---|
| S1 | 200 | 137 | 757 | 757 | 560 | 21 |
| S2 | 50 | 29 | 757 | 757 | 670 | 14 |
| S4 | 100 | 96 | 757 | 757 | 418 | 12 |
| S5 | 150 | 122 | 757 | 757 | 576 | 19 |

"Support" means top 5% of U, as in PLAN §6.1. The median degree in the graph is 7.
- Seeds missing from the graph have no experimental or database edge at s ≥ 0.7.
- Few of the added genes are leaves with a single edge (4–37 per source), so the additions are not dominated by dead-end nodes.

**Key IBD genes now reached** (z percentile over U ≥ 0.95, in at least one source): TNF (S5), TNFSF15 (S5), MADCAM1 (S4, S5), IL23R (S5), OSM (S1, S5), OSMR (S1, S5), JAK1 (S1, S4, S5), TYK2 (S1, S5), ITGA4 and ITGB7 (S1, S4, S5), STAT3, IL6, IL1B. PLAN §1 expected exactly this: genes that barely change in the atlas but sit next to disease genes now get reached.

## Hub bias

The Spearman ρ between z and degree over all graph genes is −0.38 (S1), −0.40 (S2), −0.66 (S4) and −0.50 (S5).
- **The sign is negative, not positive**, so the hub correction removed the advantage of well-connected genes.
- The median z falls slightly with degree (S1: −0.13 in the lowest-degree fifth, −0.21 in the highest), which is a mild over-correction in the bulk of genes.
- The genes that matter, the top 1% of z, are similar across degree fifths (S1 99th percentile z: 8.4, 4.0, 7.3, 7.5, 7.4).
- PLAN §9 tests the final evidence score against degree (ρ > 0.5 means hub bias remains); that check belongs to the ranking.

## Points for the ranking (Batuhan)

- **Support counts about double.** Using max(direct, z), each source supports about 1,170–1,430 genes instead of 757. That is PLAN's design, but the evidence count n(g) will be higher across the board.
- IL12B and other genes outside U have a z value in the file but no percentile, because percentiles are taken over U.

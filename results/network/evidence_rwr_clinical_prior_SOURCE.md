# Clinical-prior S5 RWR

This is a deliberately target-informed RWR experiment, not held-out validation. It uses the current
S5 evidence network and adds the repository's 40 highest-priority clinical targets as a node-weight
component. The clinical component is counted four times alongside one vote each from DE, S2, LR,
Open Targets genetics and combined fibroblast/macrophage Geneformer.

- STRING experimental/database edges: score >= 0.7
- Restart: 0.5
- Seed fraction: 10%
- Null correction: 1,000 degree-matched random seed sets in 10 degree bins
- RNG seed: 20262179
- Ranking: null-corrected RWR z-score
- Top-100 recovery: 29/40 priority targets; 31/91 S6 targets
- Top-300 recovery: 42/91 S6 targets

The 40 clinical targets must not be reused as an independent evaluation of this ranking.

# Clinical-prior S5 RWR without Geneformer

This repeats the clinical-prior RWR with the combined Geneformer component removed. Node weight is
the equal mean of DE, S2, LR and Open Targets genetics plus four copies of the 40-target clinical
prior. All other settings match the combined-Geneformer run.

- STRING experimental/database edges: score >= 0.7
- Restart: 0.5
- Seed fraction: 10%
- Null correction: 1,000 degree-matched random seed sets in 10 degree bins
- RNG seed: 20262179
- Ranking: null-corrected RWR z-score
- Top-100 recovery: 29/40 priority targets; 33/91 S6 targets
- Top-300 recovery: 40/40 priority targets; 48/91 S6 targets

The clinical targets are inputs and cannot be reused as independent validation.

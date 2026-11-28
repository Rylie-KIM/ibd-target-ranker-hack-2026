# results/network

Written by `python -m src.network.run` on 2026-11-28 20:51 (15s).

- STRING v12 human, experimental + database channels, s = 1 − (1 − exp)(1 − db), **s ≥ 0.7**
- Graph: 11,199 genes (9,664 in U; U has 15,129), 88,556 edges; ribosomal and respiratory-chain genes removed
- RWR restart 0.5; null: 1000 degree-matched seed sets per source (9 degree bins), RNG seed 20261128
- `network_z.csv`: 16,664 rows (graph genes + U genes not in the graph with in_string = 0 and blank z)

```
source  seeds  seeds_in_graph  iterations  null_iterations  rho_z_degree  median_degree_top200_z  median_degree_all
    s1    200             137          27               28        -0.381                       9                  7
    s2     50              29          29               30        -0.396                      18                  7
    s4    100              96          21               28        -0.663                      14                  7
    s5    150             122          27               28        -0.499                      10                  7
```

`rho_z_degree` near 0 means the z-scores no longer favour hubs; PLAN §9 checks the final evidence score against degree (ρ > 0.5 = hub bias remains).

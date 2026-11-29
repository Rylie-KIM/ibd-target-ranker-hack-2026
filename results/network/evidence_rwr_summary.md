# Evidence-weighted RWR

Primary run: STRING edge weights; top 5% (359) node-weight seeds; restart 0.5; 1,000 degree-matched weighted null sets; tolerance 1e-10; maximum 200 iterations; RNG seed 20261129.

`rwr_z_primary` is the degree-corrected primary result. Network-derived columns were not used to define seeds or restart weights.

```
       run  restart  seed_fraction  n_seeds  iterations  spearman_vs_primary  top100_overlap
   primary      0.5          0.050      359          27             1.000000             100
restart_03      0.3          0.050      359          51             0.967629              77
restart_07      0.7          0.050      359          15             0.950822              75
 seeds_025      0.5          0.025      180          27             0.780724              78
  seeds_10      0.5          0.100      717          26             0.765374              79
```

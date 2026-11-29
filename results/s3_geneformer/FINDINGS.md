# S3 Geneformer screen: description, findings, Pat's result

Pat, 28 Nov 2026, ~21:00 UTC. Branch `geneformer`. Details and commands are in `README.md`, run ids in `run_log.md`.

**Status:** shared run and Pat's third are done. **Dae's and Batuhan's thirds still need to run with this pipeline.** Batuhan's `split/results_batuhan.csv` used a different method and cannot be merged (see §4). Until all three are in, `run.py` reports S3 as *not usable as a source* (PLAN §4 S3).

## 1. What we did (description)

The question: does deleting a gene from inflamed fibroblasts make Geneformer see them as more like healthy fibroblasts?

1. **Cells.** We fixed 300 healthy fibroblasts (reference), 300 inflamed fibroblasts (control) and 300 macrophages (for the cell-type check), ≤ 10 per donor. These are the same cells as the pilot. `cells_sampled.csv`.
2. **Genes to run.** All 33,538 atlas genes were split three ways. A gene is run only if Geneformer knows it (gc104M vocabulary) **and** it is detected in ≥ 10% of all 1,980 inflamed fibroblasts. That gives 8,949 genes: Pat 3,126 · Dae 3,121 · Batuhan 2,702. The other 24,589 are `tested = 0`: knocking out a gene that is already 0, or that the model cannot see, changes nothing. `testable_genes.csv`.
3. **Knockout.** For each gene, copies of the control cells **that express it** (up to 60) have that gene set to 0. Files use **Ensembl IDs as gene names**, because Helical silently drops the atlas's outdated symbols (pilot fix).
4. **Nulls.** 150 genes, matched on DE size (|Wald| < 2 / 2–5 / ≥ 5) × detection, knocked out the same way. Without DE matching, any DE gene looks like a hit (pilot). `null_genes.csv`.
5. **One shared run** (reference + control + macrophages + nulls), then each person's knockout-only files. Every block file also carries 30 unedited control cells, to check that the job embeds them exactly as the shared run did.
6. **Score per gene:**
   - **Δ:** mean over its knockout cells of (embedding after − before) · (healthy − inflamed direction). The direction comes from per-donor mean embeddings. > 0 = toward healthy.
   - **`ci_low`:** donor-bootstrap lower bound of Δ.
   - **z:** Δ against the nulls in the same detection × DE bin. The denominator also includes the gene's own sampling noise (see finding 4).
   - **`passed`:** z ≥ 2, `ci_low` > 0, and ≥ 95% of knockout cells still look like fibroblasts.

Code: `src/s3_geneformer/` has `sample_cells.py`, `knockout.py`, `score.py`, `run.py`, plus the checks `pca_control.py` and `cosine_check.py`.

## 2. Pat's result (atlas genes 1–11,180)

| | |
|---|---|
| Genes in block | 11,180 |
| Tested | **3,126** (4,571 not in vocabulary; 3,483 detected in < 10% of inflamed fibroblasts) |
| Passed | **50** (1.6%) |
| Helical | 4 jobs, 165,930 cells, 2.69 credits; shared run 0.39 (total 3.08; balance 31.67 → 28.59) |
| Files | `split/results_pat.csv` (one row per gene in the block), merged into `s3_geneformer.csv` |

**Passed genes, by z:** RPS8 (8.1), ISG15 (4.3), HERC5 (3.9), EEF1A1 (3.9), CSF1 (3.8), GBP1 (3.7), RPS3A (3.6), TSC22D2 (3.5), IFI44L (3.1), HSP90AB1 (3.0), IFIH1 (2.9), SHROOM1, HLA-DRA, MOB1A, IGFBP7, CD38, PER2, VEGFA, SLIT2, NR4A2, NUP35, VCAM1, IFRD2, GBP4, COMMD10, NUP155, RNPEPL1, RABGGTB, ANKRD33B, HSPA1A, DTX3L, SPARC, LOXL3, PLSCR1, NSUN4, ETV7, G0S2, ZFYVE28, GBP3, MLH1, FAM193A, IL15, TAP1, IMMT, AZI2, ABHD10, SLC30A9, KAZN, RHBDD1, RRP15.

**Pilot positive controls:** OSMR z = 0.40 and IL1R1 z = 0.74. Both shift toward healthy, but neither passes (see finding 3).

## 3. Findings

1. **Both checks pass.** Gate AUROC (inflamed vs healthy, unedited cells, donor-grouped) = **0.713** (≥ 0.65). Every null gene keeps ≥ 95% of its cells as fibroblasts; in Pat's block 3,119 of 3,126 genes do.
2. **Separate jobs are exactly reproducible.** The 30 unedited control cells in all 4 block jobs are identical to the shared run (max |diff| = 0). So the three thirds can be scored against one shared reference, and nobody needs to rerun the shared file.
3. **The signal is weak overall.** 50 of 3,126 pass, which is no more than chance (~2.3% would reach z ≥ 2). S3 does not repeat DE: Spearman of z with |DE| is 0.04. Because nulls are DE-matched, strongly DE genes are compared with other strongly DE inflammatory genes (STAT1, CXCL1, CXCL6 and PDPN are nulls). That is why OSMR and IL1R1 don't stand out: Geneformer moves them toward healthy, but no more than other inflamed-fibroblast genes.
4. **The top of the ranking is biologically coherent.** There is an **interferon cluster**: ISG15, HERC5, GBP1/3/4, IFI44L, IFIH1, HLA-DRA, TAP1, DTX3L, PLSCR1, ETV7. There are also immune and stromal genes relevant to IBD: **CSF1** (monocyte/macrophage growth factor), **VCAM1** (the α4β1 integrin ligand; the α4 pathway is targeted by natalizumab), **IL15**, **CD38**, VEGFA. Ribosomal and housekeeping hits (RPS8, RPS3A, EEF1A1, HSP90AB1, HSPA1A) are removed or demoted by the PLAN §8 filters downstream.
5. **A bias was found and fixed in review.** With a plain z, genes with only 15–45 knockout cells (low detection) passed 3–4× as often as genes with 60 cells, which is noise. z now includes each gene's own sampling variance. Pass rates are flat across cell counts, the ranking barely changes (ρ = 0.989), and passes dropped from 92 to 50. The plain z is kept as `z_naive`.
6. **Geneformer is not just restating expression.** The same knockouts in a PCA space of expression rank genes very differently: Spearman 0.17, and the two top-100 lists share 14 genes (`pca_control.csv`).
7. **Helical's own recipe score is noisier here.** We applied the Helical skill's cosine shift (distance to the healthy centroid) to the same embeddings (`cosine_check.csv`). It agrees weakly with ours (ρ = 0.29; top-100 overlap 9), gives fewer genes at z ≥ 2 than chance (25), and its top hits are low-detection genes with no DE (KIF26B, CYP2U1, GREB1). Projecting onto the inflamed → healthy direction (PLAN) works better.
8. **Practical:** uploading is the bottleneck. 1.63 GB took 31 min on a ~16 Mbit/s uplink; the jobs took 10–23 min and ran in parallel.

## 4. Batuhan's third (`split/results_batuhan.csv`, 19:43)

Batuhan's screen follows Helical's in-silico-perturbation skill. It was built from a plan that did not yet have the pilot fixes, which were only on `origin/pat`. It differs in ways that make the two tables incomparable:

| | This pipeline (PLAN + pilot fixes) | Batuhan's `scripts/build_screen.py` |
|---|---|---|
| Gene names sent to Helical | Ensembl IDs | Symbols (outdated atlas symbols drop out silently) |
| Vocabulary filter | yes | no (2,809 genes vs 2,702) |
| Cells | 300 healthy / 300 inflamed; each gene knocked out only in cells that express it | 100 / **30**; every gene in the same 30 cells, including ones where it is already 0 |
| Score | Projection on the inflamed → healthy direction | Cosine shift to the healthy centroid |
| Nulls | 150, DE × detection matched | 50, non-DE only, not detection matched |
| Cell-type check | yes | none |

He noted himself that his 47 passes are at chance level. `run.py` now refuses to merge result files that were not written by `score.py`.

## 5. What Dae and Batuhan need to do (~2.5 credits and ~30 min upload each)

```bash
git fetch origin && git checkout geneformer        # atlas in data/
.venv/bin/python -m src.s3_geneformer.knockout --person <dae|batuhan>
#   upload each results/s3_geneformer/embeddings/screen/s3_<you>_<k>.h5ad to Helical, embed with gf-12L-38M-i4096,
#   download each embedding to results/s3_geneformer/embeddings/screen/emb_s3_<you>_<k>.npy
.venv/bin/python -m src.s3_geneformer.score --person <you> results/s3_geneformer/embeddings/screen/emb_s3_<you>_*.npy
git add results/s3_geneformer/split/results_<you>.csv && git commit && git push origin geneformer
```

Do **not** rerun `sample_cells.py`, `knockout --shared` or `score --shared`: the shared cells, nulls and base embeddings are committed and fixed. `score.py` stops if your jobs' 30 unedited control cells don't match the shared run. Then Pat runs `python -m src.s3_geneformer.run` to merge, and S3 becomes usable once all 8,949 genes are scored, before Sunday 08:30.

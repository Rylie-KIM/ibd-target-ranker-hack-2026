# Prompt for Dae's Claude: re-score the ITGA4+ macrophage screen on the new axis (PLAN §4 S3c, task 7b)

**Status 29 Nov 08:30 UTC:** optional. The scGPT check on the stable all-macrophage axis (split-half cosine
0.95) found no signal (hits 16.2% vs nulls 22.1%, p = 0.97), and the fibroblast Geneformer screen re-scored
on its stable axis was at chance (2.6% vs 3.3%, p = 1.0), so S3 is annotation only (PLAN §4 "S3c continued",
"Final results"). Run this only to complete the record. The axis `results/s3_scgpt/macrophage/gf_axis.npz`
(split-half cosine 0.97) is on main, so step 1's fallback is not needed.

Paste everything below the line into Claude Code in your clone of the repo. Claude must read
`PLAN.md` first (§4 "S3b", "S3c" and "S3c continued", tasks 5b, 7, 7b).

---

You are continuing PLAN.md task **7b** for the IBD target ranker. Read `PLAN.md` §4 (the S3, S3b, S3c
and "S3c continued" blocks) and tasks 5, 5b, 7, 7b before doing anything. Then do the steps below in
order, stopping where a step says stop. Use the repo's `.venv/bin/python`. Work from the repo root.

## Why

The ITGA4+ macrophage Geneformer screen (`results/s3_geneformer/macrophage/`, 148/8,922 passed, 1.7%,
chance level) built its healthy–inflamed axis from only 300 healthy + 300 inflamed macrophages. For
fibroblasts the same design gave an unstable axis (split-half cosine 0.70, now 0.87 with all cells)
and hits at chance level. Seoyeon rebuilds the axis from every ITGA4+ macrophage in the atlas
(3,098 healthy + 6,684 CD inflamed = 9,782 cells). Your per-cell knockout embeddings exist only in your
Helical account and on your machine, so the re-score must run here.

## 1. Get the code and the axis

```bash
git fetch origin
git merge origin/main                      # src/s3_scgpt/ (context.py, axis_geneformer.py) is on main
ls results/s3_scgpt/macrophage/gf_axis.npz results/s3_scgpt/macrophage/gf_axis_gates.json
```

If both files exist, read `gf_axis_gates.json` and go to step 2.

If `gf_axis.npz` is missing (Seoyeon's axis run not pushed yet), build the axis on your own account
(~0.39 credits; quote it and get Dae's OK before approving):

```bash
.venv/bin/python -m src.s3_scgpt.axis_geneformer --build --context macro
# -> results/s3_scgpt/macrophage/embeddings/s3cm_gf_macro_all.h5ad (9,782 cells, ~95 MB, Ensembl var_names)
# Upload it to Helical, embed with model gf-12L-38M-i4096, download the embedding to:
#    results/s3_scgpt/macrophage/embeddings/emb_s3cm_gf_macro_all.npy
.venv/bin/python -m src.s3_scgpt.axis_geneformer --axis results/s3_scgpt/macrophage/embeddings/emb_s3cm_gf_macro_all.npy --context macro
```

**Stop if `axis_gate_pass` is false** (split-half cosine < 0.85): report the gates and update PLAN as
in step 5 ("axis gate failed: macrophage S3 is annotation only").

## 2. Check your embeddings are where the script expects them

```bash
ls results/s3_geneformer/embeddings/macrophage/emb_s3m_*.npy | wc -l   # expect 13 (s3m_shared + s3m_screen_1..12)
ls results/s3_geneformer/embeddings/macrophage/s3m_*.h5ad   | wc -l   # expect 13
```

- Missing `.h5ad`: rebuild them (deterministic, same seeds, no Helical run):
  `.venv/bin/python -m src.s3_geneformer.macrophage build`
- Missing `.npy`: download that file's embedding again from the run in
  `results/s3_geneformer/macrophage/run_log.md` and save it as `emb_<file>.npy` in the same folder.

## 3. Re-score on the new axis (no Helical run, 0 credits)

```bash
.venv/bin/python -m src.s3_scgpt.axis_geneformer --rescore --context macro
```

It checks every file's anchor cells against your shared job, scores all genes exactly as
`src/s3_geneformer/score.py` does (delta, ci_low, z against the 150 nulls in detection × DE bins,
passed), projected on the new axis, and writes

- `results/s3_scgpt/macrophage/gf_newaxis/s3_geneformer_newaxis.csv` (one row per tested gene: new
  `delta, ci_low, z, passed`, plus `z_old_axis, passed_old_axis`)
- `results/s3_scgpt/macrophage/gf_newaxis/summary.json`

It never writes to `results/s3_geneformer/macrophage/`. If it stops with "anchor cells differ from the
shared job", stop and tell Seoyeon; do not loosen the tolerance.

## 4. Apply the rule fixed in PLAN §4 S3c (do not change it)

From `summary.json`:

- `screen_is_signal` = axis gate passes **and** the screen's pass rate beats the null genes' pass rate
  (one-sided binomial p < 0.05).
- If `screen_is_signal` is false: the macrophage screen is **annotation only**; nothing enters the ranking.
- If it is true: the new-axis hits still need the scGPT check (S3b) before they count. Do not run it;
  list the new-axis passed genes (symbol, z) for Seoyeon, who runs
  `python -m src.s3_scgpt.build --shared/--hits --context macro` on her account.

Also report: passed on old vs new axis, how many pass on both, Spearman of old vs new z, and the top 25
new-axis hits with their old z.

## 5. Update PLAN.md

Edit only these places, in the same style as the rest of PLAN (short, numbers, no new sections):

1. §4, block **"S3c continued"**, bullet **"Macrophage S3"**, item 3: replace its text with the result:
   the command run, the axis gates (split-half cosine new vs old, cosine new vs old axis), the summary
   numbers (pass rate screen vs nulls, binomial p, passed old / new / both, Spearman old vs new z),
   and the decision from step 4.
2. Task table row **7b**: set the status to the outcome in one line (e.g. "✅ re-score: 1.9% vs 2.0%
   nulls, p = 0.6 → macrophage S3 annotation only").
3. If the decision is "annotation only", add nothing else. Do not touch the fibroblast parts.

Then run `.venv/bin/python -m src.check_contracts` (must print OK).

## 6. Commit and push

```bash
git add results/s3_scgpt/macrophage/gf_newaxis/ PLAN.md
git add results/s3_scgpt/macrophage/gf_axis.npz results/s3_scgpt/macrophage/gf_axis_gates.json  # only if you built them in step 1
git commit -m "s3c: macrophage Geneformer screen re-scored on the all-macrophage axis (task 7b)"
git push origin HEAD:dae/s3c-macro-rescore
```

Tell Seoyeon the branch name and paste `summary.json`. Do not merge into main yourself.

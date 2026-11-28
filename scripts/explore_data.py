"""Summarise the IBDverse atlas: structure, focus cells, donors, and toy examples.

Run: .venv/bin/python scripts/explore_data.py data/IBDverse_TI_atlas_300k_cells.h5ad
Reads the file in backed mode except for the focus-cell slice.
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 30)

path = sys.argv[1]
a = ad.read_h5ad(path, backed="r")
print("== shape", a.shape)
print("X type:", type(a.X), "| layers:", list(a.layers.keys()), "| obsm:", list(a.obsm.keys()), "| uns:", list(a.uns.keys()))
print("\n== var columns\n", a.var.head(3))
print("\n== obs columns and dtypes\n", a.obs.dtypes)
print("\n== obs head\n", a.obs.head(3).T)

obs = a.obs
for col in ["condition", "category", "cohort", "sex", "age_binned_10", "atlas", "chip_version"]:
    if col in obs:
        print(f"\n== {col}\n", obs[col].value_counts(dropna=False).to_string())

focus = [
    "Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+",
]
fo = obs[obs["label"].isin(focus)]
print("\n== focus cells by label x condition (cells)\n", pd.crosstab(fo["label"], fo["condition"], margins=True))
donors = fo.groupby(["label", "condition"], observed=True)["individual_id"].nunique().unstack()
print("\n== focus: donors with >=1 cell\n", donors)
d20 = (fo.groupby(["label", "condition", "individual_id"], observed=True).size() >= 20).groupby(["label", "condition"], observed=True).sum().unstack()
print("\n== focus: donors with >=20 cells (usable for pseudobulk)\n", d20)
print("\n== all labels by category\n", obs.groupby("category", observed=True)["label"].unique().to_string())

# Load focus cells into memory for gene-level checks
idx = np.where(obs["label"].isin(focus).values)[0]
sub = a[idx].to_memory()
X = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
print("\n== focus matrix", X.shape, "nnz per cell median", np.median(np.diff(X.indptr)))
umi = np.asarray(X.sum(1)).ravel()
print("UMI per cell: median", np.median(umi), "| 10-90%", np.percentile(umi, [10, 90]))
sample = X[:1000].data
print("integer-valued:", np.allclose(sample, np.round(sample)), "| max", sample.max())

genes = ["IL1B", "TNF", "OSM", "OSMR", "IL11", "IL13RA2", "TNFSF15", "IL23A", "NOD2", "JAK1",
         "ITGA4", "ITGB7", "CXCL9", "MMP3", "CHI3L1", "TREM1", "IL6", "COL1A1", "S100A8", "CD163"]
genes = [g for g in genes if g in sub.var_names]
gi = [sub.var_names.get_loc(g) for g in genes]
rows = []
for lab in ["Fibroblasts", "Macrophages CD163-lo", "Monocytes S100A8/9+"]:
    for cond in ["Healthy", "CD_inflamed"]:
        m = ((sub.obs["label"] == lab) & (sub.obs["condition"] == cond)).values
        det = np.asarray((X[m][:, gi] > 0).mean(0)).ravel()
        rows.append(pd.Series(det, index=genes, name=f"{lab} | {cond}"))
print("\n== fraction of cells with >0 counts\n", pd.DataFrame(rows).T.round(2))

# Toy example: one inflamed fibroblast, its top genes = Geneformer-style 'sentence'
m = np.where(((sub.obs["label"] == "Fibroblasts") & (sub.obs["condition"] == "CD_inflamed")).values)[0]
c = m[0]
row = X[c].toarray().ravel()
order = np.argsort(-row)[:15]
print("\n== one inflamed fibroblast:", sub.obs_names[c], "| total UMI", row.sum(), "| genes detected", (row > 0).sum())
print(pd.DataFrame({"gene": sub.var_names[order], "count": row[order]}).to_string(index=False))

"""S3 PCA control (PLAN §4 S3, Could): the same knockout shift in a PCA space of expression.

If PCA of log-normalised expression ranks genes the way Geneformer does, Geneformer adds little
beyond expression, and the rationale should say so.

Uses exactly the screen's cells and knockout copies (knockout.knockout_block, same per-gene seed):
log1p(CP10k) of each cell, PCA (50 components) fitted on reference + control fibroblasts, axis =
(h - d)/|h - d| from the per-donor centroids, delta_pca(g) = mean over knockout cells of
(pc(ko) - pc(base)) . axis. z_pca uses the same null genes and bins as the Geneformer score.
Runs locally, no Helical, covers every testable gene (all three blocks).

Reads   atlas, results/s3_geneformer/{cells_sampled,testable_genes,null_genes}.csv
        (optional) results/s3_geneformer/s3_geneformer.csv for the comparison
Writes  results/s3_geneformer/pca_control.csv  ensembl_id, symbol, owner, delta_pca, z_pca

Run from the repo root:  .venv/bin/python -m src.s3_geneformer.pca_control
"""
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from src.common import results_dir
from src.s3_geneformer.knockout import knockout_block, load_cells
from src.s3_geneformer.score import add_z, donor_centroid

S3 = results_dir("s3_geneformer")


def lognorm(X):
    X = X.tocsr().astype(np.float64)
    s = np.asarray(X.sum(1)).ravel()
    s[s == 0] = 1
    return X.multiply(1e4 / s[:, None]).log1p().tocsr()


def main():
    blocks, var = load_cells()
    ref, ctrl = blocks["reference"], blocks["control"]
    Lr, Lc = lognorm(ref.X), lognorm(ctrl.X)
    keep = np.flatnonzero(np.asarray(((ref.X > 0).sum(0) + (ctrl.X > 0).sum(0))).ravel() >= 10)
    from scipy.sparse import vstack
    M = vstack([Lr, Lc])[:, keep].toarray()
    mu = M.mean(0)
    pca = PCA(50, random_state=0).fit(M - mu)
    proj = lambda L: pca.transform(L[:, keep].toarray() - mu)
    Pr, Pc = proj(Lr), proj(Lc)
    h = donor_centroid(Pr, ref.obs["individual_id"].astype(str).values)
    d = donor_centroid(Pc, ctrl.obs["individual_id"].astype(str).values)
    axis = (h - d) / np.linalg.norm(h - d)
    base_proj = Pc @ axis
    col = {e: j for j, e in enumerate(var.index)}
    pos = {c: i for i, c in enumerate(ctrl.obs_names.astype(str))}
    tg = pd.read_csv(S3 / "testable_genes.csv")
    genes = tg[tg["testable"] == 1]
    rows = []
    for r in genes.itertuples():
        X, o = knockout_block(ctrl, col[r.ensembl_id], r.atlas_position)
        b = np.array([pos[c] for c in o.index.astype(str)])
        dd = proj(lognorm(X)) @ axis - base_proj[b]
        rows.append({"ensembl_id": r.ensembl_id, "delta": dd.mean(), "delta_sd": dd.std(), "n_cells": len(dd)})
    res = pd.DataFrame(rows).merge(tg, on="ensembl_id")
    nulls = res[res["ensembl_id"].isin(pd.read_csv(S3 / "null_genes.csv")["ensembl_id"])]
    res = add_z(res.assign(ci_low=0.0, identity=1.0), nulls)
    out = res.rename(columns={"delta": "delta_pca", "z": "z_pca"})[
        ["ensembl_id", "symbol", "owner", "det_bin", "de_bin", "delta_pca", "z_pca"]]
    out.to_csv(S3 / "pca_control.csv", index=False)
    print(f"PCA control: {len(out):,} genes; explained variance (50 PCs) {pca.explained_variance_ratio_.sum():.2f}")
    gf = S3 / "s3_geneformer.csv"
    if gf.exists():
        g = pd.read_csv(gf)
        m = g[g["tested"] == 1].merge(out, on="ensembl_id")
        if len(m) > 10:
            rho = m[["z", "z_pca"]].corr("spearman").iloc[0, 1]
            top_g = set(m.nlargest(100, "z")["ensembl_id"])
            top_p = set(m.nlargest(100, "z_pca")["ensembl_id"])
            print(f"Geneformer vs PCA over {len(m):,} tested genes: Spearman rho(z, z_pca) = {rho:.3f}; "
                  f"top-100 overlap {len(top_g & top_p)}")


if __name__ == "__main__":
    main()

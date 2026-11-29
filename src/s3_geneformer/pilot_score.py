"""S3 pilot (PLAN §4 S3), step 2: score Geneformer knockout embeddings from the Helical pilot runs.

For each pilot file it reads the embedding matrix (.npy bare matrix, rows assumed in the file's
cell order after a row-count check; or .h5ad / .csv with cell ids, joined on them) and reports:

  gate_auroc   donor-grouped 5-fold AUROC, control (inflamed) vs reference (healthy), unedited cells
  delta(g)     mean over cells of (z_ko - z) . (h - d)/|h - d|, h/d = mean of per-donor means of
               reference / control (PLAN S3). Positive = toward healthy.
  cos_shift(g) mean of (cos_d(z, h) - cos_d(z_ko, h)) / cos_d(z, h) (Helical skill definition)
  z_null       delta(g) as a z-score against all random genes (pilot_B + random half of pilot_C)
  z_matched    delta(g) against random genes in the same detection x |DE| bin (PLAN S3 nulls);
               blank when the bin holds < 5 random genes (n_null_bin says how many)
  identity     share of edited cells closer to the fibroblast than to the macrophage centroid
               (only for files with an other_type block, i.e. pilot_V)
  self_cos     median cosine(z_ko, z) between each edited cell and its own unedited cell

It also compares the reference/control embeddings between jobs (same cells in every file) to
check that separate jobs give the same embedding.

Embeddings come from the Helical runs listed in results/s3_geneformer/run_log.md, downloaded to
results/s3_geneformer/embeddings/pilot/emb_{A,B,C}.npy (git-ignored).
Writes  results/s3_geneformer/pilot/pilot_scores.csv

Run from the repo root:
  .venv/bin/python -m src.s3_geneformer.pilot_score results/s3_geneformer/embeddings/pilot/emb_{A,B,C}.npy
  (file names must contain pilot_<X> or emb_<X>, X in A B C V)
"""
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from src.common import DE_FIRST_PASS, results_dir

D = results_dir("s3_geneformer") / "pilot"
H5 = results_dir("s3_geneformer") / "embeddings" / "pilot"
DET_BINS = [0.10, 0.25, 0.50, 1.01]   # detection in control cells
DE_BINS = [0, 2, 5, np.inf]           # |Wald statistic|, fibroblasts, inflamed vs healthy
MIN_NULL = 5


def load(emb_path, name):
    obs = ad.read_h5ad(H5 / f"{name}.h5ad", backed="r").obs.copy()
    p = Path(emb_path)
    if p.suffix == ".npy":
        Z = np.load(p)
        assert Z.shape[0] == len(obs), f"{p}: {Z.shape[0]} rows vs {len(obs)} cells"
        return obs, Z.astype(np.float64)
    if p.suffix == ".h5ad":
        e = ad.read_h5ad(p)
        key = next(iter(e.obsm.keys())) if len(e.obsm) else None
        Z = pd.DataFrame(e.obsm[key] if key else e.X, index=e.obs_names)
    else:
        Z = pd.read_csv(p, index_col=0)
    return obs, Z.loc[obs.index].to_numpy(np.float64)


def donor_centroid(Z, donors):
    return pd.DataFrame(Z).groupby(donors.values, observed=True).mean().mean().to_numpy()


def gate_auroc(Z, obs):
    m = obs["perturbation"].isin(["reference", "control"]).values
    X, y, g = Z[m], (obs["perturbation"].values[m] == "control").astype(int), obs["individual_id"].values[m]
    pred = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(X, y, g):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(C=0.1, max_iter=2000).fit(sc.transform(X[tr]), y[tr])
        pred[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return roc_auc_score(y, pred)


def cos_d(a, b):
    return 1 - (a @ b) / (np.linalg.norm(a, axis=-1) * np.linalg.norm(b))


def score(obs, Z, name):
    ref, ctrl = (obs["perturbation"] == "reference").values, (obs["perturbation"] == "control").values
    h = donor_centroid(Z[ref], obs["individual_id"][ref])
    d = donor_centroid(Z[ctrl], obs["individual_id"][ctrl])
    axis = (h - d) / np.linalg.norm(h - d)
    other = (obs["perturbation"] == "other_type").values
    fib_c = Z[ref | ctrl].mean(0)
    oth_c = Z[other].mean(0) if other.any() else None
    ctrl_row = {c: i for i, c in zip(np.flatnonzero(ctrl), obs.index[ctrl])}
    src = obs["source_cell"].values
    rows = []
    for g in obs["perturbation"].cat.categories:
        if g in ("reference", "control", "other_type"):
            continue
        ko = np.flatnonzero(obs["perturbation"].values == g)
        base = np.array([ctrl_row[f"{s}__control"] for s in src[ko]])
        diff = Z[ko] - Z[base]
        dz, dko = cos_d(Z[base], h), cos_d(Z[ko], h)
        self_cos = 1 - np.array([cos_d(Z[k], Z[b]) for k, b in zip(ko, base)])
        ident = (np.mean(cos_d(Z[ko], fib_c) < cos_d(Z[ko], oth_c))
                 if oth_c is not None else np.nan)
        rows.append({"file": name, "gene": g, "n_cells": len(ko), "delta": (diff @ axis).mean(),
                     "delta_sd": (diff @ axis).std(), "cos_shift": ((dz - dko) / dz).mean(),
                     "self_cos_median": np.median(self_cos), "identity": ident})
    return pd.DataFrame(rows), Z[ref | ctrl], obs.index[ref | ctrl]


def main():
    out, base_embs = [], {}
    for p in sys.argv[1:]:
        tag = re.search(r"(?:pilot|emb)_([ABCV])", Path(p).name).group(1)
        name = f"pilot_{tag}"
        obs, Z = load(p, name)
        print(f"{name}: {Z.shape}, gate AUROC (donor-grouped) = {gate_auroc(Z, obs):.3f}")
        df, Zb, ids = score(obs, Z, name)
        out.append(df)
        base_embs[name] = pd.DataFrame(Zb, index=ids)
    names = list(base_embs)
    for a in names:
        for b in names:
            if a < b:
                A, B = base_embs[a], base_embs[b].loc[base_embs[a].index]
                cs = 1 - np.array([cos_d(x, y) for x, y in zip(A.to_numpy(), B.to_numpy())])
                print(f"same cells {a} vs {b}: min cosine {cs.min():.6f}, max |diff| "
                      f"{np.abs(A.to_numpy() - B.to_numpy()).max():.2e}")
    res = pd.concat(out)
    meta = pd.concat([pd.read_csv(D / f"{n}_genes.csv").assign(file=n) for n in base_embs])
    de = pd.read_csv(DE_FIRST_PASS / "de_summary.csv", usecols=["ensembl_id", "de_score_fibro"])
    res = res.merge(meta[["file", "gene", "ensembl_id", "det_control"]], on=["file", "gene"], how="left")
    res = res.merge(de, on="ensembl_id", how="left")
    res["det_bin"] = pd.cut(res.det_control, DET_BINS, right=False, labels=False)
    res["de_bin"] = pd.cut(res.de_score_fibro.abs().fillna(0), DE_BINS, right=False, labels=False)
    rand = set(pd.read_csv(D / "pilot_B_genes.csv").gene)
    c_genes = pd.read_csv(D / "pilot_C_genes.csv").gene.tolist()
    rand |= set(c_genes[len(c_genes) // 2:])  # second half of pilot_C = random genes
    # pilot_V uses Ensembl var_names, so its embeddings are not on the A/B/C scale: no nulls there.
    res["is_random"] = res.gene.isin(rand) & (res.file != "pilot_V")
    null = res[res.is_random]
    res["z_null"] = (res.delta - null.delta.mean()) / null.delta.std()
    zm, nb = [], []
    for _, r in res.iterrows():
        pool = null[(null.det_bin == r.det_bin) & (null.de_bin == r.de_bin) & (null.gene != r.gene)]
        nb.append(len(pool))
        zm.append((r.delta - pool.delta.mean()) / pool.delta.std() if len(pool) >= MIN_NULL else np.nan)
    res["z_matched"], res["n_null_bin"] = zm, nb
    res.loc[res.file == "pilot_V", ["z_null", "z_matched"]] = np.nan
    res = res.sort_values("z_null", ascending=False)
    res.to_csv(D / "pilot_scores.csv", index=False)
    print(res.head(25).to_string(index=False))
    print(f"\nrandom genes: n={len(null)}, delta mean {null.delta.mean():.4g} sd {null.delta.std():.4g}")
    abc = res[res.file != "pilot_V"]
    print(f"non-random genes with z_null >= 2: {((abc.z_null >= 2) & ~abc.is_random).sum()} "
          f"of {(~abc.is_random).sum()}; random genes >= 2: {((abc.z_null >= 2) & abc.is_random).sum()}")
    nr = abc[~abc.is_random]
    print(f"non-random genes with a matched null bin (>= {MIN_NULL} random genes): "
          f"{nr.z_matched.notna().sum()} of {len(nr)}; of those z_matched >= 2: {(nr.z_matched >= 2).sum()}")
    print("null genes per (det_bin, de_bin):", null.groupby(["det_bin", "de_bin"]).size().to_dict())
    if (res.file == "pilot_V").any():
        print(res[res.file == "pilot_V"][["gene", "delta", "delta_sd", "self_cos_median", "identity"]]
              .to_string(index=False))


if __name__ == "__main__":
    main()

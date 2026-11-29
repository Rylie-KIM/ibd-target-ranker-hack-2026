"""S3 check: Helical's in-silico-perturbation score on the same embeddings, against ours.

Helical skill score: shift_i = (d(control_i, H) - d(ko_i, H)) / d(control_i, H), with H = mean
of the reference (healthy) cells and d = cosine distance; gene score = mean shift. z_cos is
computed against all null genes. Ours (score.py) projects onto the healthy - inflamed axis
built from per-donor centroids (PLAN §4 S3).

Reads   results/s3_geneformer/screen/shared_base.npz, s3_geneformer.csv,
        embeddings/screen/{s3_*.h5ad, emb_s3_*.npy} for every file present
Writes  results/s3_geneformer/cosine_check.csv  ensembl_id, symbol, cos_shift, z_cos, delta, z

Run from the repo root:  .venv/bin/python -m src.s3_geneformer.cosine_check
"""
import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from src.common import results_dir

S3 = results_dir("s3_geneformer")
E = S3 / "embeddings" / "screen"


def main():
    base = dict(np.load(S3 / "screen" / "shared_base.npz"))
    H = base["reference"].mean(0)
    H = H / np.linalg.norm(H)
    cd = lambda A: 1 - (A @ H) / np.linalg.norm(A, axis=1)
    d0 = cd(base["control"])
    crow = {c: i for i, c in enumerate(base["control_ids"])}
    rows = []
    for emb in sorted(E.glob("emb_s3_*.npy")):
        name = emb.stem.removeprefix("emb_")
        obs = ad.read_h5ad(E / f"{name}.h5ad", backed="r").obs
        Z = np.load(emb).astype(np.float64)
        p, src = obs["perturbation"].astype(str).values, obs["source_cell"].astype(str).values
        for g in pd.unique(p):
            if g in ("reference", "control", "other_type", "anchor"):
                continue
            k = np.flatnonzero(p == g)
            b = np.array([crow[s] for s in src[k]])
            rows.append({"ensembl_id": g, "cos_shift": float(np.mean((d0[b] - cd(Z[k])) / d0[b]))})
    c = pd.DataFrame(rows)
    r = pd.read_csv(S3 / "s3_geneformer.csv")
    r = r[r["tested"] == 1].merge(c, on="ensembl_id")
    nul = r[r["is_null"] == 1]
    r["z_cos"] = (r["cos_shift"] - nul["cos_shift"].mean()) / nul["cos_shift"].std()
    r[["ensembl_id", "symbol", "cos_shift", "z_cos", "delta", "z", "de_score_fibro", "det_infl_fibro"]].to_csv(
        S3 / "cosine_check.csv", index=False)
    top = lambda col: set(r.nlargest(100, col)["ensembl_id"])
    print(f"{len(r):,} genes: Spearman(delta, cos_shift) {spearmanr(r.delta, r.cos_shift)[0]:.3f}; "
          f"Spearman(z, z_cos) {spearmanr(r.z, r.z_cos)[0]:.3f}; top-100 overlap {len(top('z') & top('z_cos'))}; "
          f"z_cos >= 2: {(r.z_cos >= 2).sum()}, z >= 2: {(r.z >= 2).sum()}")
    print(r.nlargest(10, "z_cos")[["symbol", "de_score_fibro", "z_cos", "z"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()

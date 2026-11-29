"""S3c (PLAN §4 S3c): rebuild the healthy-inflamed axis from all cells of the context and re-score S3b (scGPT).

  --build
      <out>/embeddings/<axis_name>.h5ad: every atlas cell of the context's label with condition
      Healthy or CD_inflamed, unedited, capped at the same 1,199 scGPT genes as S3b. The S3b
      reference/control cells are among them, so the run doubles as a cross-job check.
  --score emb_<axis_name>.npy
      1. cross-job check: the S3b reference/control cells vs their S3b run-1 embeddings
      2. new axis h - d (mean of per-donor means) and its stability: median cosine between axes
         from two random halves of the cells within each donor (200 splits); gate >= 0.85
      3. re-score the saved S3b pairs (ko - base) of the hits + nulls on the new axis:
         delta, ci_low, z (same detection x DE null bins), confirmed = z > 0 and ci_low > 0
      4. decision rule: hits' confirmation rate vs the nulls' rate, one-sided binomial p < 0.05
      Writes <out>/axis_gates.json, <out>/s3_scgpt_newaxis.csv

--context fibro (default; out = results/s3_scgpt, file s3c_fibro_all) or macro (out =
results/s3_scgpt/macrophage, file s3cm_macro_all). The rules were fixed in PLAN §4 S3c before running.

Run from the repo root:
  .venv/bin/python -m src.s3_scgpt.axis --build [--context macro]
  .venv/bin/python -m src.s3_scgpt.axis --score <out>/embeddings/emb_<axis_name>.npy [--context macro]
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from src.s3_geneformer.score import add_z, donor_centroid
from src.s3_scgpt import context
from src.s3_scgpt.build import capped
from src.s3_scgpt.score import load, score_pairs
from src.s3_scgpt.vocab import scgpt_genes

GATE_COS = 0.85
N_SPLIT, SEED = 200, 20261129


def build(c):
    X, o, var_atlas = context.all_cells(c)
    gv = scgpt_genes(var_atlas)
    used = gv[gv["used"]]
    var = pd.DataFrame({"ensembl_id": used["ensembl_id"].values, "atlas_symbol": used["symbol"].values},
                       index=pd.Index(used["scgpt_symbol"].values, dtype=object))
    ad.settings.allow_write_nullable_strings = False   # Helical cannot read pandas-3 string arrays
    out = ad.AnnData(X=capped(X[:, used["atlas_col"].to_numpy()]), obs=o, var=var)
    path = c.h5 / f"{c.axis_name}.h5ad"
    out.write_h5ad(path, compression="gzip")
    m = {"name": c.axis_name, "context": c.name, "cells": int(out.n_obs),
         "by_block": o["block"].value_counts().to_dict(),
         "donors": o.groupby("block")["individual_id"].nunique().to_dict(), "bytes": path.stat().st_size,
         "quote_credits": round(0.4 + 8e-6 * out.n_obs, 4)}
    (c.out / f"manifest_{c.axis_name}.json").write_text(json.dumps(m, indent=2))
    print(json.dumps(m, indent=2))


def make_axis(Z, blocks, donors):
    h = donor_centroid(Z[blocks == "healthy"], donors[blocks == "healthy"])
    d = donor_centroid(Z[blocks == "inflamed"], donors[blocks == "inflamed"])
    return (h - d) / np.linalg.norm(h - d), float(np.linalg.norm(h - d))


def split_half_cos(Z, blocks, donors, rng):
    cos = []
    for _ in range(N_SPLIT):
        half = rng.random(len(Z)) < 0.5
        a1, _ = make_axis(Z[half], blocks[half], donors[half])
        a2, _ = make_axis(Z[~half], blocks[~half], donors[~half])
        cos.append(float(a1 @ a2))
    return float(np.median(cos))


def score(emb, c):
    rng = np.random.default_rng(SEED)
    obs = ad.read_h5ad(c.h5 / f"{c.axis_name}.h5ad", backed="r").obs.copy()
    Z = np.load(emb).astype(np.float64)
    assert Z.shape[0] == len(obs), f"{Z.shape[0]} rows vs {len(obs)} cells"
    blocks, donors = obs["block"].values.astype(str), obs["individual_id"].values.astype(str)

    # 1. cross-job check against S3b run 1 (same capped cells)
    o1, Z1 = load(c.h5 / f"emb_{c.prefix}_shared.npy", f"{c.prefix}_shared", c)
    fixed = np.isin(o1["perturbation"].astype(str).values, ["reference", "control"])
    row = {x: i for i, x in enumerate(obs["source_cell"].astype(str))}
    idx = np.array([row[x] for x in o1["source_cell"].astype(str).values[fixed]])
    cross = float(np.abs(Z[idx] - Z1[fixed]).max())

    # 2. axes
    old = dict(np.load(c.out / "shared_base.npz"))
    axis, gap = make_axis(Z, blocks, donors)
    sub = np.zeros(len(Z), bool); sub[idx] = True
    gates = {"context": c.name, "cells": int(len(Z)), "cells_by_block": pd.Series(blocks).value_counts().to_dict(),
             "cross_job_max_abs_diff_s3b_cells": cross,
             "split_half_cos_new_axis": round(split_half_cos(Z, blocks, donors, rng), 4),
             "split_half_cos_old_600_cells": round(split_half_cos(Z[sub], blocks[sub], donors[sub], rng), 4),
             "cos_new_vs_old_axis": round(float(axis @ old["axis"]), 4), "axis_gap": round(gap, 5)}
    gates["axis_gate_pass"] = gates["split_half_cos_new_axis"] >= GATE_COS
    print(json.dumps(gates, indent=2, default=bool))

    # 3. re-score the S3b pairs on the new axis (identity uses the old centroids: it does not depend on the axis)
    base = {**old, "axis": axis}
    tg = context.testable(c)
    parts = []
    for f in (f"{c.prefix}_shared", f"{c.prefix}_hits"):
        o, Zf = load(c.h5 / f"emb_{f}.npy", f, c)
        parts.append(score_pairs(o, Zf, base))
    res = pd.concat(parts, ignore_index=True).merge(tg, on="ensembl_id", how="left")
    nulls_ids = set(pd.read_csv(c.out / "null_scores.csv", dtype={"ensembl_id": str})["ensembl_id"])
    res = add_z(res, res[res["ensembl_id"].isin(nulls_ids)])
    res["confirmed"] = ((res["z"] > 0) & (res["ci_low"] > 0)).astype(int)
    old_res = pd.read_csv(c.out / "s3_scgpt.csv", dtype={"ensembl_id": str})
    out = old_res[["ensembl_id", "symbol", "gf_z", "gf_passed", "is_null"]].merge(
        res[["ensembl_id", "n_cells", "delta", "ci_low", "z", "identity", "confirmed"]], on="ensembl_id", how="inner")
    out = out.merge(old_res[["ensembl_id", "z", "confirmed"]].rename(columns={"z": "z_old_axis", "confirmed": "confirmed_old_axis"}),
                    on="ensembl_id", how="left")
    out.to_csv(c.out / "s3_scgpt_newaxis.csv", index=False)

    # 4. decision rule
    h, n = out[out["gf_passed"] == 1], out[out["is_null"] == 1]
    rate_n = float(n["confirmed"].mean())
    p = binomtest(int(h["confirmed"].sum()), len(h), max(rate_n, 1e-9), alternative="greater").pvalue
    gates.update({"hits_tested": int(len(h)), "hits_confirmed": int(h["confirmed"].sum()),
                  "hits_confirm_rate": round(float(h["confirmed"].mean()), 4), "null_confirm_rate": round(rate_n, 4),
                  "binomial_p": round(float(p), 4), "s3_is_source": bool(gates["axis_gate_pass"] and p < 0.05)})
    (c.out / "axis_gates.json").write_text(json.dumps(gates, indent=2, default=bool))
    print(f"\nhits confirmed {gates['hits_confirmed']}/{len(h)} ({gates['hits_confirm_rate']:.1%}) vs nulls "
          f"{rate_n:.1%}; binomial p = {p:.3g}; axis gate {'pass' if gates['axis_gate_pass'] else 'FAIL'} -> "
          f"S3 {'IS' if gates['s3_is_source'] else 'is NOT'} a ranking source")
    print(h.sort_values("z", ascending=False)[["symbol", "gf_z", "z_old_axis", "z", "ci_low", "confirmed",
                                               "confirmed_old_axis"]].head(15).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--build", action="store_true")
    g.add_argument("--score", metavar="EMB")
    ap.add_argument("--context", choices=list(context.CTX), default="fibro")
    a = ap.parse_args()
    c = context.get(a.context)
    build(c) if a.build else score(a.score, c)


if __name__ == "__main__":
    main()

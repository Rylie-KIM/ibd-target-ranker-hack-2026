"""S3c for Geneformer (PLAN §4 S3c): rebuild the Geneformer healthy-inflamed axis from all cells of the
context and re-score the existing S3 knockout embeddings on it. No knockout is re-run.

  --build
      <out>/embeddings/<gf_axis_name>.h5ad: every atlas cell of the context's label with condition
      Healthy or CD_inflamed, unedited, written like src/s3_geneformer/knockout.py (Ensembl IDs as
      var_names, symbols in var['symbol'], all genes, no cap). Embed with gf-12L-38M-i4096.
  --axis emb_<gf_axis_name>.npy
      new axis + stability (split-half cosine, gate >= 0.85); cross-job check against the S3 cells
      when the S3 shared embeddings are available. Writes <out>/gf_axis.npz, gf_axis_gates.json
      (small files: commit them).
  --rescore
      Needs the S3 knockout embeddings: <gf_h5>/emb_<file>.npy for the shared file and every screen
      file in the S3 manifests (fibro: results/s3_geneformer/embeddings/screen/emb_s3_*.npy;
      macro: results/s3_geneformer/embeddings/macrophage/emb_s3m_*.npy). Same scoring as
      src/s3_geneformer/score.py (anchors checked, nulls, z in detection x DE bins, passed), with
      the new axis in place of the old one. Writes <out>/gf_newaxis/s3_geneformer_newaxis.csv and
      gf_newaxis/summary.json. Nothing in results/s3_geneformer/ is overwritten.

Decision (fixed in PLAN §4 S3c): the new axis is used only if its split-half cosine >= 0.85; the screen
counts as signal only if its pass rate beats the null genes' pass rate (one-sided binomial p < 0.05).

--context fibro (default; out = results/s3_scgpt) or macro (out = results/s3_scgpt/macrophage).

Run from the repo root:
  .venv/bin/python -m src.s3_scgpt.axis_geneformer --build   [--context macro]
  .venv/bin/python -m src.s3_scgpt.axis_geneformer --axis <out>/embeddings/emb_<gf_axis_name>.npy [--context macro]
  .venv/bin/python -m src.s3_scgpt.axis_geneformer --rescore [--context macro]
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from src.s3_geneformer import score as gf
from src.s3_scgpt import context
from src.s3_scgpt.axis import GATE_COS, SEED, make_axis, split_half_cos


def build(c):
    X, o, var = context.all_cells(c)
    ad.settings.allow_write_nullable_strings = False   # Helical cannot read pandas-3 string arrays
    out = ad.AnnData(X=X, obs=o, var=var)
    path = c.h5 / f"{c.gf_axis_name}.h5ad"
    out.write_h5ad(path, compression="gzip")
    m = {"name": c.gf_axis_name, "context": c.name, "model": "gf-12L-38M-i4096", "cells": int(out.n_obs),
         "by_block": o["block"].value_counts().to_dict(),
         "donors": o.groupby("block")["individual_id"].nunique().to_dict(), "bytes": path.stat().st_size,
         "quote_credits": round(0.3 + 9e-6 * out.n_obs, 4)}
    (c.out / f"manifest_{c.gf_axis_name}.json").write_text(json.dumps(m, indent=2))
    print(json.dumps(m, indent=2))


def load_gf(c, name):
    obs = ad.read_h5ad(c.gf_h5 / f"{name}.h5ad", backed="r").obs.copy()
    Z = np.load(c.gf_h5 / f"emb_{name}.npy").astype(np.float64)
    assert Z.shape[0] == len(obs), f"emb_{name}.npy: {Z.shape[0]} rows vs {len(obs)} cells"
    return obs, Z


def old_base(c):
    """The S3 base (control embeddings, centroids, old axis) from the S3 shared job's embeddings,
    or Pat's saved shared_base.npz (fibro) when those embeddings are not here."""
    if (c.gf_h5 / f"emb_{c.gf_shared}.npy").exists():
        obs, Z = load_gf(c, c.gf_shared)
        p, donors = obs["perturbation"].astype(str).values, obs["individual_id"].astype(str).values
        m = {b: p == b for b in ("reference", "control", "other_type")}
        h = gf.donor_centroid(Z[m["reference"]], donors[m["reference"]])
        d = gf.donor_centroid(Z[m["control"]], donors[m["control"]])
        return {"control": Z[m["control"]], "reference": Z[m["reference"]],
                "control_ids": obs.loc[m["control"], "source_cell"].astype(str).to_numpy(),
                "reference_ids": obs.loc[m["reference"], "source_cell"].astype(str).to_numpy(),
                "axis": (h - d) / np.linalg.norm(h - d),
                "fib_centroid": Z[m["reference"] | m["control"]].mean(0), "other_centroid": Z[m["other_type"]].mean(0)}
    npz = c.s3 / "screen" / "shared_base.npz"
    if npz.exists():
        b = dict(np.load(npz))
        cells = pd.read_csv(c.s3 / "cells_sampled.csv")
        b["reference_ids"] = cells.loc[cells["block"] == "reference", "cell_id"].to_numpy()
        return b
    return None


def axis(emb, c):
    rng = np.random.default_rng(SEED)
    obs = ad.read_h5ad(c.h5 / f"{c.gf_axis_name}.h5ad", backed="r").obs.copy()
    Z = np.load(emb).astype(np.float64)
    assert Z.shape[0] == len(obs), f"{Z.shape[0]} rows vs {len(obs)} cells"
    blocks, donors = obs["block"].values.astype(str), obs["individual_id"].values.astype(str)
    new, gap = make_axis(Z, blocks, donors)
    gates = {"context": c.name, "cells": int(len(Z)), "cells_by_block": pd.Series(blocks).value_counts().to_dict(),
             "split_half_cos_new_axis": round(split_half_cos(Z, blocks, donors, rng), 4), "axis_gap": round(gap, 5)}
    old = old_base(c)
    if old is not None:
        row = {x: i for i, x in enumerate(obs["source_cell"].astype(str))}
        ci = np.array([row[x] for x in old["control_ids"]])
        ri = np.array([row[x] for x in old["reference_ids"]])
        sub = np.zeros(len(Z), bool); sub[ci] = True; sub[ri] = True
        gates.update({"cross_job_max_abs_diff_s3_cells": float(max(np.abs(Z[ci] - old["control"]).max(),
                                                                   np.abs(Z[ri] - old["reference"]).max())),
                      "split_half_cos_old_600_cells": round(split_half_cos(Z[sub], blocks[sub], donors[sub], rng), 4),
                      "cos_new_vs_old_axis": round(float(new @ old["axis"]), 4)})
    gates["axis_gate_pass"] = gates["split_half_cos_new_axis"] >= GATE_COS
    np.savez_compressed(c.out / "gf_axis.npz", axis=new)
    (c.out / "gf_axis_gates.json").write_text(json.dumps(gates, indent=2, default=bool))
    print(json.dumps(gates, indent=2, default=bool))


def rescore(c):
    base = old_base(c)
    if base is None or not (c.gf_h5 / f"emb_{c.gf_shared}.npy").exists():
        raise SystemExit(f"need {c.gf_h5}/emb_{c.gf_shared}.npy (the S3 shared job's embeddings)")
    old_axis = base["axis"]
    base["axis"] = np.load(c.out / "gf_axis.npz")["axis"]
    tg = c and context.testable(c)
    obs, Z = load_gf(c, c.gf_shared)
    nulls = gf.add_z(*(2 * [gf.score_genes(obs, Z, base).merge(tg, on="ensembl_id", how="left")]))
    ctrl_row = {x: i for i, x in enumerate(base["control_ids"])}
    parts, anchors = [], {}
    files = c.gf_files()
    missing = [f for f in files if not (c.gf_h5 / f"emb_{f}.npy").exists()]
    if missing:
        raise SystemExit(f"missing embeddings for {len(missing)} files, e.g. {missing[:3]} in {c.gf_h5}")
    for f in files:
        o, Zf = load_gf(c, f)
        a = np.flatnonzero(o["perturbation"].astype(str).values == "anchor")
        b = np.array([ctrl_row[s] for s in o["source_cell"].astype(str).values[a]])
        anchors[f] = float(np.abs(Zf[a] - base["control"][b]).max())
        if anchors[f] > gf.ANCHOR_TOL:
            raise SystemExit(f"{f}: anchor cells differ from the shared job ({anchors[f]:.2e})")
        parts.append(gf.score_genes(o, Zf, base))
        print(f"{f}: scored, anchor max |diff| {anchors[f]:.1e}")
    nul = nulls.drop(columns=["z", "z_naive", "passed", "null_n", "null_de_bin"])
    res = pd.concat(parts, ignore_index=True).merge(tg, on="ensembl_id", how="left")
    res = gf.add_z(pd.concat([res, nul], ignore_index=True), nulls)
    res["is_null"] = res["ensembl_id"].isin(nulls["ensembl_id"]).astype(int)
    old = pd.read_csv(c.s3 / c.main_csv, dtype={"ensembl_id": str})[["ensembl_id", "symbol", "z", "passed"]]
    res = res.drop(columns=["symbol"], errors="ignore").merge(
        old.rename(columns={"z": "z_old_axis", "passed": "passed_old_axis"}), on="ensembl_id", how="left")
    (c.out / "gf_newaxis").mkdir(exist_ok=True)
    res.to_csv(c.out / "gf_newaxis" / "s3_geneformer_newaxis.csv", index=False)

    screen, nul = res[res["is_null"] == 0], res[res["is_null"] == 1]
    rate_n = float(nul["passed"].mean())
    p = binomtest(int(screen["passed"].sum()), len(screen), max(rate_n, 1 / len(nul)), alternative="greater").pvalue
    gates = json.loads((c.out / "gf_axis_gates.json").read_text())
    s = {"context": c.name, "genes_tested": int(len(res)), "passed_new_axis": int(res["passed"].sum()),
         "pass_rate_screen": round(float(screen["passed"].mean()), 4), "pass_rate_nulls": round(rate_n, 4),
         "binomial_p_screen_vs_nulls": round(float(p), 4),
         "passed_old_axis": int(res["passed_old_axis"].fillna(0).sum()),
         "passed_both_axes": int(((res["passed"] == 1) & (res["passed_old_axis"] == 1)).sum()),
         "spearman_z_old_vs_new": round(float(res[["z", "z_old_axis"]].corr(method="spearman").iloc[0, 1]), 4),
         "cos_new_vs_old_axis": round(float(base["axis"] @ old_axis), 4), "anchors_max": max(anchors.values()),
         "axis_gate_pass": gates["axis_gate_pass"]}
    s["screen_is_signal"] = bool(s["axis_gate_pass"] and p < 0.05)
    (c.out / "gf_newaxis" / "summary.json").write_text(json.dumps(s, indent=2, default=bool))
    print(json.dumps(s, indent=2, default=bool))
    print(res[res["passed"] == 1].sort_values("z", ascending=False)[["symbol", "z_old_axis", "z", "ci_low", "identity"]]
          .head(25).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--build", action="store_true")
    g.add_argument("--axis", metavar="EMB")
    g.add_argument("--rescore", action="store_true")
    ap.add_argument("--context", choices=list(context.CTX), default="fibro")
    a = ap.parse_args()
    c = context.get(a.context)
    if a.build: build(c)
    elif a.axis: axis(a.axis, c)
    else: rescore(c)


if __name__ == "__main__":
    main()

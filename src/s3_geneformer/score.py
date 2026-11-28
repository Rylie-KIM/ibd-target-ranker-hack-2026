"""S3 full screen (PLAN §4 S3), step 3: score Geneformer embeddings from Helical.

  --shared emb_s3_shared.npy
      Embeddings of s3_shared.h5ad (reference, control, other_type, 150 null knockouts).
      Checks the gates, fixes the healthy/inflamed axis and scores the null genes. Writes the
      small files every block needs, so Dae and Batuhan can score without Pat's embeddings:
        results/s3_geneformer/screen/shared_base.npz    control/reference/other embeddings, axis
        results/s3_geneformer/null_scores.csv           per null gene: delta, ci_low, identity, ...
        results/s3_geneformer/screen/gates.json         AUROC gate, identity gate, axis norm

  --person pat emb_s3_pat_1.npy emb_s3_pat_2.npy ...
      Embeddings of that person's block files (same order as their names: s3_<person>_<k>).
      Checks each file's 30 anchor cells against the shared job, scores every knocked-out
      gene, z-scores it against the nulls in its detection x DE bin and writes
        results/s3_geneformer/split/results_<person>.csv   one row per gene on the person's list
      (untested genes included with tested = 0).

Scores (PLAN §4 S3):
  delta     mean over knockout cells of (z_ko - z_base) . (h - d)/|h - d|; h, d = mean of
            per-donor mean embeddings of reference (healthy) / control (inflamed). > 0 = toward
            healthy. z_base is the same cell unedited, from the shared job.
  ci_low    2.5th percentile of delta over 1,000 donor bootstraps (resample source donors)
  z         (delta - mean null delta) / sd null delta, nulls in the same detection x DE bin
            (self excluded; < 5 nulls -> nearest DE bin with >= 5)
  passed    z >= 2 and ci_low > 0
  identity  share of knockout cells closer (cosine) to the fibroblast than to the macrophage centroid

Embedding rows are assumed to follow the h5ad's cell order (row count checked), as in the pilot.

Run from the repo root:
  .venv/bin/python -m src.s3_geneformer.score --shared results/s3_geneformer/embeddings/screen/emb_s3_shared.npy
  .venv/bin/python -m src.s3_geneformer.score --person pat results/s3_geneformer/embeddings/screen/emb_s3_pat_{1,2,3,4}.npy
"""
import argparse
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from src.common import results_dir

S3 = results_dir("s3_geneformer")
H5 = S3 / "embeddings" / "screen"
SCREEN = S3 / "screen"
SPLIT = S3 / "split"
BASE = SCREEN / "shared_base.npz"
N_BOOT, MIN_NULL, SEED = 1000, 5, 20261128
GATE_AUROC, GATE_IDENTITY = 0.65, 0.95
FIXED = ("reference", "control", "other_type", "anchor")


def load(emb_path, name):
    obs = ad.read_h5ad(H5 / f"{name}.h5ad", backed="r").obs.copy()
    Z = np.load(emb_path).astype(np.float64)
    assert Z.shape[0] == len(obs), f"{emb_path}: {Z.shape[0]} rows vs {len(obs)} cells in {name}.h5ad"
    return obs, Z


def donor_centroid(Z, donors):
    return pd.DataFrame(Z).groupby(np.asarray(donors), observed=True).mean().mean().to_numpy()


def gate_auroc(Zr, Zc, dr, dc):
    X, y, g = np.vstack([Zr, Zc]), np.r_[np.zeros(len(Zr)), np.ones(len(Zc))], np.r_[dr, dc]
    pred = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(X, y, g):
        sc = StandardScaler().fit(X[tr])
        clf = LogisticRegression(C=0.1, max_iter=2000).fit(sc.transform(X[tr]), y[tr])
        pred[te] = clf.predict_proba(sc.transform(X[te]))[:, 1]
    return float(roc_auc_score(y, pred))


def cos_d(A, b):
    return 1 - (A @ b) / (np.linalg.norm(A, axis=-1) * np.linalg.norm(b))


def boot_ci_low(d, donors, rng):
    """2.5th percentile of the mean delta when source donors are resampled with replacement."""
    df = pd.DataFrame({"d": d, "g": donors})
    s = df.groupby("g")["d"].agg(["sum", "count"])
    sums, cnts = s["sum"].to_numpy(), s["count"].to_numpy()
    k = len(sums)
    if k < 2:
        return np.nan
    idx = rng.integers(0, k, size=(N_BOOT, k))
    return float(np.percentile(sums[idx].sum(1) / cnts[idx].sum(1), 2.5))


def score_genes(obs, Z, base):
    """One row per knocked-out gene in a file, against the shared base embeddings."""
    ctrl_row = {c: i for i, c in enumerate(base["control_ids"])}
    Zc, axis, fib_c, oth_c = base["control"], base["axis"], base["fib_centroid"], base["other_centroid"]
    pert, src = obs["perturbation"].astype(str).values, obs["source_cell"].astype(str).values
    donors = obs["individual_id"].astype(str).values
    rng = np.random.default_rng(SEED)
    rows = []
    for g in pd.unique(pert):
        if g in FIXED:
            continue
        ko = np.flatnonzero(pert == g)
        b = np.array([ctrl_row[s] for s in src[ko]])
        d = (Z[ko] - Zc[b]) @ axis
        self_cos = np.sum(Z[ko] * Zc[b], 1) / (np.linalg.norm(Z[ko], axis=1) * np.linalg.norm(Zc[b], axis=1))
        rows.append({"ensembl_id": g, "n_cells": len(ko), "n_donors": len(set(donors[ko])),
                     "delta": d.mean(), "delta_sd": d.std(), "ci_low": boot_ci_low(d, donors[ko], rng),
                     "identity": float(np.mean(cos_d(Z[ko], fib_c) < cos_d(Z[ko], oth_c))),
                     "self_cos_median": float(np.median(self_cos))})
    return pd.DataFrame(rows)


def add_z(res, nulls):
    """z of each gene against null genes in its own detection x DE bin (self excluded)."""
    zs, ns, used = [], [], []
    for r in res.itertuples():
        pool = nulls[nulls["ensembl_id"] != r.ensembl_id]
        for de_bin in sorted(range(3), key=lambda b: (abs(b - r.de_bin), b)):
            p = pool[(pool["det_bin"] == r.det_bin) & (pool["de_bin"] == de_bin)]
            if len(p) >= MIN_NULL:
                break
        zs.append((r.delta - p["delta"].mean()) / p["delta"].std())
        ns.append(len(p))
        used.append(de_bin)
    res = res.assign(z=zs, null_n=ns, null_de_bin=used)
    res["passed"] = ((res["z"] >= 2) & (res["ci_low"] > 0)).astype(int)
    return res


def shared(emb):
    obs, Z = load(emb, "s3_shared")
    p = obs["perturbation"].astype(str).values
    m = {b: p == b for b in ("reference", "control", "other_type")}
    donors = obs["individual_id"].astype(str).values
    h = donor_centroid(Z[m["reference"]], donors[m["reference"]])
    d = donor_centroid(Z[m["control"]], donors[m["control"]])
    axis = (h - d) / np.linalg.norm(h - d)
    auroc = gate_auroc(Z[m["reference"]], Z[m["control"]], donors[m["reference"]], donors[m["control"]])
    base = {"control": Z[m["control"]], "control_ids": obs.loc[m["control"], "source_cell"].astype(str).to_numpy().astype("U"),
            "reference": Z[m["reference"]], "other": Z[m["other_type"]], "axis": axis,
            "fib_centroid": Z[m["reference"] | m["control"]].mean(0), "other_centroid": Z[m["other_type"]].mean(0)}
    np.savez_compressed(BASE, **base)
    tg = pd.read_csv(S3 / "testable_genes.csv")
    nulls = score_genes(obs, Z, base).merge(tg, on="ensembl_id", how="left")
    nulls = add_z(nulls, nulls)
    nulls.to_csv(S3 / "null_scores.csv", index=False)
    ctrl_proj = Z[m["control"]] @ axis
    ref_proj = Z[m["reference"]] @ axis
    gates = {"auroc_donor_grouped": round(auroc, 4), "auroc_pass": auroc >= GATE_AUROC,
             "identity_min_null": round(float(nulls["identity"].min()), 4),
             "identity_median_null": round(float(nulls["identity"].median()), 4),
             "identity_pass_nulls": bool((nulls["identity"] >= GATE_IDENTITY).mean() >= 0.95),
             "axis_gap": round(float(np.linalg.norm(h - d)), 5),
             "ref_minus_ctrl_on_axis": round(float(ref_proj.mean() - ctrl_proj.mean()), 5),
             "null_delta_mean": float(nulls["delta"].mean()), "null_delta_sd": float(nulls["delta"].std()),
             "null_per_bin": {f"det{a}_de{b}": int(n) for (a, b), n in nulls.groupby(["det_bin", "de_bin"]).size().items()}}
    (SCREEN / "gates.json").write_text(json.dumps(gates, indent=2, default=bool))
    print(json.dumps(gates, indent=2, default=bool))
    print(nulls.sort_values("z", ascending=False)[["symbol", "de_bin", "det_bin", "n_cells", "delta", "z", "ci_low",
                                                    "identity"]].head(10).to_string(index=False))


def person(name, embs):
    base = dict(np.load(BASE, allow_pickle=False))
    tg = pd.read_csv(S3 / "testable_genes.csv")
    nulls = pd.read_csv(S3 / "null_scores.csv")
    parts, anchors = [], {}
    for e in embs:
        f = re.search(r"(s3_[a-z]+_\d+)", Path(e).name).group(1)
        obs, Z = load(e, f)
        a = np.flatnonzero(obs["perturbation"].astype(str).values == "anchor")
        ctrl_row = {c: i for i, c in enumerate(base["control_ids"])}
        b = np.array([ctrl_row[s] for s in obs["source_cell"].astype(str).values[a]])
        diff = float(np.abs(Z[a] - base["control"][b]).max())
        anchors[f] = diff
        print(f"{f}: {Z.shape}, anchor max |diff| vs shared job = {diff:.2e}")
        if diff > 1e-3:
            print(f"  WARNING {f}: anchor cells differ from the shared job; deltas may be offset")
        parts.append(score_genes(obs, Z, base).assign(file=f))
    res = pd.concat(parts, ignore_index=True)
    mine = tg[tg["owner"] == name]
    nul = nulls[nulls["owner"] == name].drop(columns=[c for c in ("z", "passed", "null_n", "null_de_bin") if c in nulls])
    res = res.merge(tg, on="ensembl_id", how="left")
    res = pd.concat([res, nul.assign(file="s3_shared")], ignore_index=True)
    res = add_z(res, nulls)
    res["is_null"] = res["ensembl_id"].isin(nulls["ensembl_id"]).astype(int)
    out = mine.merge(res[["ensembl_id", "file", "is_null", "n_cells", "n_donors", "delta", "delta_sd", "ci_low", "z",
                          "passed", "identity", "self_cos_median", "null_n", "null_de_bin"]],
                     on="ensembl_id", how="left")
    out["tested"] = out["delta"].notna().astype(int)
    out["passed"] = out["passed"].fillna(0).astype(int)
    out["untested_reason"] = np.where(out["tested"] == 1, "",
                                      np.where(~out["in_vocab"], "not_in_vocab",
                                               np.where(out["det_infl_fibro"] < 0.10, "detection_lt_10pct", "not_run")))
    missing = out[(out["testable"] == 1) & (out["tested"] == 0)]
    if len(missing):
        print(f"WARNING: {len(missing)} testable genes have no score (not in any embedding file given)")
    out.to_csv(SPLIT / f"results_{name}.csv", index=False)
    (SCREEN / f"anchors_{name}.json").write_text(json.dumps(anchors, indent=2))
    t = out[out["tested"] == 1]
    print(f"{name}: {len(out):,} genes, tested {len(t):,}, passed {t['passed'].sum()}, "
          f"identity >= 0.95 in {(t['identity'] >= GATE_IDENTITY).mean():.1%} of tested genes")
    print(t.sort_values("z", ascending=False)[["symbol", "de_bin", "det_bin", "n_cells", "delta", "z", "ci_low",
                                               "passed"]].head(20).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shared", metavar="EMB")
    ap.add_argument("--person", choices=["pat", "dae", "batuhan"])
    ap.add_argument("embs", nargs="*")
    a = ap.parse_args()
    if a.shared:
        shared(a.shared)
    if a.person:
        person(a.person, a.embs)


if __name__ == "__main__":
    main()

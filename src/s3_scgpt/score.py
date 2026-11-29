"""S3b scGPT check (PLAN §4 S3b), step 2: score scGPT embeddings from Helical.

  --shared emb_s3b_shared.npy
      Gates (stop if either fails; PLAN): donor-grouped AUROC inflamed vs healthy >= 0.65 on the
      unedited cells; >= 95% of null genes keep identity >= 0.95. Also checks the 30 duplicated
      anchor cells embed exactly like their control cells in the same job (input deterministic).
      Writes results/s3_scgpt/shared_base.npz, null_scores.csv, gates.json.
  --hits emb_s3b_hits.npy
      Anchor cells vs the shared job, scores the hits, z against the nulls (same detection x DE
      bins as S3), writes results/s3_scgpt/s3_scgpt.csv (every Geneformer-passed gene + every null).

Δ per knockout cell = (z_ko - z_base) · (h - d)/|h - d| (paired; see build.py), h, d = mean of
per-donor mean embeddings of reference / control, from scGPT's own embeddings. ci_low, z, identity:
same functions as src/s3_geneformer/score.py.

Rule fixed before the results (PLAN): confirmed = scGPT z > 0 and scGPT ci_low > 0.

Run from the repo root:
  .venv/bin/python -m src.s3_scgpt.score --shared results/s3_scgpt/embeddings/emb_s3b_shared.npy
  .venv/bin/python -m src.s3_scgpt.score --hits   results/s3_scgpt/embeddings/emb_s3b_hits.npy
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd

from src.s3_geneformer.score import (ANCHOR_TOL, GATE_AUROC, GATE_IDENTITY, SEED, add_z, boot_ci_low, cos_d,
                                     donor_centroid, gate_auroc)
from src.s3_scgpt import context
FIXED = ("reference", "control", "other_type", "anchor")


def load(emb_path, name, c=None):
    c = c or context.get("fibro")
    obs = ad.read_h5ad(c.h5 / f"{name}.h5ad", backed="r").obs.copy()
    Z = np.load(emb_path).astype(np.float64)
    assert Z.shape[0] == len(obs), f"{emb_path}: {Z.shape[0]} rows vs {len(obs)} cells in {name}.h5ad"
    return obs, Z


def anchor_diff(obs, Z, control_ids, Zc):
    a = np.flatnonzero(obs["perturbation"].astype(str).values == "anchor")
    row = {c: i for i, c in enumerate(control_ids)}
    b = np.array([row[s] for s in obs["source_cell"].astype(str).values[a]])
    return float(np.abs(Z[a] - Zc[b]).max())


def score_pairs(obs, Z, base):
    pert, role = obs["perturbation"].astype(str).values, obs["role"].astype(str).values
    src, donors = obs["source_cell"].astype(str).values, obs["individual_id"].astype(str).values
    rng = np.random.default_rng(SEED)
    rows = []
    for g in pd.unique(pert):
        if g in FIXED:
            continue
        b, k = np.flatnonzero((pert == g) & (role == "base")), np.flatnonzero((pert == g) & (role == "ko"))
        assert (src[b] == src[k]).all(), f"{g}: base and ko rows are not paired"
        d = (Z[k] - Z[b]) @ base["axis"]
        rows.append({"ensembl_id": g, "n_cells": len(k), "n_donors": len(set(donors[k])),
                     "delta": d.mean(), "delta_sd": d.std(), "ci_low": boot_ci_low(d, donors[k], rng),
                     "identity": float(np.mean(cos_d(Z[k], base["fib_centroid"]) < cos_d(Z[k], base["other_centroid"])))})
    return pd.DataFrame(rows)


def shared(emb, c):
    obs, Z = load(emb, f"{c.prefix}_shared", c)
    p, donors = obs["perturbation"].astype(str).values, obs["individual_id"].astype(str).values
    m = {b: p == b for b in FIXED}
    h = donor_centroid(Z[m["reference"]], donors[m["reference"]])
    d = donor_centroid(Z[m["control"]], donors[m["control"]])
    base = {"control": Z[m["control"]],
            "control_ids": obs.loc[m["control"], "source_cell"].astype(str).to_numpy().astype("U"),
            "axis": (h - d) / np.linalg.norm(h - d),
            "fib_centroid": Z[m["reference"] | m["control"]].mean(0), "other_centroid": Z[m["other_type"]].mean(0)}
    np.savez_compressed(c.out / "shared_base.npz", **base)
    auroc = gate_auroc(Z[m["reference"]], Z[m["control"]], donors[m["reference"]], donors[m["control"]])
    tg = context.testable(c)
    nulls = add_z(*(2 * [score_pairs(obs, Z, base).merge(tg, on="ensembl_id", how="left")]))
    nulls["confirmed"] = ((nulls["z"] > 0) & (nulls["ci_low"] > 0)).astype(int)
    nulls.to_csv(c.out / "null_scores.csv", index=False)
    ident_share = float((nulls["identity"] >= GATE_IDENTITY).mean())
    gates = {"auroc_donor_grouped": round(auroc, 4), "auroc_pass": auroc >= GATE_AUROC,
             "identity_share_nulls_ge_0.95": round(ident_share, 4), "identity_pass_nulls": ident_share >= 0.95,
             "anchor_max_abs_diff_within_job": anchor_diff(obs, Z, base["control_ids"], base["control"]),
             "null_confirm_rate": round(float(nulls["confirmed"].mean()), 4),
             "axis_gap": round(float(np.linalg.norm(h - d)), 5)}
    gates["pass"] = bool(gates["auroc_pass"] and gates["identity_pass_nulls"])
    (c.out / "gates.json").write_text(json.dumps(gates, indent=2, default=bool))
    print(json.dumps(gates, indent=2, default=bool))
    if not gates["pass"]:
        print("GATE FAILED: stop. Report 'scGPT does not separate the disease state in these cells'; "
              "S3 support falls back to Geneformer `passed` (src.s3_scgpt.apply does this).")


def hits(emb, c):
    gates = json.loads((c.out / "gates.json").read_text())
    if not gates["pass"]:
        raise SystemExit("run 1 gates failed (results/s3_scgpt/gates.json): run 2 should not have been run")
    base = dict(np.load(c.out / "shared_base.npz", allow_pickle=False))
    obs, Z = load(emb, f"{c.prefix}_hits", c)
    diff = anchor_diff(obs, Z, base["control_ids"], base["control"])
    print(f"anchor max |diff| vs shared job = {diff:.2e}")
    if diff > ANCHOR_TOL:
        raise SystemExit(f"anchor cells differ from the shared job ({diff:.2e} > {ANCHOR_TOL}); the jobs do not "
                         "embed identical cells identically")
    tg = context.testable(c)
    nulls = pd.read_csv(c.out / "null_scores.csv", dtype={"ensembl_id": str})
    res = add_z(score_pairs(obs, Z, base).merge(tg, on="ensembl_id", how="left"), nulls)
    res = pd.concat([res, nulls], ignore_index=True)
    res["confirmed"] = ((res["z"] > 0) & (res["ci_low"] > 0)).astype(int)
    vc = pd.read_csv(c.out / "vocab_check.csv", dtype={"ensembl_id": str})
    s3 = pd.read_csv(c.s3 / c.main_csv, dtype={"ensembl_id": str})[["ensembl_id", "z", "passed"]]
    out = (vc.drop_duplicates("ensembl_id")[["ensembl_id", "symbol", "scgpt_symbol", "used"]]
           .merge(s3.rename(columns={"z": "gf_z", "passed": "gf_passed"}), on="ensembl_id", how="left")
           .merge(res[["ensembl_id", "n_cells", "n_donors", "delta", "delta_sd", "ci_low", "z", "identity",
                       "null_n", "confirmed"]], on="ensembl_id", how="left"))
    out["is_null"] = out["ensembl_id"].isin(nulls["ensembl_id"]).astype(int)
    out["tested"] = out["delta"].notna().astype(int)
    out["untested_reason"] = np.where(out["tested"] == 1, "", np.where(~out["used"], "not_in_scgpt_vocab", "not_run"))
    out["confirmed"] = out["confirmed"].fillna(0).astype(int)
    out.drop(columns="used").to_csv(c.out / "s3_scgpt.csv", index=False)
    h, n = out[out["gf_passed"] == 1], out[out["is_null"] == 1]
    print(f"Geneformer hits: {len(h)}, tested in scGPT {h['tested'].sum()}, confirmed {h['confirmed'].sum()} "
          f"({h.loc[h['tested'] == 1, 'confirmed'].mean():.1%} of tested); nulls confirmed "
          f"{n['confirmed'].mean():.1%} (chance rate)")
    print(h.sort_values("z", ascending=False)[["symbol", "gf_z", "n_cells", "delta", "z", "ci_low", "identity",
                                               "confirmed"]].head(25).to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--shared", metavar="EMB")
    g.add_argument("--hits", metavar="EMB")
    ap.add_argument("--context", choices=list(context.CTX), default="fibro")
    a = ap.parse_args()
    c = context.get(a.context)
    shared(a.shared, c) if a.shared else hits(a.hits, c)


if __name__ == "__main__":
    main()

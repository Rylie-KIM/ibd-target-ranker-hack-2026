"""scGPT knockout of every held-out known target (S6 positive) that is testable in a context.

A check, never a ranking input (S6 stays held out of the ranking; PLAN §7). Same design as the S3b
hits run (src/s3_scgpt/build.py --hits and score.py --hits): same cells, paired base/ko knockouts,
30 anchor cells, and the shared run-1 base (axis, null genes, gates) already embedded for the context.
Only the gene list differs: S6 positives that are testable in the context (in U, in Geneformer's
vocabulary, detected in >= 10% of inflamed cells of that type) and in scGPT's vocabulary.

  build   .venv/bin/python -m src.s3_scgpt.known build --context fibro|macro
          -> <out>/embeddings/<prefix>_known.h5ad, <out>/manifest_known.json, <out>/known_genes.csv
  (embed that file with scGPT on Helical; save as <out>/embeddings/emb_<prefix>_known.npy)
  score   .venv/bin/python -m src.s3_scgpt.known score --context fibro|macro <emb.npy>
          -> <out>/s3_scgpt_known.csv (scGPT delta, z against the shared nulls, ci_low, confirmed;
             Geneformer z alongside)
"""
import argparse
import json

import numpy as np
import pandas as pd
import scipy.sparse as sp

from src import common
from src.s3_scgpt import build as B
from src.s3_scgpt import context
from src.s3_scgpt import score as S


def positives() -> set:
    lab = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    lab = lab[lab["label_positive"] == True]
    return set(common.symbol_to_ensembl(lab["symbol"]).dropna())


def build(c):
    blocks, var_atlas = context.load_cells(c)
    gv = B.scgpt_genes(var_atlas)
    used = gv[gv["used"]]
    var = pd.DataFrame({"ensembl_id": used["ensembl_id"].values, "atlas_symbol": used["symbol"].values},
                       index=pd.Index(used["scgpt_symbol"].values, dtype=object))
    ctrl = blocks["control"][:, used["atlas_col"].to_numpy()].copy()
    ctrl.X = sp.csr_matrix(ctrl.X)
    col = {e: j for j, e in enumerate(used["ensembl_id"])}
    tg = context.testable(c)
    s3 = pd.read_csv(c.s3 / c.main_csv, dtype={"ensembl_id": str})
    pos = positives()
    genes = (s3[s3["ensembl_id"].isin(pos)][["ensembl_id", "symbol", "atlas_position", "tested"]]
             .merge(gv[["ensembl_id", "scgpt_symbol", "used"]], on="ensembl_id", how="left"))
    genes["testable"] = genes["tested"].fillna(0).astype(int).eq(1)  # Geneformer-testable (detected in >= 10%)
    genes.to_csv(c.out / "known_genes.csv", index=False)
    run = genes[genes["testable"] & genes["used"].fillna(False)]
    print(f"{c.name}: {len(pos)} S6 positives, {len(genes)} in the S3 table, testable {int(genes.testable.sum())}, "
          f"in scGPT vocabulary and run {len(run)}")
    anchor = (B.capped(sp.csr_matrix(ctrl.X))[:B.N_ANCHOR], ctrl.obs.iloc[:B.N_ANCHOR], "anchor", "")
    parts, rows, n = [anchor], [], B.N_ANCHOR
    for r in run.itertuples():
        Bm, K, o = B.paired_knockout(ctrl, col[r.ensembl_id], r.atlas_position)
        rows.append({"ensembl_id": r.ensembl_id, "symbol": r.symbol, "scgpt_symbol": r.scgpt_symbol,
                     "n_cells": Bm.shape[0], "first_row": n})
        parts += [(Bm, o, r.ensembl_id, "base"), (K, o, r.ensembl_id, "ko")]
        n += 2 * Bm.shape[0]
    f = B.write_file(f"{c.prefix}_known", parts, var, rows, c)
    manifest = {"set": "known", "context": c.name, "model": "scgpt", "genes": len(rows), "file": f,
                "quote_credits": round(0.4 + 8e-6 * f["cells"], 4)}
    (c.out / "manifest_known.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps(manifest, indent=2))


def score(emb, c):
    base = dict(np.load(c.out / "shared_base.npz", allow_pickle=False))
    obs, Z = S.load(emb, f"{c.prefix}_known", c)
    diff = S.anchor_diff(obs, Z, base["control_ids"], base["control"])
    print(f"anchor max |diff| vs shared job = {diff:.2e}")
    if diff > S.ANCHOR_TOL:
        raise SystemExit(f"anchor cells differ from the shared job ({diff:.2e} > {S.ANCHOR_TOL})")
    tg = context.testable(c)
    nulls = pd.read_csv(c.out / "null_scores.csv", dtype={"ensembl_id": str})
    res = S.add_z(S.score_pairs(obs, Z, base).merge(tg, on="ensembl_id", how="left"), nulls)
    res["confirmed"] = ((res["z"] > 0) & (res["ci_low"] > 0)).astype(int)
    genes = pd.read_csv(c.out / "known_genes.csv", dtype={"ensembl_id": str})
    s3 = pd.read_csv(c.s3 / c.main_csv, dtype={"ensembl_id": str})[["ensembl_id", "z", "passed"]]
    out = (genes.merge(s3.rename(columns={"z": "gf_z", "passed": "gf_passed"}), on="ensembl_id", how="left")
           .merge(res[["ensembl_id", "n_cells", "n_donors", "delta", "ci_low", "z", "identity", "confirmed"]]
                  .rename(columns={"z": "scgpt_z", "ci_low": "scgpt_ci_low", "delta": "scgpt_delta"}),
                  on="ensembl_id", how="left"))
    out.to_csv(c.out / "s3_scgpt_known.csv", index=False)
    t = out[out["scgpt_delta"].notna()]
    print(f"{c.name}: scored {len(t)}, scGPT-confirmed {int(t['confirmed'].sum())} "
          f"({t['confirmed'].mean():.1%}); null confirmation rate {nulls.assign(c=(nulls.z > 0) & (nulls.ci_low > 0)).c.mean():.1%}")
    print(t.sort_values("scgpt_z", ascending=False)[["symbol", "gf_z", "scgpt_z", "scgpt_ci_low", "identity",
                                                      "confirmed"]].to_string(index=False))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["build", "score"])
    ap.add_argument("emb", nargs="?")
    ap.add_argument("--context", choices=list(context.CTX), default="fibro")
    a = ap.parse_args()
    c = context.get(a.context)
    build(c) if a.step == "build" else score(a.emb, c)


if __name__ == "__main__":
    main()

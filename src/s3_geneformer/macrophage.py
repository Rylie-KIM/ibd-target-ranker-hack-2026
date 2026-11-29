"""S3 second context (PLAN §4 S3 "second context (ITGA4+)"): Geneformer knockouts in macrophages.

Same method as the fibroblast screen, with one cell type swapped. The sampling, knockout and
scoring functions are imported from sample_cells.py, knockout.py and score.py unchanged; only the
settings in CONFIG differ. Everything this writes goes under results/s3_geneformer/macrophage/
(embeddings and h5ad under results/s3_geneformer/embeddings/macrophage/, git-ignored), so the
fibroblast S3 files are never touched.

  reference   300 healthy ITGA4+ macrophages (<= 10 per donor)
  control     300 CD_inflamed ITGA4+ macrophages (<= 10 per donor); knockouts are copies of these
  other_type  300 fibroblasts (<= 10 per donor), for the identity gate (edited macrophages must
              stay closer to the macrophage centroid than to the fibroblast centroid)

Testable gene: in the gene universe U (results/universe/universe.csv), in Geneformer's vocabulary,
and detected (>= 1 UMI) in >= 10% of all inflamed ITGA4+ macrophages in the atlas.
Nulls: 150 testable genes, 50 per macrophage-ITGA4 |Wald| bin (< 2, 2-5, >= 5), spread over
detection bins, same exclusions as the fibroblast pool. They are embedded once in the shared file.
One person runs every testable gene (no split).

Steps (repo root):
  .venv/bin/python -m src.s3_geneformer.macrophage setup     # cells, testable genes, nulls (local)
  .venv/bin/python -m src.s3_geneformer.macrophage build     # Helical input files (local)
  (embed every file with gf-12L-38M-i4096; save as embeddings/macrophage/emb_<file>.npy)
  .venv/bin/python -m src.s3_geneformer.macrophage score     # gates, nulls, z -> s3_macrophage.csv

Main output: results/s3_geneformer/macrophage/s3_macrophage.csv, one row per gene in U:
ensembl_id, symbol, tested, delta, z, ci_low, passed, score (= z), then extras. Not yet an input
to the ranking: how it enters (e.g. best z over the two cell types) is a team decision.
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.common import ATLAS, DE_FIRST_PASS, ROOT, results_dir
from src.s3_geneformer import knockout as ko
from src.s3_geneformer import score as sc
from src.s3_geneformer.sample_cells import NOT_CODING, sample_by_donor
from src.s3_geneformer.vocab import geneformer_vocab

# Helical cannot read pandas-3 "nullable-string-array" obs/var names ("Index of obs must match
# index of X"); write the older "string-array" format.
ad.settings.allow_write_nullable_strings = False

# ===================================== CONFIG =====================================
LABEL = "Macrophages ITGA4+"
OTHER = ["Fibroblasts"]
DE_COL = "de_score_macro_ITGA4"
AMBIENT_COL = "ambient_macro_ITGA4"
N_REF = N_CTRL = N_OTHER = 300
PER_DONOR = 10
MIN_DET = 0.10
SEED = 20261128
DET_BINS = [0.10, 0.25, 0.50, 1.01]
DE_BINS = [0, 2, 5, np.inf]
N_NULL_PER_DE_BIN = 50
CELLS_PER_GENE, N_ANCHOR, MAX_CELLS = ko.CELLS_PER_GENE, ko.N_ANCHOR, 45000   # as the fibroblast run
GATE_AUROC, GATE_IDENTITY, ANCHOR_TOL = sc.GATE_AUROC, sc.GATE_IDENTITY, sc.ANCHOR_TOL
# ==================================================================================

OUT = results_dir("s3_geneformer") / "macrophage"
H5 = results_dir("s3_geneformer") / "embeddings" / "macrophage"
UNIVERSE = ROOT / "results" / "universe" / "universe.csv"


def setup():
    OUT.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(ATLAS, backed="r")
    obs = a.obs
    rng = np.random.default_rng(SEED)
    mac = obs["label"].values == LABEL
    ref_i = sample_by_donor(obs, np.flatnonzero(mac & (obs["condition"].values == "Healthy")), N_REF, PER_DONOR, rng)
    ctrl_i = sample_by_donor(obs, np.flatnonzero(mac & (obs["condition"].values == "CD_inflamed")), N_CTRL, PER_DONOR, rng)
    other_i = sample_by_donor(obs, np.flatnonzero(obs["label"].isin(OTHER).values), N_OTHER, PER_DONOR,
                              np.random.default_rng(SEED + 1))
    cells = pd.concat([pd.DataFrame({"cell_id": obs.index[i].astype(str), "atlas_row": i, "block": b,
                                     "individual_id": obs["individual_id"].iloc[i].astype(str).values,
                                     "condition": obs["condition"].iloc[i].astype(str).values,
                                     "label": obs["label"].iloc[i].astype(str).values})
                       for b, i in [("reference", ref_i), ("control", ctrl_i), ("other_type", other_i)]],
                      ignore_index=True)
    cells.to_csv(OUT / "cells_sampled.csv", index=False)

    infl = np.flatnonzero(mac & (obs["condition"].values == "CD_inflamed"))
    det = np.asarray((sp.csr_matrix(a[infl].to_memory().X) > 0).mean(0)).ravel()
    u = pd.read_csv(UNIVERSE, usecols=["ensembl_id"])
    g = pd.DataFrame({"atlas_position": np.arange(1, a.n_vars + 1),
                      "ensembl_id": a.var["gene_ids"].astype(str).values, "symbol": a.var_names.astype(str)})
    g = g[g["ensembl_id"].isin(u["ensembl_id"])].copy()
    vocab = geneformer_vocab()
    g["in_vocab"] = g["ensembl_id"].isin(vocab)
    g["det_infl_macro"] = det[g["atlas_position"].values - 1].round(4)
    de = pd.read_csv(DE_FIRST_PASS / "de_summary.csv", usecols=["ensembl_id", DE_COL, AMBIENT_COL, "exclude_reason"])
    g = g.merge(de.drop_duplicates("ensembl_id"), on="ensembl_id", how="left")
    g = g.rename(columns={DE_COL: "de_score_macro", AMBIENT_COL: "ambient_macro"})
    g["det_bin"] = pd.cut(g["det_infl_macro"], DET_BINS, right=False, labels=False)
    g["de_bin"] = pd.cut(g["de_score_macro"].abs().fillna(0), DE_BINS, right=False, labels=False)
    g["testable"] = (g["in_vocab"] & (g["det_infl_macro"] >= MIN_DET)).astype(int)
    cols = ["atlas_position", "ensembl_id", "symbol", "in_vocab", "det_infl_macro", "de_score_macro",
            "ambient_macro", "det_bin", "de_bin", "testable"]
    g[cols].to_csv(OUT / "testable_genes.csv", index=False)

    nrng = np.random.default_rng(SEED + 2)
    ok = g[(g["testable"] == 1) & g["exclude_reason"].isna() & g["de_score_macro"].notna()
           & ~g["symbol"].str.contains(NOT_CODING)]
    picked = []
    for b in range(3):
        pool = ok[ok["de_bin"] == b]
        groups = {d: list(nrng.permutation(pool.index[pool["det_bin"] == d].values)) for d in range(3)}
        take = []
        while len(take) < N_NULL_PER_DE_BIN and any(groups.values()):
            for d in range(3):
                if groups[d] and len(take) < N_NULL_PER_DE_BIN:
                    take.append(groups[d].pop())
        picked += take
    nulls = g.loc[sorted(picked), cols]
    nulls.to_csv(OUT / "null_genes.csv", index=False)
    print(cells.groupby("block").agg(cells=("cell_id", "size"), donors=("individual_id", "nunique")))
    print(f"inflamed {LABEL}: {len(infl):,} cells | genes in U: {len(g):,} | in vocab: {int(g.in_vocab.sum()):,} "
          f"| testable: {int(g.testable.sum()):,}")
    print("nulls per (de_bin, det_bin):", nulls.groupby(["de_bin", "det_bin"]).size().to_dict())


def load_blocks():
    cells = pd.read_csv(OUT / "cells_sampled.csv")
    a = ad.read_h5ad(ATLAS, backed="r")
    blocks = {}
    for b in ("reference", "control", "other_type"):
        x = a[cells.loc[cells["block"] == b, "atlas_row"].to_numpy()].to_memory()
        x.X = sp.csr_matrix(x.X, dtype=np.float32)
        assert list(x.obs_names.astype(str)) == cells.loc[cells["block"] == b, "cell_id"].tolist()
        blocks[b] = x
    var = a.var.copy()
    var["symbol"] = var.index.astype(str)
    var.index = var["gene_ids"].astype(str).values
    return blocks, var


def build():
    H5.mkdir(parents=True, exist_ok=True)
    ko.H5, ko.OUT = H5, OUT          # knockout.write_file writes to these module paths
    blocks, var = load_blocks()
    ctrl = blocks["control"]
    tg = pd.read_csv(OUT / "testable_genes.csv")
    nulls = pd.read_csv(OUT / "null_genes.csv")
    files = []
    # shared file: unedited reference/control/other + the null knockouts
    parts = [(blocks[b].X, blocks[b].obs, b) for b in ("reference", "control", "other_type")]
    rows, n = [], sum(x.shape[0] for x, _, _ in parts)
    for r, X, o in ko.ko_parts(nulls, ctrl, var):
        rows.append({"ensembl_id": r.ensembl_id, "symbol": r.symbol, "n_cells": X.shape[0], "first_row": n})
        parts.append((X, o, r.ensembl_id))
        n += X.shape[0]
    files.append(ko.write_file("s3m_shared", parts, var, rows))
    # screen files: every other testable gene, each file starting with 30 anchor control cells
    mine = tg[(tg["testable"] == 1) & ~tg["ensembl_id"].isin(nulls["ensembl_id"])]
    anchor = (ctrl.X[:N_ANCHOR], ctrl.obs.iloc[:N_ANCHOR], "anchor")
    k, parts, rows, n = 1, [anchor], [], N_ANCHOR
    for r, X, o in ko.ko_parts(mine, ctrl, var):
        if n + X.shape[0] > MAX_CELLS:
            files.append(ko.write_file(f"s3m_screen_{k}", parts, var, rows))
            k, parts, rows, n = k + 1, [anchor], [], N_ANCHOR
        rows.append({"ensembl_id": r.ensembl_id, "symbol": r.symbol, "n_cells": X.shape[0], "first_row": n})
        parts.append((X, o, r.ensembl_id))
        n += X.shape[0]
    files.append(ko.write_file(f"s3m_screen_{k}", parts, var, rows))
    manifest = {"context": LABEL, "other_type": OTHER, "cells_per_gene": CELLS_PER_GENE, "n_anchor": N_ANCHOR,
                "seed": SEED, "var_names": "ensembl", "files": files,
                "total_cells": sum(f["cells"] for f in files), "total_bytes": sum(f["bytes"] for f in files),
                "quote_est": round(sum(0.3 + f["cells"] * 9e-6 for f in files), 4)}
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps({k: v for k, v in manifest.items() if k != "files"}, indent=2))


def load_emb(name):
    obs = ad.read_h5ad(H5 / f"{name}.h5ad", backed="r").obs.copy()
    Z = np.load(H5 / f"emb_{name}.npy").astype(np.float64)
    assert Z.shape[0] == len(obs), f"emb_{name}.npy: {Z.shape[0]} rows vs {len(obs)} cells"
    return obs, Z


def score():
    tg = pd.read_csv(OUT / "testable_genes.csv")
    # score.add_z reads the DE score from `de_score_fibro`; here that column holds the macrophage DE
    tgz = tg.assign(de_score_fibro=tg["de_score_macro"])
    obs, Z = load_emb("s3m_shared")
    p = obs["perturbation"].astype(str).values
    m = {b: p == b for b in ("reference", "control", "other_type")}
    donors = obs["individual_id"].astype(str).values
    h = sc.donor_centroid(Z[m["reference"]], donors[m["reference"]])
    d = sc.donor_centroid(Z[m["control"]], donors[m["control"]])
    auroc = sc.gate_auroc(Z[m["reference"]], Z[m["control"]], donors[m["reference"]], donors[m["control"]])
    base = {"control": Z[m["control"]], "control_ids": obs.loc[m["control"], "source_cell"].astype(str).to_numpy(),
            "axis": (h - d) / np.linalg.norm(h - d),
            "fib_centroid": Z[m["reference"] | m["control"]].mean(0),     # = this context's (macrophage) centroid
            "other_centroid": Z[m["other_type"]].mean(0)}
    nulls = sc.score_genes(obs, Z, base).merge(tgz, on="ensembl_id", how="left")
    nulls = sc.add_z(nulls, nulls)
    nulls.to_csv(OUT / "null_scores.csv", index=False)
    gates = {"context": LABEL, "auroc_donor_grouped": round(auroc, 4), "auroc_pass": bool(auroc >= GATE_AUROC),
             "identity_median_null": round(float(nulls["identity"].median()), 4),
             "identity_pass_nulls": bool((nulls["identity"] >= GATE_IDENTITY).mean() >= 0.95),
             "axis_gap": round(float(np.linalg.norm(h - d)), 5),
             "null_delta_mean": float(nulls["delta"].mean()), "null_delta_sd": float(nulls["delta"].std())}
    print(json.dumps(gates, indent=2))
    (OUT / "gates.json").write_text(json.dumps(gates, indent=2))
    if not (gates["auroc_pass"] and gates["identity_pass_nulls"]):
        raise SystemExit("a gate failed: stop here, do not score the screen files")

    manifest = json.loads((OUT / "manifest.json").read_text())
    parts, anchors = [], {}
    ctrl_row = {c: i for i, c in enumerate(base["control_ids"])}
    for f in [x["name"] for x in manifest["files"] if x["name"] != "s3m_shared"]:
        o, Zf = load_emb(f)
        a = np.flatnonzero(o["perturbation"].astype(str).values == "anchor")
        b = np.array([ctrl_row[s] for s in o["source_cell"].astype(str).values[a]])
        anchors[f] = float(np.abs(Zf[a] - base["control"][b]).max())
        print(f"{f}: {Zf.shape}, anchor max |diff| vs shared job = {anchors[f]:.2e}")
        if anchors[f] > ANCHOR_TOL:
            raise SystemExit(f"{f}: anchor cells differ from the shared job; deltas would be offset")
        parts.append(sc.score_genes(o, Zf, base).assign(file=f))
    (OUT / "anchors.json").write_text(json.dumps(anchors, indent=2))
    nul = nulls.drop(columns=["z", "z_naive", "passed", "null_n", "null_de_bin"]).assign(file="s3m_shared")
    res = pd.concat(parts, ignore_index=True).merge(tgz, on="ensembl_id", how="left")
    res = sc.add_z(pd.concat([res, nul], ignore_index=True), nulls)
    res["is_null"] = res["ensembl_id"].isin(nulls["ensembl_id"]).astype(int)
    out = tg.merge(res[["ensembl_id", "file", "is_null", "n_cells", "n_donors", "delta", "delta_sd", "ci_low", "z",
                        "z_naive", "passed", "identity", "self_cos_median", "null_n", "null_de_bin"]],
                   on="ensembl_id", how="left")
    out["tested"] = out["delta"].notna().astype(int)
    missing = out[(out["testable"] == 1) & (out["tested"] == 0)]
    if len(missing):
        raise SystemExit(f"{len(missing)} testable genes have no score: embed every file in manifest.json")
    out["passed"] = out["passed"].fillna(0).astype(int)
    out["score"] = out["z"]
    out["untested_reason"] = np.where(out["tested"] == 1, "", np.where(~out["in_vocab"], "not_in_vocab",
                                                                       "detection_lt_10pct"))
    cols = ["ensembl_id", "symbol", "tested", "delta", "z", "ci_low", "passed", "score", "z_naive", "atlas_position",
            "n_cells", "n_donors", "delta_sd", "identity", "self_cos_median", "det_infl_macro", "de_score_macro",
            "ambient_macro", "det_bin", "de_bin", "is_null", "null_n", "untested_reason"]
    out = out.sort_values("atlas_position")[cols]
    out.to_csv(OUT / "s3_macrophage.csv", index=False)
    t = out[out["tested"] == 1]
    print(f"{LABEL}: {len(out):,} genes in U, tested {len(t):,}, passed {int(t['passed'].sum())}, "
          f"identity >= 0.95 in {(t['identity'] >= GATE_IDENTITY).mean():.1%} of tested genes")
    print(t.sort_values("z", ascending=False)[["symbol", "de_bin", "det_bin", "n_cells", "delta", "z", "ci_low",
                                               "passed"]].head(20).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["setup", "build", "score"])
    {"setup": setup, "build": build, "score": score}[ap.parse_args().step]()

"""S3 full screen (PLAN §4 S3), shared set-up step 1: fixed cells, testable genes, null pool.

Everyone (Pat, Dae, Batuhan) uses exactly what this writes, so every block is scored on the same
cells, the same healthy/inflamed axis and the same null genes.

Cells (same sampling as the pilot, so the pilot's cells are reused exactly):
  reference   300 healthy fibroblasts (<= 10 per donor)
  control     300 inflamed fibroblasts (<= 10 per donor); knockouts are copies of these cells
  other_type  300 macrophages CD163-hi/lo (<= 10 per donor), for the identity gate

Testable genes: Ensembl ID in Geneformer's vocabulary (gc104M) and detected (>= 1 UMI) in >= 10%
of all 1,980 inflamed fibroblasts in the atlas. Everything else is tested = 0 and needs no run.
(Counts per block: Pat 3,126, Dae 3,121, Batuhan 2,702.)

Null pool: 150 testable genes, 50 in each fibroblast |Wald| bin (< 2, 2-5, >= 5; first-pass DE,
inflamed vs healthy), each spread as evenly as possible over detection 10-25 / 25-50 / >= 50%.
Eligible: not flagged in de_summary `exclude_reason`, looks protein-coding by symbol (no
universe.csv yet; the heuristic drops lncRNA/antisense/miRNA/clone-name genes), not ribosomal,
mitochondrial, Ig/TCR or haemoglobin, and not the two pilot positive controls (OSMR, IL1R1).
No S6 labels are used (PLAN: labels are never an input).

Writes  results/s3_geneformer/cells_sampled.csv   cell_id, block, individual_id, condition, label
        results/s3_geneformer/testable_genes.csv  every atlas gene: atlas_position, ensembl_id,
                                                  symbol, owner, in_vocab, det_infl_fibro,
                                                  de_score_fibro, det_bin, de_bin, testable
        results/s3_geneformer/null_genes.csv      the 150 null genes (same columns)

Run from the repo root:  .venv/bin/python -m src.s3_geneformer.sample_cells
"""
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.common import ATLAS, DE_FIRST_PASS, results_dir
from src.s3_geneformer.vocab import geneformer_vocab

OUT = results_dir("s3_geneformer")
SPLIT = OUT / "split"
LABEL = "Fibroblasts"
OTHER = ["Macrophages CD163-hi", "Macrophages CD163-lo"]
N_REF = N_CTRL = N_OTHER = 300
PER_DONOR = 10
MIN_DET = 0.10
SEED = 20261128
DET_BINS = [0.10, 0.25, 0.50, 1.01]   # detection in inflamed fibroblasts
DE_BINS = [0, 2, 5, np.inf]           # |Wald|, fibroblasts, inflamed vs healthy
N_NULL_PER_DE_BIN = 50
POSITIVE_CONTROLS = ["OSMR", "IL1R1"]   # PLAN §4 S3 pilot controls: never nulls
NOT_CODING = re.compile(
    r"^(?:A[CLP]\d{6}\.\d+|LINC\d|MIR\d|SNHG|LOC\d|Z\d{5}|RP[LS]\d|MRP[LS]\d|MT-|HB[ABDEGMQZ]\d?$|"
    r"IG[HKL][VDJC]|TR[ABDG][VDJC])|-(?:AS|DT|IT|OT)\d*$")


def sample_by_donor(obs, idx, n, per_donor, rng):
    """Up to per_donor cells per donor, then n of those at random (identical to pilot_build)."""
    picked = []
    for _, grp in pd.Series(idx, index=obs.iloc[idx]["individual_id"].values).groupby(level=0, observed=True):
        v = grp.values
        picked.extend(rng.choice(v, min(per_donor, len(v)), replace=False))
    picked = np.array(picked)
    return np.sort(rng.choice(picked, min(n, len(picked)), replace=False))


def sample_cells(a):
    obs = a.obs
    rng = np.random.default_rng(SEED)
    fib = obs["label"].values == LABEL
    ref_i = sample_by_donor(obs, np.flatnonzero(fib & (obs["condition"].values == "Healthy")),
                            N_REF, PER_DONOR, rng)
    ctrl_i = sample_by_donor(obs, np.flatnonzero(fib & (obs["condition"].values == "CD_inflamed")),
                             N_CTRL, PER_DONOR, rng)
    other_i = sample_by_donor(obs, np.flatnonzero(obs["label"].isin(OTHER).values),
                              N_OTHER, PER_DONOR, np.random.default_rng(SEED + 1))
    parts = []
    for block, idx in [("reference", ref_i), ("control", ctrl_i), ("other_type", other_i)]:
        o = obs.iloc[idx]
        parts.append(pd.DataFrame({"cell_id": o.index.astype(str), "atlas_row": idx, "block": block,
                                   "individual_id": o["individual_id"].astype(str).values,
                                   "condition": o["condition"].astype(str).values,
                                   "label": o["label"].astype(str).values}))
    return pd.concat(parts, ignore_index=True)


def gene_table(a):
    obs = a.obs
    infl = np.flatnonzero((obs["label"].values == LABEL) & (obs["condition"].values == "CD_inflamed"))
    X = sp.csr_matrix(a[infl].to_memory().X)
    det = np.asarray((X > 0).mean(0)).ravel()
    vocab = geneformer_vocab()
    owners = pd.concat([pd.read_csv(SPLIT / f"genes_{p}.csv").assign(owner=p)
                        for p in ("pat", "dae", "batuhan")], ignore_index=True)
    ens = a.var["gene_ids"].astype(str).values
    assert (owners.sort_values("atlas_position")["ensembl_id"].values == ens).all(), "split != atlas order"
    g = owners.sort_values("atlas_position").reset_index(drop=True)
    g["in_vocab"] = [e in vocab for e in g["ensembl_id"]]
    g["det_infl_fibro"] = det.round(4)
    de = pd.read_csv(DE_FIRST_PASS / "de_summary.csv", usecols=["ensembl_id", "de_score_fibro", "exclude_reason"])
    de = de.drop_duplicates("ensembl_id")
    g = g.merge(de, on="ensembl_id", how="left")
    g["det_bin"] = pd.cut(g["det_infl_fibro"], DET_BINS, right=False, labels=False)
    g["de_bin"] = pd.cut(g["de_score_fibro"].abs().fillna(0), DE_BINS, right=False, labels=False)
    g["testable"] = (g["in_vocab"] & (g["det_infl_fibro"] >= MIN_DET)).astype(int)
    return g, int(len(infl))


def null_pool(g):
    rng = np.random.default_rng(SEED + 2)
    ok = g[(g["testable"] == 1) & g["exclude_reason"].isna()
           & ~g["symbol"].astype(str).str.contains(NOT_CODING)
           & ~g["symbol"].isin(POSITIVE_CONTROLS)].copy()
    picked = []
    for de_bin in range(3):
        pool = ok[ok["de_bin"] == de_bin]
        groups = {b: list(rng.permutation(pool.index[pool["det_bin"] == b].values)) for b in range(3)}
        take = []
        while len(take) < N_NULL_PER_DE_BIN and any(groups.values()):   # round-robin over det bins
            for b in range(3):
                if groups[b] and len(take) < N_NULL_PER_DE_BIN:
                    take.append(groups[b].pop())
        picked.extend(take)
    return g.loc[sorted(picked)]


def main():
    a = ad.read_h5ad(ATLAS, backed="r")
    cells = sample_cells(a)
    cells.to_csv(OUT / "cells_sampled.csv", index=False)
    g, n_infl = gene_table(a)
    cols = ["atlas_position", "ensembl_id", "symbol", "owner", "in_vocab", "det_infl_fibro",
            "de_score_fibro", "det_bin", "de_bin", "testable"]
    g[cols].to_csv(OUT / "testable_genes.csv", index=False)
    nulls = null_pool(g)
    nulls[cols].to_csv(OUT / "null_genes.csv", index=False)
    print(cells.groupby("block").agg(cells=("cell_id", "size"), donors=("individual_id", "nunique")))
    print(f"inflamed fibroblasts used for detection: {n_infl}")
    print("testable per owner:", g.groupby("owner")["testable"].sum().to_dict())
    print("null genes per (de_bin, det_bin):", nulls.groupby(["de_bin", "det_bin"]).size().to_dict())


if __name__ == "__main__":
    main()

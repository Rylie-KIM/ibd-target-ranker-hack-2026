"""S3b scGPT check (PLAN §4 S3b), step 1: build the Helical input files.

  --shared   s3b_shared.h5ad: reference + control + other_type (macrophages), 30 duplicated
             control cells (`anchor`, to check the job embeds identical cells identically) and the
             150 null knockouts. Run 1; gates are checked on it.
  --hits     s3b_hits.h5ad: knockouts of the Geneformer-passed genes (null genes that passed are
             already in the shared file) + the same 30 anchor cells. Run 2, only after run 1 passes.

Cells: results/s3_geneformer/cells_sampled.csv (same as S3). Knockout cells: the same per-gene seed
choice as src/s3_geneformer/knockout.py (up to 60 control cells expressing the gene).

Input length (PLAN "Input length"): scGPT on Helical reads at most 1,200 tokens per cell (<cls> +
1,199 genes) and samples genes at random when a cell has more; 79% of the sampled fibroblasts do.
So every cell is capped here at its top MAX_GENES vocabulary genes by count (ties by atlas
order), and no cell reaches the model's limit: the input is deterministic. A plain cap would drop the
knocked-out gene from most cells (median 16 of a hit's 60 cells keep it), so knockouts are
PAIRED: for each knockout cell, `base` = top (MAX_GENES - 1) other genes + g, `ko` = the same
genes without g. Δ = (ko - base) · axis; the pair differs only by g.

var_names = current HGNC symbol (src/s3_scgpt/vocab.py), only genes in scGPT's vocabulary;
var['ensembl_id'] and var['atlas_symbol'] kept. obs['perturbation'] = reference / control /
other_type / anchor / the knocked-out Ensembl ID; obs['role'] = base / ko for knockout rows;
obs['source_cell'] = the control cell a row came from.

Writes  results/s3_scgpt/embeddings/<file>.h5ad      (git-ignored)
        results/s3_scgpt/<file>_genes.csv            ensembl_id, symbol, scgpt_symbol, n_cells, ...
        results/s3_scgpt/vocab_check.csv             every hit and null gene: in vocabulary or not
        results/s3_scgpt/manifest_<shared|hits>.json

Run from the repo root:
  .venv/bin/python -m src.s3_scgpt.build --shared
  .venv/bin/python -m src.s3_scgpt.build --hits
  add --context macro for the ITGA4+ macrophage screen (files s3bm_*, outputs in results/s3_scgpt/macrophage/)
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.common import ROOT
from src.s3_geneformer.knockout import CELLS_PER_GENE, N_ANCHOR, SEED
from src.s3_scgpt import context
from src.s3_scgpt.vocab import scgpt_genes

OUT = ROOT / "results" / "s3_scgpt"          # fibroblast context; see context.py for the others
H5 = OUT / "embeddings"
S3 = ROOT / "results" / "s3_geneformer"
MAX_GENES = 1199


def top_genes(row_idx, row_val, k):
    """Column indices of the k highest counts (ties: lower column first)."""
    if len(row_idx) <= k:
        return row_idx
    o = np.lexsort((row_idx, -row_val))[:k]
    return row_idx[o]


def capped(X, k=MAX_GENES):
    """Copy of CSR X keeping each cell's top-k genes."""
    X = X.tocsr()
    rows, cols, vals = [], [], []
    for i in range(X.shape[0]):
        a, b = X.indptr[i], X.indptr[i + 1]
        keep = set(top_genes(X.indices[a:b], X.data[a:b], k).tolist())
        for c, v in zip(X.indices[a:b], X.data[a:b]):
            if c in keep:
                rows.append(i); cols.append(c); vals.append(v)
    return sp.csr_matrix((np.asarray(vals, np.float32), (rows, cols)), shape=X.shape)


def paired_knockout(ctrl, j, atlas_position):
    """base and ko rows for gene column j (in the scGPT var), from the S3 per-gene cell choice."""
    col = ctrl.X[:, j].toarray().ravel()
    expr = np.flatnonzero(col > 0)
    rng = np.random.default_rng(SEED + int(atlas_position))
    take = np.sort(rng.choice(expr, min(CELLS_PER_GENE, len(expr)), replace=False))
    base_rows, ko_rows = [], []
    for i in take:
        a, b = ctrl.X.indptr[i], ctrl.X.indptr[i + 1]
        idx, val = ctrl.X.indices[a:b], ctrl.X.data[a:b]
        other = idx != j
        keep = top_genes(idx[other], val[other], MAX_GENES - 1)
        m = np.isin(idx, keep)
        bi, bv = np.r_[idx[m], j], np.r_[val[m], col[i]]
        base_rows.append((bi, bv))
        ko_rows.append((idx[m], val[m]))

    def mat(rs):
        r = np.concatenate([np.full(len(c), n) for n, (c, _) in enumerate(rs)])
        return sp.csr_matrix((np.concatenate([v for _, v in rs]).astype(np.float32),
                              (r, np.concatenate([c for c, _ in rs]))), shape=(len(rs), ctrl.X.shape[1]))
    o = ctrl.obs.iloc[take]
    return mat(base_rows), mat(ko_rows), o


def write_file(name, parts, var, gene_rows, ctx):
    """parts: list of (X, obs, perturbation, role)."""
    obs = pd.concat([o.assign(perturbation=p, role=r) for _, o, p, r in parts])
    obs["source_cell"] = obs.index.astype(str)
    obs.index = [f"{c}__{p}__{r}" for c, p, r in zip(obs.index, obs["perturbation"], obs["role"])]
    obs.index = obs.index.where(~obs.index.duplicated(), obs.index + "__dup")
    assert obs.index.is_unique
    for c in ("perturbation", "role"):
        obs[c] = obs[c].astype("category")
    X = sp.vstack([x for x, _, _, _ in parts]).tocsr().astype(np.float32)
    assert np.diff(X.indptr).max() <= MAX_GENES
    ad.settings.allow_write_nullable_strings = False   # Helical cannot read pandas-3 string arrays
    adata = ad.AnnData(X=X, obs=obs, var=var)
    path = ctx.h5 / f"{name}.h5ad"
    adata.write_h5ad(path, compression="gzip")
    pd.DataFrame(gene_rows).to_csv(ctx.out / f"{name}_genes.csv", index=False)
    print(f"{name}: {adata.n_obs:,} cells, {len(gene_rows)} genes, {path.stat().st_size / 1e6:.0f} MB")
    return {"name": name, "file": str(path.relative_to(ROOT)), "cells": int(adata.n_obs),
            "genes": len(gene_rows), "bytes": path.stat().st_size}


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--shared", action="store_true")
    g.add_argument("--hits", action="store_true")
    ap.add_argument("--context", choices=list(context.CTX), default="fibro")
    args = ap.parse_args()
    c = context.get(args.context)

    blocks, var_atlas = context.load_cells(c)
    gv = scgpt_genes(var_atlas)
    used = gv[gv["used"]]
    var = pd.DataFrame({"ensembl_id": used["ensembl_id"].values, "atlas_symbol": used["symbol"].values},
                       index=pd.Index(used["scgpt_symbol"].values, dtype=object))
    for b in blocks:
        blocks[b] = blocks[b][:, used["atlas_col"].to_numpy()].copy()
        blocks[b].X = sp.csr_matrix(blocks[b].X)
    ctrl = blocks["control"]
    col = {e: j for j, e in enumerate(used["ensembl_id"])}

    s3 = pd.read_csv(c.s3 / c.main_csv, dtype={"ensembl_id": str})
    nulls = pd.read_csv(c.s3 / "null_genes.csv", dtype={"ensembl_id": str})
    hits = s3[s3["passed"] == 1]
    check = pd.concat([hits.assign(set="hit")[["ensembl_id", "symbol", "atlas_position", "set"]],
                       nulls.assign(set="null")[["ensembl_id", "symbol", "atlas_position", "set"]]])
    check = check.merge(gv[["ensembl_id", "scgpt_symbol", "in_scgpt_vocab", "used"]], on="ensembl_id", how="left")
    check.to_csv(c.out / "vocab_check.csv", index=False)
    print("vocabulary check:", check.groupby("set")["used"].agg(["size", "sum"]).to_dict("index"),
          "| not in vocabulary:", check.loc[~check["used"], "symbol"].tolist())

    cap = {b: capped(blocks[b].X) for b in ("reference", "control", "other_type")}
    anchor = (cap["control"][:N_ANCHOR], ctrl.obs.iloc[:N_ANCHOR], "anchor", "")
    if args.shared:
        parts = [(cap[b], blocks[b].obs, b, "") for b in ("reference", "control", "other_type")] + [anchor]
        genes, tag = check[(check["set"] == "null") & check["used"]], "shared"
    else:
        genes = check[(check["set"] == "hit") & check["used"] & ~check["ensembl_id"].isin(nulls["ensembl_id"])]
        parts, tag = [anchor], "hits"
    rows, n = [], sum(x.shape[0] for x, _, _, _ in parts)
    for r in genes.itertuples():
        B, K, o = paired_knockout(ctrl, col[r.ensembl_id], r.atlas_position)
        rows.append({"ensembl_id": r.ensembl_id, "symbol": r.symbol, "scgpt_symbol": r.scgpt_symbol,
                     "n_cells": B.shape[0], "first_row": n})
        parts += [(B, o, r.ensembl_id, "base"), (K, o, r.ensembl_id, "ko")]
        n += 2 * B.shape[0]
    f = write_file(f"{c.prefix}_{tag}", parts, var, rows, c)
    manifest = {"set": tag, "context": c.name, "model": "scgpt", "max_genes": MAX_GENES, "cells_per_gene": CELLS_PER_GENE,
                "n_anchor": N_ANCHOR, "seed": SEED, "var_names": "hgnc_symbol", "n_vars": int(len(var)),
                "file": f, "quote_credits": round(0.4 + 8e-6 * f["cells"], 4)}
    (c.out / f"manifest_{tag}.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()

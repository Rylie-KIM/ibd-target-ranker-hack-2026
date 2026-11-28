"""S3 full screen (PLAN §4 S3), shared set-up step 2: build the knockout files for Helical.

Needs results/s3_geneformer/{cells_sampled,testable_genes,null_genes}.csv from sample_cells.py.

  --shared            s3_shared.h5ad: reference + control + other_type (unedited) + the 150 null
                      knockouts. Run ONCE (Pat). Its embeddings give every block the same
                      healthy/inflamed axis, the same unedited control cells and the same nulls.
  --person <name>     s3_<name>_<k>.h5ad: knockouts of that person's testable genes (minus the
                      null genes, already in the shared file), split into files of <= --max-cells
                      cells. Each file starts with an `anchor` block of 30 unedited control cells
                      so we can check that this job embeds them exactly as the shared job did.

Knockout: copies of the control cells that express the gene (up to 60, chosen with a per-gene
seed, so anyone rebuilding gets the same cells), with that gene's count set to 0 (full knockout;
Geneformer reads gene rank). var_names are Ensembl IDs, symbols in var['symbol'] (PLAN: Helical
otherwise maps outdated symbols to nothing). obs['perturbation'] = 'reference' / 'control' /
'other_type' / 'anchor' / the knocked-out gene's Ensembl ID; obs['source_cell'] = the unedited
control cell a knockout came from.

Writes  results/s3_geneformer/embeddings/screen/<file>.h5ad      (git-ignored)
        results/s3_geneformer/screen/<file>_genes.csv            ensembl_id, symbol, n_cells, first_row
        results/s3_geneformer/screen/manifest_<shared|person>.json

Run from the repo root:
  .venv/bin/python -m src.s3_geneformer.knockout --shared
  .venv/bin/python -m src.s3_geneformer.knockout --person pat
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.common import ATLAS, results_dir

S3 = results_dir("s3_geneformer")
H5 = S3 / "embeddings" / "screen"
OUT = S3 / "screen"
CELLS_PER_GENE = 60
N_ANCHOR = 30
SEED = 20261128


def load_cells():
    cells = pd.read_csv(S3 / "cells_sampled.csv")
    a = ad.read_h5ad(ATLAS, backed="r")
    blocks = {}
    for b in ("reference", "control", "other_type"):
        rows = cells.loc[cells["block"] == b, "atlas_row"].to_numpy()
        x = a[rows].to_memory()
        x.X = sp.csr_matrix(x.X, dtype=np.float32)
        assert list(x.obs_names.astype(str)) == cells.loc[cells["block"] == b, "cell_id"].tolist()
        blocks[b] = x
    var = a.var.copy()
    var["symbol"] = var.index.astype(str)
    var.index = var["gene_ids"].astype(str).values
    assert var.index.is_unique
    return blocks, var


def knockout_block(ctrl, j, atlas_position):
    """Copies of control cells expressing gene column j, with that gene set to 0."""
    col = ctrl.X[:, j].toarray().ravel()
    expr = np.flatnonzero(col > 0)
    rng = np.random.default_rng(SEED + int(atlas_position))
    take = np.sort(rng.choice(expr, min(CELLS_PER_GENE, len(expr)), replace=False))
    X = ctrl.X[take].copy()
    X.data[X.indices == j] = 0
    X.eliminate_zeros()
    return X, ctrl.obs.iloc[take]


def write_file(name, parts, var, gene_rows):
    """parts: list of (X, obs, perturbation label)."""
    obs = pd.concat([o.assign(perturbation=p) for _, o, p in parts])
    obs["source_cell"] = obs.index.astype(str)
    obs.index = [f"{c}__{p}" for c, p in zip(obs.index, obs["perturbation"])]
    assert obs.index.is_unique
    obs["perturbation"] = obs["perturbation"].astype("category")
    adata = ad.AnnData(X=sp.vstack([x for x, _, _ in parts]).tocsr().astype(np.float32), obs=obs, var=var)
    path = H5 / f"{name}.h5ad"
    adata.write_h5ad(path, compression="gzip")
    pd.DataFrame(gene_rows).to_csv(OUT / f"{name}_genes.csv", index=False)
    print(f"{name}: {adata.n_obs:,} cells, {len(gene_rows)} genes, {path.stat().st_size / 1e6:.0f} MB")
    return {"name": name, "file": str(path.relative_to(S3.parents[1])), "cells": int(adata.n_obs),
            "genes": len(gene_rows), "bytes": path.stat().st_size}


def ko_parts(genes, ctrl, var):
    col = {e: j for j, e in enumerate(var.index)}
    for r in genes.itertuples():
        X, o = knockout_block(ctrl, col[r.ensembl_id], r.atlas_position)
        yield r, X, o


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--shared", action="store_true")
    g.add_argument("--person", choices=["pat", "dae", "batuhan"])
    ap.add_argument("--max-cells", type=int, default=45000)
    args = ap.parse_args()
    H5.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    blocks, var = load_cells()
    ctrl = blocks["control"]
    nulls = pd.read_csv(S3 / "null_genes.csv")
    files = []
    if args.shared:
        parts = [(blocks[b].X, blocks[b].obs, b) for b in ("reference", "control", "other_type")]
        rows, n = [], sum(x.shape[0] for x, _, _ in parts)
        for r, X, o in ko_parts(nulls, ctrl, var):
            rows.append({"ensembl_id": r.ensembl_id, "symbol": r.symbol, "n_cells": X.shape[0], "first_row": n})
            parts.append((X, o, r.ensembl_id))
            n += X.shape[0]
        files.append(write_file("s3_shared", parts, var, rows))
        tag = "shared"
    else:
        tg = pd.read_csv(S3 / "testable_genes.csv")
        mine = tg[(tg["owner"] == args.person) & (tg["testable"] == 1)
                  & ~tg["ensembl_id"].isin(nulls["ensembl_id"])]
        anchor = (ctrl.X[:N_ANCHOR], ctrl.obs.iloc[:N_ANCHOR], "anchor")
        k, parts, rows, n = 1, [anchor], [], N_ANCHOR
        for r, X, o in ko_parts(mine, ctrl, var):
            if n + X.shape[0] > args.max_cells:
                files.append(write_file(f"s3_{args.person}_{k}", parts, var, rows))
                k, parts, rows, n = k + 1, [anchor], [], N_ANCHOR
            rows.append({"ensembl_id": r.ensembl_id, "symbol": r.symbol, "n_cells": X.shape[0], "first_row": n})
            parts.append((X, o, r.ensembl_id))
            n += X.shape[0]
        files.append(write_file(f"s3_{args.person}_{k}", parts, var, rows))
        tag = args.person
    manifest = {"set": tag, "cells_per_gene": CELLS_PER_GENE, "n_anchor": N_ANCHOR, "seed": SEED,
                "var_names": "ensembl", "files": files,
                "total_cells": sum(f["cells"] for f in files), "total_bytes": sum(f["bytes"] for f in files)}
    (OUT / f"manifest_{tag}.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps({k: v for k, v in manifest.items() if k != "files"}, indent=2))


if __name__ == "__main__":
    main()

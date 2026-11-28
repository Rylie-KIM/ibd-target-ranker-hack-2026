"""S3 pilot (PLAN §4 S3), step 1: build small Geneformer knockout files for Helical.

  --set abc  the three timing files as run on 28 Nov 18:22 UTC (reproduces them exactly):
    pilot_A  ~1.8k cells  ref + control + 20 genes x 60 cells   (top fibroblast DE genes + OSMR, IL1R1)
    pilot_B  ~1.7k cells  ref + control + 20 genes x 60 cells   (random expressed genes)
    pilot_C  ~9.2k cells  ref + control + 150 genes x 60 cells  (75 top DE + 75 random)
    A and B are the same size and were submitted together to test parallel jobs; C vs A gives the
    time per cell. All three share the same ref/control cells, which checks that jobs agree.

  --set v    the fix test (default), with the three fixes found in the pilot:
    pilot_V  ref + control + other_type + 16 genes x 60 cells
    1. var_names are Ensembl IDs (symbols kept in var['symbol']). Helical otherwise maps symbols
       itself, and the atlas's outdated symbols (WARS, CYR61, WISP1, C16orf72) map to nothing, so
       those genes silently vanished from every cell's input.
    2. Genes outside Geneformer's vocabulary are flagged (in_vocab); the screen must skip them.
       V deliberately includes 5 out-of-vocabulary genes as negative controls: they should not move.
    3. other_type = 300 unedited macrophages, so the identity gate (edited cells stay fibroblasts)
       can be tested.
    Expected if fix 1 works: WARS, CYR61, WISP1, C16orf72 now move; out-of-vocab genes do not.

Blocks (obs['perturbation']):
  reference   healthy fibroblasts, unedited (<= 10 per donor)
  control     inflamed fibroblasts, unedited (<= 10 per donor)
  other_type  macrophages CD163-hi/lo, any condition, unedited (<= 10 per donor; set v only)
  <SYMBOL>    copies of control cells that express the gene, gene set to 0 (full knockout:
              Geneformer reads gene rank, so a partial knockdown may not change its input)

Only count values change. Each cell has a unique obs_name <cell>__<perturbation>, and
obs['source_cell'] names the unedited cell it came from.

Writes  results/s3_geneformer/embeddings/pilot/pilot_<X>.h5ad (git-ignored)
        results/s3_geneformer/pilot/pilot_<X>_genes.csv, manifest_<set>.json

Run from the repo root:  .venv/bin/python -m src.s3_geneformer.pilot_build [--set v|abc]
"""
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.common import ATLAS, DE_FIRST_PASS, results_dir
from src.s3_geneformer.vocab import geneformer_vocab

DE = DE_FIRST_PASS / "de_summary.csv"
OUT = results_dir("s3_geneformer") / "pilot"
H5 = results_dir("s3_geneformer") / "embeddings" / "pilot"
LABEL = "Fibroblasts"
OTHER = ["Macrophages CD163-hi", "Macrophages CD163-lo"]
N_REF, N_CTRL, N_OTHER, PER_DONOR, CELLS_PER_GENE, MIN_DET = 300, 300, 300, 10, 60, 0.10
CONTROLS = ["OSMR", "IL1R1"]
SEED = 20261128
# Set v: the 11 pilot genes that barely moved (outdated symbol or not in vocab) + 5 that moved.
V_GENES = ["WARS", "CYR61", "WISP1", "C16orf72", "HLA-B", "LSM2", "B3GALT4",
           "AC104806.2", "MEF2C-AS1", "TP53TG1", "PVT1",
           "GBP1", "STAT1", "OSMR", "IL1R1", "SOD2"]


def sample_by_donor(obs, idx, n, per_donor, rng):
    """Up to per_donor cells per donor, then n of those at random."""
    picked = []
    for _, grp in pd.Series(idx, index=obs.iloc[idx]["individual_id"].values).groupby(level=0, observed=True):
        v = grp.values
        picked.extend(rng.choice(v, min(per_donor, len(v)), replace=False))
    picked = np.array(picked)
    return np.sort(rng.choice(picked, min(n, len(picked)), replace=False))


def build(name, genes, ref, ctrl, var, other=None, ensembl_index=False):
    """Write one combined file: reference + control (+ other_type) + one knockout block per gene."""
    vocab = geneformer_vocab()
    ctrl_X = ctrl.X.tocsc()
    blocks, obs_parts = [ref.X, ctrl.X], [ref.obs.assign(perturbation="reference"),
                                           ctrl.obs.assign(perturbation="control")]
    if other is not None:
        blocks.append(other.X)
        obs_parts.append(other.obs.assign(perturbation="other_type"))
    rng = np.random.default_rng(SEED + len(genes))
    rows = []
    for sym, j in genes:
        expr = np.flatnonzero(ctrl_X[:, j].toarray().ravel() > 0)
        take = np.sort(rng.choice(expr, min(CELLS_PER_GENE, len(expr)), replace=False))
        X = ctrl.X[take].tolil(copy=True)
        X[:, j] = 0
        X = X.tocsr()
        X.eliminate_zeros()
        blocks.append(X)
        obs_parts.append(ctrl.obs.iloc[take].assign(perturbation=sym))
        ens = var["gene_ids"].iloc[j]
        rows.append({"gene": sym, "ensembl_id": ens, "in_vocab": ens in vocab,
                     "det_control": round(len(expr) / ctrl.n_obs, 3), "n_cells": len(take)})
    obs = pd.concat(obs_parts)
    obs["source_cell"] = obs.index
    obs.index = [f"{c}__{p}" for c, p in zip(obs.index, obs["perturbation"])]
    obs["perturbation"] = obs["perturbation"].astype("category")
    v = var
    if ensembl_index:
        v = var.copy()
        v["symbol"] = v.index
        v.index = v["gene_ids"].astype(str).values
        assert v.index.is_unique, "duplicate Ensembl IDs in atlas var"
    adata = ad.AnnData(X=sp.vstack(blocks).tocsr().astype(np.float32), obs=obs, var=v)
    path = H5 / f"{name}.h5ad"
    adata.write_h5ad(path, compression="gzip")
    pd.DataFrame(rows).to_csv(OUT / f"{name}_genes.csv", index=False)
    return {"name": name, "file": str(path.relative_to(results_dir("s3_geneformer").parents[1])),
            "cells": adata.n_obs, "genes": len(genes), "bytes": path.stat().st_size,
            "var_names": "ensembl" if ensembl_index else "symbol"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", choices=["v", "abc"], default="v")
    which = ap.parse_args().set
    OUT.mkdir(parents=True, exist_ok=True)
    H5.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)

    a = ad.read_h5ad(ATLAS, backed="r")
    obs, var = a.obs, a.var.copy()
    fib = obs["label"].values == LABEL
    ref_i = sample_by_donor(obs, np.flatnonzero(fib & (obs["condition"].values == "Healthy")),
                            N_REF, PER_DONOR, rng)
    ctrl_i = sample_by_donor(obs, np.flatnonzero(fib & (obs["condition"].values == "CD_inflamed")),
                             N_CTRL, PER_DONOR, rng)
    ref, ctrl = a[ref_i].to_memory(), a[ctrl_i].to_memory()
    ref.X, ctrl.X = sp.csr_matrix(ref.X), sp.csr_matrix(ctrl.X)

    col = {e: j for j, e in enumerate(var["gene_ids"].values)}
    if which == "v":
        other_i = sample_by_donor(obs, np.flatnonzero(obs["label"].isin(OTHER).values),
                                  N_OTHER, PER_DONOR, np.random.default_rng(SEED + 1))
        other = a[other_i].to_memory()
        other.X = sp.csr_matrix(other.X)
        sym_j = {s: j for j, s in enumerate(var.index)}
        genes = [(g, sym_j[g]) for g in V_GENES]
        files = [build("pilot_V", genes, ref, ctrl, var, other=other, ensembl_index=True)]
    else:
        # Candidate genes: not excluded in de_summary, detected in >= 10% of control.
        det = np.asarray((ctrl.X > 0).mean(0)).ravel()
        de = pd.read_csv(DE)
        de = de[de["exclude_reason"].isna() & de["ensembl_id"].isin(col)].copy()
        de["j"] = de["ensembl_id"].map(col)
        de = de[det[de["j"].values] >= MIN_DET]
        top = de[de["replicates_fibro"] == True].assign(a=lambda d: d["de_score_fibro"].abs())
        top = top.sort_values("a", ascending=False)
        ctl = [(g, int(de.loc[de.gene == g, "j"].iloc[0])) for g in CONTROLS if (de.gene == g).any()]
        top_genes = ctl + [(g, int(j)) for g, j in zip(top.gene, top.j) if g not in CONTROLS]
        rest = de[~de.gene.isin([g for g, _ in top_genes[:200]])].sample(frac=1, random_state=SEED)
        rand_genes = list(zip(rest.gene, rest.j.astype(int)))
        sets = {"pilot_A": top_genes[:20], "pilot_B": rand_genes[:20],
                "pilot_C": top_genes[20:95] + rand_genes[20:95]}
        files = [build(n, g, ref, ctrl, var) for n, g in sets.items()]
    manifest = {"set": which, "label": LABEL, "n_reference": ref.n_obs, "n_control": ctrl.n_obs,
                "cells_per_gene": CELLS_PER_GENE, "min_detection": MIN_DET, "seed": SEED,
                "files": files}
    (OUT / f"manifest_{which}.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()

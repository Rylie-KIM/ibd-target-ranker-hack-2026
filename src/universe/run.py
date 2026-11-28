"""Stage `universe` (PLAN §4 gene universe U). Owner: Batuhan.

Reads   atlas (data/), results/filters/exclusions.csv (HGNC-based non-coding rule)
Writes  results/universe/universe.csv

U = protein-coding genes (not flagged `non_coding` by the filters stage, which uses HGNC locus
groups) with an Ensembl ID, detected (>= 1 UMI) in >= 5% of cells of at least one of the 57 labels.
Detection is per cell, from the cell matrix (PLAN §3 trap 4).

Run from the repo root:  .venv/bin/python -m src.universe.run
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

from src import common

MIN_DETECT = 0.05
CHUNK = 20_000


def detection_by_label() -> pd.DataFrame:
    a = ad.read_h5ad(common.ATLAS, backed="r")
    labels = a.obs["label"].astype(str).to_numpy()
    cats = np.unique(labels)
    code = pd.Categorical(labels, categories=cats).codes
    nz = np.zeros((len(cats), a.n_vars))
    for s in range(0, a.n_obs, CHUNK):
        X = a.X[s:s + CHUNK]
        X = X if sp.issparse(X) else sp.csr_matrix(X)
        ind = sp.csr_matrix((np.ones(X.shape[0]), (code[s:s + CHUNK], np.arange(X.shape[0]))),
                            shape=(len(cats), X.shape[0]))
        nz += np.asarray((ind @ (X > 0).astype(np.float32)).todense())
    a.file.close()
    n = pd.Series(code).value_counts().reindex(range(len(cats))).to_numpy()[:, None]
    return pd.DataFrame(nz / n, index=cats)


def main() -> None:
    genes = common.atlas_genes()
    det = detection_by_label()
    det.columns = genes["ensembl_id"].values
    ex = pd.read_csv(common.results_dir("filters") / "exclusions.csv", dtype={"ensembl_id": str})
    non_coding = set(ex.loc[ex["rule"].astype(str).str.contains("non_coding"), "ensembl_id"])
    df = pd.DataFrame({"ensembl_id": genes["ensembl_id"].values, "symbol": genes["symbol"].values,
                       "max_detect_frac": det.max(0).values, "best_label": det.idxmax(0).values})
    df["biotype"] = np.where(df["ensembl_id"].isin(non_coding), "non_coding", "protein_coding")
    df = df.drop_duplicates("ensembl_id")
    u = df[(df["biotype"] == "protein_coding") & (df["max_detect_frac"] >= MIN_DETECT)]
    common.write_result(u, "universe")
    print(f"protein-coding: {(df.biotype == 'protein_coding').sum():,}; in U (>= {MIN_DETECT:.0%} of one label): {len(u):,}")


if __name__ == "__main__":
    main()

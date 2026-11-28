"""S2 step 2: markers of each state vs resident macrophages in the same donors (PLAN §4 S2).

The expanding states have only 3-5 healthy donors, so there is no within-state inflamed-vs-healthy
DE. Instead each state is compared with resident macrophages (CD163-hi + CD163-lo) of the same
donors, paired.

Pseudobulk pattern copied from src/s1_de/pseudobulk.py (not imported: stages only import their
own helpers).

Settings:
  * per donor, two samples: summed raw UMI of the state's cells, and of CD163-hi + CD163-lo
    together. Each sample needs >= MIN_CELLS cells; donors of any condition with both are used
  * a state with < MIN_PAIRED_DONORS such donors is skipped (logged)
  * design ~ individual_id + group (group: resident = reference, state); donor-level covariates
    (sex, age, chip, cohort, condition) are absorbed by individual_id. Full rank checked
  * gene filter before fitting: >= GENE_MIN_COUNT counts in >= GENE_MIN_SAMPLES samples
  * PyDESeq2 Wald test, contrast state vs resident; LFC shrunk with apeglm (lfc_shrink)
"""
from __future__ import annotations

import time
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

from src.common import ATLAS, clean_ensembl, ensembl_to_symbol

warnings.filterwarnings("ignore")

RESIDENT = ["Macrophages CD163-hi", "Macrophages CD163-lo"]
MIN_CELLS = 10
MIN_PAIRED_DONORS = 10
GENE_MIN_COUNT, GENE_MIN_SAMPLES = 5, 10
NCPU = 8
REF, ALT = "resident", "state"


def load_cells(labels: list[str]):
    """Cells of `labels` only, in memory: counts (CSR), obs, gene table."""
    a = ad.read_h5ad(ATLAS, backed="r")
    mask = a.obs["label"].astype(str).isin(labels).values
    sub = a[mask].to_memory()
    a.file.close()
    X = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
    ids = clean_ensembl(pd.Series(sub.var["gene_ids"].astype(str).values)).astype(str).values
    genes = pd.DataFrame({"ensembl_id": ids, "symbol": ensembl_to_symbol(ids).values})
    return X, sub.obs.copy(), genes


def _sum_by_donor(X, donors_of_cells: np.ndarray):
    donors, idx = np.unique(donors_of_cells, return_inverse=True)
    G = sp.csr_matrix((np.ones(len(idx)), (idx, np.arange(len(idx)))), shape=(len(donors), len(idx)))
    counts = np.asarray((G @ X).todense()).round().astype(np.int64)
    return pd.Index(donors), counts, np.bincount(idx)


def paired_pseudobulk(X, obs, state_label: str):
    """Counts (2 x donors, genes) and metadata for donors with >= MIN_CELLS of state and resident."""
    lab = obs["label"].astype(str).values
    ind = obs["individual_id"].astype(str).values
    m_s, m_r = lab == state_label, np.isin(lab, RESIDENT)
    d_s, c_s, n_s = _sum_by_donor(X[m_s], ind[m_s])
    d_r, c_r, n_r = _sum_by_donor(X[m_r], ind[m_r])
    ok_s, ok_r = d_s[n_s >= MIN_CELLS], d_r[n_r >= MIN_CELLS]
    both = ok_s.intersection(ok_r).sort_values()
    i_s, i_r = d_s.get_indexer(both), d_r.get_indexer(both)
    counts = np.vstack([c_s[i_s], c_r[i_r]])
    donor_meta = (obs[["individual_id", "condition", "cohort", "chip_version"]].astype(str)
                  .drop_duplicates("individual_id").set_index("individual_id").loc[both])
    meta = pd.DataFrame({
        "individual_id": np.concatenate([both, both]),
        "group": [ALT] * len(both) + [REF] * len(both),
        "n_cells": np.concatenate([n_s[i_s], n_r[i_r]]),
    })
    meta = meta.join(donor_meta, on="individual_id")
    meta.index = [f"{d}__{g}" for d, g in zip(meta["individual_id"], meta["group"])]
    return counts, meta


LINEAGE_PANEL = ["CD14", "FCN1", "CSF1R", "CD68", "C1QA", "CSF3R", "FCGR3B", "CXCR2"]


def lineage_detection(X, obs, genes, labels: list[str]) -> pd.DataFrame:
    """Share of cells with >= 1 UMI of each panel gene, per label (monocyte/macrophage vs neutrophil)."""
    lab = obs["label"].astype(str).values
    sym = genes["symbol"].values
    cols = [int(np.flatnonzero(sym == g)[0]) for g in LINEAGE_PANEL if (sym == g).any()]
    rows = []
    for l in labels:
        m = lab == l
        det = np.asarray((X[m][:, cols] > 0).mean(0)).ravel()
        rows.append({"label": l, "n_cells": int(m.sum()), **{sym[c]: round(float(d), 2) for c, d in zip(cols, det)}})
    return pd.DataFrame(rows)


def design_is_full_rank(meta: pd.DataFrame) -> tuple[bool, int, int]:
    X = pd.get_dummies(meta[["individual_id", "group"]], drop_first=True).astype(float)
    X.insert(0, "intercept", 1.0)
    r = int(np.linalg.matrix_rank(X.values))
    return r == X.shape[1], r, X.shape[1]


def run_state(X, obs, genes, state_label: str):
    """Paired DE of one state vs resident. Returns (results or None, info dict)."""
    t0 = time.time()
    counts, meta = paired_pseudobulk(X, obs, state_label)
    n_d = len(meta) // 2
    donors = meta[meta["group"] == ALT]
    info = {"state": state_label, "paired_donors": n_d,
            **{f"donors_{c}": int((donors["condition"] == c).sum())
               for c in ["Healthy", "CD_uninflamed", "CD_inflamed"]},
            "donors_chip_b": int((donors["chip_version"] == "chip-b").sum())}
    if n_d < MIN_PAIRED_DONORS:
        return None, {**info, "status": f"skipped: {n_d} < {MIN_PAIRED_DONORS} paired donors"}
    full, r, p = design_is_full_rank(meta)
    info.update({"design": "~ individual_id + group", "design_rank": r, "design_cols": p})
    if not full:
        return None, {**info, "status": f"skipped: design rank {r} < {p} columns"}
    gene_ok = (counts >= GENE_MIN_COUNT).sum(0) >= GENE_MIN_SAMPLES
    cdf = pd.DataFrame(counts[:, gene_ok], index=meta.index, columns=genes["ensembl_id"].values[gene_ok])
    m = meta.copy()
    m["individual_id"] = pd.Categorical(m["individual_id"])
    m["group"] = pd.Categorical(m["group"], categories=[REF, ALT])
    dds = DeseqDataSet(counts=cdf, metadata=m, design="~ individual_id + group", refit_cooks=True,
                       inference=DefaultInference(n_cpus=NCPU), quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["group", ALT, REF], inference=DefaultInference(n_cpus=NCPU), quiet=True)
    st.summary()
    res = st.results_df.copy()
    st.lfc_shrink()
    res["lfc_shrunk"] = st.results_df["log2FoldChange"]
    res.index.name = "ensembl_id"
    res.insert(0, "symbol", genes.set_index("ensembl_id").loc[res.index, "symbol"].values)
    up = (res["lfc_shrunk"] > 0) & (res["padj"] < 0.05)
    info.update({"status": "ok", "genes_tested": int(gene_ok.sum()),
                 "padj_lt_0.05": int((res["padj"] < 0.05).sum()), "up_markers": int(up.sum()),
                 # far from 0 = the median gene is not 'unchanged' (composition / complexity gap)
                 "median_lfc_shrunk": round(float(res["lfc_shrunk"].median()), 2),
                 "seconds": round(time.time() - t0)})
    return res, info

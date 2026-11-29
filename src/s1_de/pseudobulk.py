"""S1 Submission 2 rerun (PLAN §4 S1) and the four DE features of the learned model (PLAN §6.3).

One sample = all cells of one focus label from one donor (summed raw UMI counts). Donors, not
cells, are the unit of replication.

Settings (PLAN §4 S1, Sub 2):
  * a donor x label sample needs >= 10 cells; a label needs >= 10 donors in each arm
  * design  ~ n_genes_mean + sex + age_binned_10 + chip_version + condition
    (n_genes_mean = mean genes detected per cell in that sample, z-scored; a term is dropped
    only if it would leave the design rank-deficient or has one level in that run)
  * contrast CD_inflamed vs Healthy; LFC shrunk with apeglm (pydeseq2 lfc_shrink)
  * runs: all donors (shrunk LFC, used for the features), Discovery and Replication separately
    (MLE LFC, used for the replication / direction checks)
  * gene filter before fitting: >= 5 counts in >= 10 donors of that label. Genes that fail it
    are "not tested": LFC 0 and -log10 padj 0 in the feature table.

Writes results/s1_de/pseudobulk/:
  de_<subtype>_<cohort>.csv   per run: baseMean, log2FoldChange (MLE), lfcSE, stat, pvalue,
                              padj, lfc_shrunk (all-donor runs only), n_infl, n_healthy
  runs.csv                    one row per run: donors per arm, design used, genes tested
  de_features.csv             one row per atlas gene (33,538):
     de_lfc_fibro, de_p_fibro          fibroblasts: shrunk log2FC, -log10 padj capped at 10
     de_lfc_myeloid, de_p_myeloid      the myeloid subtype with the strongest change, where
                                       strength = |shrunk LFC| x min(10, -log10 padj) (the S1
                                       score); ties (e.g. all 0) go to the largest |LFC|
     de_myeloid_subtype                which subtype that was
     expr_max, expr_max_subtype        log(1 + CPM) in the focus subtype where the gene is highest,
                                       and which subtype that was (see "expr_max" below)
     de_tested_<subtype>, replicates_<subtype>, direction_agrees_<subtype>

expr_max (PLAN §6.3, built from the all-donor DE runs): per subtype, CPM = baseMean / sum of baseMean
over that run's tested genes x 1e6. baseMean (DESeq2 mean normalised count) scales with how many cells
a pseudobulk sample has, so the raw values are not comparable across subtypes; dividing by the run's
total makes them so. expr_max = log(1 + the highest CPM over the subtypes that ran). Genes not tested
in any subtype (below the >= 5 counts in >= 10 donors filter, i.e. barely expressed) and ambient genes
get 0. Subtypes skipped for too few donors (CXCL9/10+ macrophages, both monocyte states) are not in it.
The value is already log-transformed: do not log it again in the model pipeline.

Ambient rule (28 Nov, Seoyeon's review): the 66 genes flagged `ambient` in results/de/de_summary.csv
are >= 20x higher in another lineage than in the focus cells, so their DE inside these focus labels is
contamination (e.g. IGKC from plasma cells reached -log10 padj 10 in ITGA4+ macrophages). In the
feature table they are treated as not tested in every focus label: LFC 0, p 0, de_tested 0,
replicates 0, direction_agrees blank; column `ambient` = 1. The per-run DE tables are left unchanged.

Run from the repo root:  .venv/bin/python -m src.s1_de.pseudobulk
Rebuild only the feature table from the saved per-run tables (no PyDESeq2 needed):
                         .venv/bin/python -m src.s1_de.pseudobulk --features-only
"""
from __future__ import annotations

import time
import sys
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
try:  # only the full rerun needs PyDESeq2; --features-only does not
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats
except ImportError:  # pragma: no cover
    DeseqDataSet = DefaultInference = DeseqStats = None

from src.common import ATLAS, DE_FIRST_PASS, atlas_genes, ensembl_to_symbol, results_dir

warnings.filterwarnings("ignore")

OUT = results_dir("s1_de") / "pseudobulk"
MIN_CELLS = 10
MIN_DONORS = 10
GENE_MIN_COUNT, GENE_MIN_DONORS = 5, 10
P_CAP = 10.0
NCPU = 10
NUM, DEN = "CD_inflamed", "Healthy"

SUBTYPES = {
    "fibro": "Fibroblasts",
    "macro_CD163lo": "Macrophages CD163-lo",
    "macro_CD163hi": "Macrophages CD163-hi",
    "macro_ITGA4": "Macrophages ITGA4+",
    "macro_CXCL9": "Macrophages CCL3/4+ CXCL9/10+",
    "mono_S100A8": "Monocytes S100A8/9+",
    "mono_SOD2": "Monocytes SOD2+",
}
MYELOID = [s for s in SUBTYPES if s != "fibro"]
COVARS = ["n_genes_mean", "sex", "age_binned_10", "chip_version"]


def load_focus():
    """Focus cells only, in memory: counts (CSR), obs, gene table."""
    a = ad.read_h5ad(ATLAS, backed="r")
    mask = a.obs["label"].astype(str).isin(SUBTYPES.values()).values
    sub = a[mask].to_memory()
    X = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
    ids = sub.var["gene_ids"].values
    genes = pd.DataFrame({"ensembl_id": ids, "symbol": ensembl_to_symbol(ids).values})
    return X, sub.obs.copy(), genes


def pseudobulk(X, obs, label):
    m = (obs["label"].astype(str) == label).values
    o = obs.loc[m, ["individual_id", "condition", "sex", "age_binned_10", "chip_version", "cohort"]].astype(str)
    Xm = X[m]
    n_genes_cell = np.diff(Xm.indptr)  # genes detected per cell (nonzero entries per row)
    donors, idx = np.unique(o["individual_id"].values, return_inverse=True)
    G = sp.csr_matrix((np.ones(len(idx)), (idx, np.arange(len(idx)))), shape=(len(donors), len(idx)))
    counts = np.asarray((G @ Xm).todense()).round().astype(np.int64)
    meta = o.drop_duplicates("individual_id").set_index("individual_id").loc[donors]
    meta["n_cells"] = np.bincount(idx)
    meta["n_genes_mean"] = np.bincount(idx, weights=n_genes_cell) / meta["n_cells"]
    keep = (meta["n_cells"] >= MIN_CELLS).values
    return counts[keep], meta[keep]


def build_design(meta):
    """Formula from COVARS + condition, dropping terms with one level or that break full rank."""
    m = meta.copy()
    m["n_genes_mean"] = (m["n_genes_mean"] - m["n_genes_mean"].mean()) / m["n_genes_mean"].std()
    terms, dropped = [], []
    for t in COVARS:
        if t != "n_genes_mean" and m[t].nunique() < 2:
            dropped.append(f"{t}(1 level)"); continue
        trial = terms + [t, "condition"]
        X = pd.get_dummies(m[[c for c in trial if c != "n_genes_mean"]], drop_first=True).astype(float)
        if "n_genes_mean" in trial:
            X["n_genes_mean"] = m["n_genes_mean"]
        X.insert(0, "intercept", 1.0)
        if np.linalg.matrix_rank(X.values) < X.shape[1]:
            dropped.append(f"{t}(rank)"); continue
        terms.append(t)
    return m, "~ " + " + ".join(terms + ["condition"]), dropped


def run_one(counts, meta, genes, cohort, shrink):
    sel = meta["condition"].isin([NUM, DEN]).to_numpy(copy=True)
    if cohort != "all":
        sel = sel & (meta["cohort"] == cohort).to_numpy()
    c, m = counts[sel], meta[sel]
    n_num, n_den = int((m["condition"] == NUM).sum()), int((m["condition"] == DEN).sum())
    info = {"cohort": cohort, "n_infl": n_num, "n_healthy": n_den}
    if min(n_num, n_den) < MIN_DONORS:
        return None, {**info, "status": f"skipped: < {MIN_DONORS} donors in an arm"}
    gene_ok = (c >= GENE_MIN_COUNT).sum(0) >= GENE_MIN_DONORS
    cdf = pd.DataFrame(c[:, gene_ok], index=m.index, columns=genes["ensembl_id"].values[gene_ok])
    m, design, dropped = build_design(m)
    m["condition"] = pd.Categorical(m["condition"], categories=[DEN, NUM])
    dds = DeseqDataSet(counts=cdf, metadata=m, design=design, refit_cooks=True,
                       inference=DefaultInference(n_cpus=NCPU), quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", NUM, DEN], inference=DefaultInference(n_cpus=NCPU), quiet=True)
    st.summary()
    res = st.results_df.copy()
    if shrink:
        st.lfc_shrink()
        res["lfc_shrunk"] = st.results_df["log2FoldChange"]
    res["n_infl"], res["n_healthy"] = n_num, n_den
    res.index.name = "ensembl_id"
    return res, {**info, "status": "ok", "design": design, "dropped": ";".join(dropped),
                 "genes_tested": int(gene_ok.sum()), "padj_lt_0.05": int((res["padj"] < 0.05).sum())}


def ambient_ids() -> set[str]:
    """Ensembl IDs flagged `ambient` by the first-pass DE: contamination when measured in focus cells."""
    de = pd.read_csv(DE_FIRST_PASS / "de_summary.csv", usecols=["ensembl_id", "exclude_reason"], dtype=str)
    return set(de.loc[de["exclude_reason"].fillna("").str.contains("ambient"), "ensembl_id"].dropna())


def features(results, genes):
    """One row per atlas gene: the four §6.3 DE features plus flags. Ambient genes count as untested."""
    f = genes.set_index("ensembl_id")
    amb = f.index.isin(ambient_ids())
    f["ambient"] = amb.astype(int)
    per = {}
    for st in SUBTYPES:
        r = results.get((st, "all"))
        if r is None:
            continue
        lfc = r["lfc_shrunk"].reindex(f.index)
        p = (-np.log10(r["padj"].clip(lower=1e-300))).clip(upper=P_CAP).reindex(f.index)
        tested = lfc.notna() & ~amb
        per[st] = pd.DataFrame({"lfc": lfc.fillna(0.0).where(~amb, 0.0), "p": p.fillna(0.0).where(~amb, 0.0)})
        per[st]["score"] = per[st]["lfc"].abs() * per[st]["p"]
        cpm = r["baseMean"] / r["baseMean"].sum() * 1e6
        per[st]["cpm"] = cpm.reindex(f.index).fillna(0.0).where(~amb, 0.0)
        f[f"de_tested_{st}"] = tested.astype(int)
        d, rr = results.get((st, "Discovery")), results.get((st, "Replication"))
        if d is not None and rr is not None:
            j = d[["log2FoldChange", "padj"]].join(rr[["log2FoldChange", "padj"]], lsuffix="_d", rsuffix="_r")
            same = np.sign(j["log2FoldChange_d"]) == np.sign(j["log2FoldChange_r"])
            f[f"replicates_{st}"] = ((j["padj_d"] < 0.05) & (j["padj_r"] < 0.05) & same).reindex(f.index).fillna(False).astype(int)
            f[f"direction_agrees_{st}"] = same.reindex(f.index).astype("Int64")
            f.loc[amb, f"replicates_{st}"] = 0
            f.loc[amb, f"direction_agrees_{st}"] = pd.NA

    f["de_lfc_fibro"] = per["fibro"]["lfc"] if "fibro" in per else 0.0
    f["de_p_fibro"] = per["fibro"]["p"] if "fibro" in per else 0.0
    mye = [s for s in MYELOID if s in per]
    score = pd.concat({s: per[s]["score"] for s in mye}, axis=1)
    abslfc = pd.concat({s: per[s]["lfc"].abs() for s in mye}, axis=1)
    # strongest = highest S1 score; |LFC| breaks ties (incl. all-zero scores)
    best = (score + 1e-9 * abslfc / (abslfc.max().max() + 1)).idxmax(axis=1)
    lfc_m = pd.concat({s: per[s]["lfc"] for s in mye}, axis=1)
    p_m = pd.concat({s: per[s]["p"] for s in mye}, axis=1)
    col = best.map({s: i for i, s in enumerate(mye)}).values
    rows = np.arange(len(f))
    f["de_lfc_myeloid"] = lfc_m.values[rows, col]
    f["de_p_myeloid"] = p_m.values[rows, col]
    f["de_myeloid_subtype"] = best.where(f[[f"de_tested_{s}" for s in mye]].sum(1) > 0, "")
    cpm = pd.concat({s: per[s]["cpm"] for s in per}, axis=1)
    top = cpm.max(axis=1)
    f["expr_max"] = np.log1p(top)
    f["expr_max_subtype"] = cpm.idxmax(axis=1).where(top > 0, "")
    lead = ["symbol", "de_lfc_fibro", "de_p_fibro", "de_lfc_myeloid", "de_p_myeloid", "de_myeloid_subtype",
            "expr_max", "expr_max_subtype"]
    return f[lead + [c for c in f.columns if c not in lead]].reset_index()


def load_saved_results() -> dict:
    """Per-run tables written by a previous full run (index = ensembl_id)."""
    out = {}
    for st in SUBTYPES:
        for cohort in ["all", "Discovery", "Replication"]:
            f = OUT / f"de_{st}_{cohort}.csv"
            if f.exists():
                out[(st, cohort)] = pd.read_csv(f, index_col=0)
    return out


def main() -> None:
    if "--features-only" in sys.argv:
        genes = atlas_genes()[["ensembl_id", "symbol"]]
        feat = features(load_saved_results(), genes)
        feat.to_csv(OUT / "de_features.csv", index=False)
        print(f"wrote {OUT/'de_features.csv'}: {len(feat)} genes, {int(feat['ambient'].sum())} ambient (from saved runs)")
        return
    if DeseqDataSet is None:
        raise SystemExit("PyDESeq2 is not installed: install it, or use --features-only")
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    X, obs, genes = load_focus()
    print(f"loaded {X.shape[0]} focus cells x {X.shape[1]} genes in {time.time()-t0:.0f}s", flush=True)
    results, runs = {}, []
    for st, label in SUBTYPES.items():
        counts, meta = pseudobulk(X, obs, label)
        for cohort in ["all", "Discovery", "Replication"]:
            f = OUT / f"de_{st}_{cohort}.csv"
            t = time.time()
            res, info = run_one(counts, meta, genes, cohort, shrink=(cohort == "all"))
            runs.append({"subtype": st, **info})
            print(f"[{st} {cohort}] {info} ({time.time()-t:.0f}s)", flush=True)
            if res is not None:
                res.to_csv(f)
                results[(st, cohort)] = res
            if cohort == "all" and res is None:
                break  # no point in per-cohort runs either
    pd.DataFrame(runs).to_csv(OUT / "runs.csv", index=False)
    feat = features(results, genes)
    feat.to_csv(OUT / "de_features.csv", index=False)
    print(f"wrote {OUT/'de_features.csv'}: {len(feat)} genes; total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()

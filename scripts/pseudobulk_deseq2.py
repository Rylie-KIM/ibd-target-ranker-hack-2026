"""Donor-level (pseudobulk) differential expression with PyDESeq2 for the focus cell types.

One sample = all cells of one cell *subtype* from one donor (summed raw counts). Donors, not cells,
are the unit of replication. Macrophages and monocytes are analysed per subtype, so a shift in the
subtype mix between conditions cannot show up as a gene change; group scores average the subtypes.

Contrasts: CDinfl vs Healthy (primary), CDinfl vs CDuninfl, CDuninfl vs Healthy.
"all" uses every donor (design ~ sex + cohort + condition); Discovery / Replication run separately
(design ~ sex + condition) for the replication check.

Gene filters (flagged, never silently dropped):
  junk:    immunoglobulin, haemoglobin, mitochondrial, ribosomal genes
  ambient: gene >= 20x more expressed (CPM) in another lineage than in the focus cells
           -> probably free-floating RNA from those cells, not the focus cells' own

Outputs in data/de/:
  de_<subtype>_<contrast>_<cohort>.csv   full PyDESeq2 results
  de_summary.csv                         one row per gene, shared-table columns
"""
import pathlib, re, warnings
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

warnings.filterwarnings("ignore")
ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "de"; OUT.mkdir(parents=True, exist_ok=True)
MIN_CELLS = 20      # minimum cells for a donor x subtype pseudobulk sample
NCPU = 8
AMBIENT_RATIO = 0.05

# subtype -> (group, labels, lineage category)
SUBTYPES = {
    "fibro":          ("fibro", ["Fibroblasts"], "Mesenchymal"),
    "macro_CD163lo":  ("macro", ["Macrophages CD163-lo"], "Myeloid"),
    "macro_CD163hi":  ("macro", ["Macrophages CD163-hi"], "Myeloid"),
    "macro_ITGA4":    ("macro", ["Macrophages ITGA4+"], "Myeloid"),
    "macro_CXCL9":    ("macro", ["Macrophages CCL3/4+ CXCL9/10+"], "Myeloid"),
    "mono_S100A8":    ("mono",  ["Monocytes S100A8/9+"], "Myeloid"),
    "mono_SOD2":      ("mono",  ["Monocytes SOD2+"], "Myeloid"),
}
COND = {"Healthy": "Healthy", "CD_uninflamed": "CDuninfl", "CD_inflamed": "CDinfl"}
CONTRASTS = {"infl_vs_healthy": ("CDinfl", "Healthy", ["all", "Discovery", "Replication"]),
             "infl_vs_uninfl": ("CDinfl", "CDuninfl", ["all", "Discovery", "Replication"]),
             "uninfl_vs_healthy": ("CDuninfl", "Healthy", ["all"])}
JUNK = re.compile(r"^(IG[HKL][VDJC]|IGH[AGMDE]|IGLL|JCHAIN$|MT-|RP[LS]\d|RPLP|MRP[LS]\d|"
                  r"HB(A1|A2|B|D|G1|G2|E1|M|Q1|Z)$)")


def lineage_cpm(path):
    """CPM per gene for every lineage category and every focus subtype, from all 300k cells."""
    a = ad.read_h5ad(path)
    X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
    out = {}
    def cpm(mask):
        s = np.asarray(X[mask].sum(0)).ravel()
        return s / s.sum() * 1e6
    for cat in a.obs["category"].unique():
        out[f"cat:{cat}"] = cpm((a.obs["category"] == cat).values)
    for st, (_, labels, _) in SUBTYPES.items():
        out[st] = cpm(a.obs["label"].isin(labels).values)
    return a.obs.copy(), a.var.copy(), X, pd.DataFrame(out, index=a.var_names)


def pseudobulk(obs, X, var_names, labels):
    m = obs["label"].isin(labels).values
    o = obs.loc[m, ["individual_id", "condition", "sex", "cohort"]].astype(str)
    Xm = X[m]
    uniq, idx = np.unique(o["individual_id"].values, return_inverse=True)
    G = sp.csr_matrix((np.ones(len(idx)), (idx, np.arange(len(idx)))), shape=(len(uniq), len(idx)))
    counts = np.asarray((G @ Xm).todense()).round().astype(np.int64)
    meta = o.drop_duplicates("individual_id").set_index("individual_id").loc[uniq]
    meta["n_cells"] = np.bincount(idx)
    meta["condition"] = meta["condition"].map(COND)
    keep = meta["n_cells"].values >= MIN_CELLS
    return pd.DataFrame(counts[keep], index=uniq[keep], columns=var_names), meta[keep]


def run(counts, meta, num, den, cohort):
    sel = meta["condition"].isin([num, den])
    if cohort != "all":
        sel &= meta["cohort"] == cohort
    c, m = counts[sel], meta[sel].copy()
    n_num, n_den = (m["condition"] == num).sum(), (m["condition"] == den).sum()
    if n_num < 3 or n_den < 3:
        return None
    c = c.loc[:, (c >= 10).sum(0) >= min(n_num, n_den)]
    factors = ["sex", "cohort", "condition"] if cohort == "all" else ["sex", "condition"]
    if m["sex"].nunique() < 2:
        factors.remove("sex")
    dds = DeseqDataSet(counts=c, metadata=m, design_factors=factors,
                       ref_level=["condition", den], n_cpus=NCPU, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", num, den], quiet=True)
    st.summary()
    res = st.results_df
    res["n_num"], res["n_den"] = n_num, n_den
    return res


def replicates(d, r):
    j = d[["log2FoldChange", "padj"]].join(r[["log2FoldChange", "padj"]], lsuffix="_d", rsuffix="_r", how="inner")
    return (j["padj_d"] < 0.05) & (j["padj_r"] < 0.05) & (np.sign(j["log2FoldChange_d"]) == np.sign(j["log2FoldChange_r"]))


if __name__ == "__main__":
    print("loading atlas and computing lineage CPM...", flush=True)
    obs, var, X, cpm = lineage_cpm(ROOT / "data" / "IBDverse_TI_atlas_300k_cells.h5ad")
    cpm.to_csv(OUT / "lineage_cpm.csv")
    cat_cols = [c for c in cpm if c.startswith("cat:")]

    summary = pd.DataFrame(index=var.index)
    summary["ensembl_id"] = var["gene_ids"]
    summary["junk_gene"] = [bool(JUNK.match(g)) for g in var.index]
    per_sub = {}  # subtype -> {(contrast, cohort): res}

    for st, (group, labels, lineage) in SUBTYPES.items():
        counts, meta = pseudobulk(obs, X, var.index, labels)
        print(f"\n[{st}] donors per condition:", meta["condition"].value_counts().to_dict(), flush=True)
        res_st = {}
        for contrast, (num, den, cohorts) in CONTRASTS.items():
            for cohort in cohorts:
                f = OUT / f"de_{st}_{contrast}_{cohort}.csv"
                if f.exists():   # reuse finished results; delete results/de/ to force a full rerun
                    res = pd.read_csv(f, index_col=0)
                else:
                    try:
                        res = run(counts, meta, num, den, cohort)
                    except Exception as e:  # e.g. singular design with very few donors
                        print(f"  skip {contrast}/{cohort}: model failed ({type(e).__name__})"); continue
                if res is None:
                    print(f"  skip {contrast}/{cohort}: <3 donors in a condition"); continue
                res.to_csv(OUT / f"de_{st}_{contrast}_{cohort}.csv")
                res_st[(contrast, cohort)] = res
                print(f"  {contrast:18s} {cohort:11s} n={res['n_num'].iloc[0]}v{res['n_den'].iloc[0]}  "
                      f"tested={len(res)}  padj<0.05: {(res['padj'] < 0.05).sum()}", flush=True)
        per_sub[st] = res_st
        # ambient flag: focus subtype CPM tiny compared with another lineage
        other = [c for c in cat_cols if c != f"cat:{lineage}"]
        summary[f"ambient_{st}"] = cpm[st] < AMBIENT_RATIO * cpm[other].max(axis=1)
        p = res_st.get(("infl_vs_healthy", "all"))
        if p is not None:
            summary[f"de_lfc_{st}"] = p["log2FoldChange"]
            summary[f"de_padj_{st}"] = p["padj"]
            summary[f"de_score_{st}"] = p["stat"]
        if ("infl_vs_healthy", "Discovery") in res_st and ("infl_vs_healthy", "Replication") in res_st:
            ok = replicates(res_st[("infl_vs_healthy", "Discovery")], res_st[("infl_vs_healthy", "Replication")])
            summary[f"replicates_{st}"] = ok.reindex(summary.index).fillna(False).astype(bool)
        u = res_st.get(("infl_vs_uninfl", "all"))
        if u is not None:
            summary[f"de_lfc_infl_vs_uninfl_{st}"] = u["log2FoldChange"]
            summary[f"de_padj_infl_vs_uninfl_{st}"] = u["padj"]

    # group-level columns (shared table): mean of subtype Wald stats, replication in any subtype
    for group in ["fibro", "macro", "mono"]:
        subs = [s for s, v in SUBTYPES.items() if v[0] == group]
        sc = [f"de_score_{s}" for s in subs if f"de_score_{s}" in summary]
        rc = [f"replicates_{s}" for s in subs if f"replicates_{s}" in summary]
        ac = [f"ambient_{s}" for s in subs]
        if sc:
            summary[f"de_score_{group}"] = summary[sc].mean(axis=1, skipna=True)
            summary[f"n_subtypes_tested_{group}"] = summary[sc].notna().sum(axis=1)
        summary[f"replicates_{group}"] = summary[rc].any(axis=1) if rc else False
        summary[f"n_subtypes_replicating_{group}"] = summary[rc].sum(axis=1) if rc else 0
        summary[f"ambient_{group}"] = summary[ac].all(axis=1)

    group_scores = [f"de_score_{g}" for g in ["fibro", "macro", "mono"] if f"de_score_{g}" in summary]
    summary = summary.dropna(subset=group_scores, how="all")
    reasons = []
    for g, row in summary.iterrows():
        r = []
        if row["junk_gene"]:
            r.append("junk_gene")
        amb = [grp for grp in ["fibro", "macro", "mono"]
               if row.get(f"ambient_{grp}") and pd.notna(row.get(f"de_score_{grp}"))]
        tested = [grp for grp in ["fibro", "macro", "mono"] if pd.notna(row.get(f"de_score_{grp}"))]
        if tested and set(tested) <= set(amb):
            r.append("ambient_in_all_tested_groups")
        reasons.append(";".join(r))
    summary["exclude_reason"] = reasons
    clean = summary["exclude_reason"] == ""
    summary["de_maxabs_score"] = summary[group_scores].abs().max(axis=1).where(clean)
    summary.index.name = "gene"
    summary.sort_values("de_maxabs_score", ascending=False).to_csv(OUT / "de_summary.csv")
    print(f"\nwrote {OUT/'de_summary.csv'}: {len(summary)} genes, {(~clean).sum()} flagged for exclusion")

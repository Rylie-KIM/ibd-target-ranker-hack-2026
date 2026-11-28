"""Stage `ranking` (PLAN §6). Owner: Batuhan.

Reads   every stage's main file via common.read_result(); results/labels/ibd_target_labels.csv;
        results/de/de_summary.csv (S1 Submission 1 fallback while results/s1_de/s1_de.csv is missing)
Writes  results/ranking/gene_table.csv, results/submissions/submission_<n>.csv

Evidence ranking (§6.1): per source k, s_k = percentile over U (network z not used yet); k supports g
if s_k >= 0.95; primary key n(g) = number of supporting sources (demoted genes lose one); tie-break
RRF = sum_k 1/(60 + rank_k); then Ensembl ID. Missing sources are skipped, never an error.
Final list L (§6.2): clinical block (S6 positives, not removed by filters, by clin_score, n, RRF; cap 40)
then the evidence block. S3 refinement and the diversity cap are not applied yet.

Run from the repo root:  .venv/bin/python -m src.ranking.run [submission number, default 1]
"""
import sys
import numpy as np
import pandas as pd

from src import common

SOURCES = ["s1_de", "s2_states", "s3_geneformer", "s4_signalling", "s5_genetics"]
SUPPORT = 0.95
RRF_K = 60
CLIN_CAP = 40
S1_SUBTYPES = ["fibro", "macro_CD163lo", "macro_CD163hi", "macro_ITGA4", "mono_S100A8"]


def s1_fallback() -> pd.DataFrame:
    """PLAN §4 S1, Submission 1: largest |Wald| over focus subtypes, x0.5 if cohorts disagree."""
    d = pd.read_csv(common.DE_FIRST_PASS / "de_summary.csv")
    d = d[d["exclude_reason"].isna() & d["ensembl_id"].notna()].set_index("gene")
    sc = d[[f"de_score_{s}" for s in S1_SUBTYPES]]
    # Rows where every subtype score is NA (528 genes) make idxmax raise under pandas >= 3; they get no
    # best subtype (NaN) and no score, and are dropped below, as pandas 2 did.
    best = (sc.abs().dropna(how="all").idxmax(axis=1).reindex(sc.index)
            .str.replace("de_score_", "", regex=False))
    score = sc.abs().max(axis=1)
    agree = pd.Series(True, index=d.index)
    for s in S1_SUBTYPES:
        f = [common.DE_FIRST_PASS / f"de_{s}_infl_vs_healthy_{c}.csv" for c in ("Discovery", "Replication")]
        if not all(p.exists() for p in f):
            continue
        disc, rep = (pd.read_csv(p, index_col=0)["log2FoldChange"] for p in f)
        dis = (np.sign(disc) * np.sign(rep.reindex(disc.index))) < 0
        idx = best.index[(best == s) & best.index.isin(dis.index[dis])]
        agree[idx] = False
    score = score.where(agree, score * 0.5)
    signed = pd.Series([sc.at[g, f"de_score_{b}"] if isinstance(b, str) else np.nan for g, b in best.items()],
                       index=best.index)
    out = pd.DataFrame({"ensembl_id": d["ensembl_id"], "symbol": d.index, "score": score,
                        "direction": np.where(signed > 0, "up", np.where(signed < 0, "down", "none")),
                        "context": best, "seed": 0}).dropna(subset=["score"])
    return out


def evidence_table(sources=None) -> pd.DataFrame:
    u = common.load_universe()
    ex = common.read_result("filters")
    removed = set(ex.loc[ex.action == "remove", "ensembl_id"]) if ex is not None else set()
    demoted = set(ex.loc[ex.action == "demote", "ensembl_id"]) if ex is not None else set()
    t = u[["ensembl_id", "symbol"]].set_index("ensembl_id")
    used = []
    for k in (sources or SOURCES):
        df = common.read_result(k)
        if df is None and k == "s1_de":
            df = s1_fallback()
        if df is None or (k == "s3_geneformer" and "score" not in df.columns):
            continue
        s = df.drop_duplicates("ensembl_id").set_index("ensembl_id")["score"]
        t[f"s_{k}"] = common.percentile_over_universe(s, t.index)
        used.append(k)
    s_cols = [f"s_{k}" for k in used]
    t["n_support"] = (t[s_cols] >= SUPPORT).sum(axis=1)
    t["demoted"] = t.index.isin(demoted)
    t.loc[t["demoted"], "n_support"] = (t.loc[t["demoted"], "n_support"] - 1).clip(lower=0)
    ranks = t[s_cols].rank(ascending=False, method="min")
    t["rrf"] = (1.0 / (RRF_K + ranks)).sum(axis=1)
    t = t[~t.index.isin(removed)].reset_index()
    t = t.sort_values(["n_support", "rrf", "ensembl_id"], ascending=[False, False, True]).reset_index(drop=True)
    t["evidence_rank"] = np.arange(1, len(t) + 1)
    t.attrs["sources"] = used
    return t


def build_list(t: pd.DataFrame) -> pd.DataFrame:
    lab = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    lab = lab[lab["label_positive"] == True].copy()
    lab["ensembl_id"] = common.symbol_to_ensembl(lab["symbol"]).values
    ex = common.read_result("filters")
    removed = set(ex.loc[ex.action == "remove", "ensembl_id"]) if ex is not None else set()
    lab = lab[lab["ensembl_id"].notna() & ~lab["ensembl_id"].isin(removed)]
    clin = lab[["ensembl_id", "symbol", "clin_score", "mechanism_group"]].merge(
        t[["ensembl_id", "n_support", "rrf"]], on="ensembl_id", how="left").fillna({"n_support": 0, "rrf": 0})
    clin = clin.sort_values(["clin_score", "n_support", "rrf"], ascending=False).head(CLIN_CAP)
    clin["block"] = "clinical"
    ev = t[~t["ensembl_id"].isin(clin["ensembl_id"])].copy()
    ev["block"] = "evidence"
    L = pd.concat([clin[["ensembl_id", "symbol", "block"]], ev[["ensembl_id", "symbol", "block"]]], ignore_index=True)
    L["rank_L"] = np.arange(1, len(L) + 1)
    return L


def main() -> None:
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    t = evidence_table()
    print("sources used:", ", ".join(t.attrs["sources"]))
    L = build_list(t)
    gt = L.merge(t.drop(columns="symbol"), on="ensembl_id", how="left")
    common.write_result(gt, "ranking")
    common.write_submission(L["symbol"].head(100), n)


if __name__ == "__main__":
    main()

"""Stage `s1_de` (PLAN §4 S1, Submission 2 settings). Owner: Dae; main file built by Seoyeon (28 Nov).

Builds the S1 main file from the pseudobulk rerun (src/s1_de/pseudobulk.py, results in
results/s1_de/pseudobulk/): CD_inflamed vs Healthy, per donor x label, >= 10 cells, >= 10 donors per
arm, design ~ n_genes_mean + sex + age_binned_10 + chip_version + condition (kept after the design
check in results/s1_de/README.md).

Per subtype (fibroblasts and the three macrophage subtypes that ran; the CXCL9/10+ macrophage and
monocyte runs were skipped for < 10 healthy donors and are covered by S2):
  score_st = |apeglm-shrunk log2FC| x min(10, -log10 padj)      (all-donor run)
             x 0.5 if Discovery and Replication disagree in direction (MLE log2FC sign)
  replicates_st = padj < 0.05 in both cohorts and same direction
Per gene: the subtype with the highest score_st; direction = sign of its shrunk log2FC (up and down
both count); context = subtype, log2FC, padj. Genes with score 0 (untested, padj missing) are left out.
Ambient: the 66 genes flagged in results/de/de_summary.csv get no score (contamination when measured
in focus cells; pseudobulk.ambient_ids()).
Seeds: the 200 highest-scoring genes in U among those that replicate in at least one subtype.

Reads   results/s1_de/pseudobulk/de_<subtype>_<all|Discovery|Replication>.csv
        results/de/de_summary.csv (ambient flags), results/universe/universe.csv (seeds)
Writes  results/s1_de/s1_de.csv (common.write_result)

Run from the repo root:  .venv/bin/python -m src.s1_de.run      (seconds; no PyDESeq2 needed)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import common
from src.s1_de.pseudobulk import OUT as PB, SUBTYPES, ambient_ids

P_CAP = 10.0
N_SEEDS = 200


def subtype_scores() -> pd.DataFrame:
    """Long table: one row per (gene, subtype that ran) with score, direction and replication."""
    rows = []
    for st in SUBTYPES:
        f = {c: PB / f"de_{st}_{c}.csv" for c in ["all", "Discovery", "Replication"]}
        if not all(p.exists() for p in f.values()):
            continue
        a, d, r = (pd.read_csv(f[c], index_col=0) for c in ["all", "Discovery", "Replication"])
        p = (-np.log10(a["padj"].clip(lower=1e-300))).clip(upper=P_CAP)
        disagree = np.sign(d["log2FoldChange"]).reindex(a.index) != np.sign(r["log2FoldChange"]).reindex(a.index)
        both = d["padj"].reindex(a.index).lt(0.05) & r["padj"].reindex(a.index).lt(0.05)
        score = a["lfc_shrunk"].abs() * p * np.where(disagree.fillna(False), 0.5, 1.0)
        rows.append(pd.DataFrame({
            "ensembl_id": a.index, "subtype": st, "score": score.values, "lfc_shrunk": a["lfc_shrunk"].values,
            "padj": a["padj"].values, "replicates": (both & ~disagree.fillna(True)).values,
            "cohorts_disagree": disagree.fillna(False).values,
        }))
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    long = subtype_scores()
    long = long[long["score"].fillna(0) > 0]
    long = long[~long["ensembl_id"].isin(ambient_ids())]
    rep_any = set(long.loc[long["replicates"], "ensembl_id"])
    best = long.sort_values(["score", "ensembl_id"], ascending=[False, True]).drop_duplicates("ensembl_id")
    best = best.assign(
        symbol=common.ensembl_to_symbol(best["ensembl_id"]).values,
        direction=np.where(best["lfc_shrunk"] > 0, "up", "down"),
        context=[f"{s}: shrunk log2FC {l:.2f}, padj {p:.2g}" for s, l, p in
                 zip(best["subtype"], best["lfc_shrunk"], best["padj"])],
        replicates_any=best["ensembl_id"].isin(rep_any).astype(int),
    )
    u = set(common.load_universe()["ensembl_id"])
    best["in_universe"] = best["ensembl_id"].isin(u).astype(int)
    eligible = (best["replicates_any"] == 1) & (best["in_universe"] == 1)
    best["seed"] = (eligible.cumsum().where(eligible) <= N_SEEDS).fillna(False).astype(int)
    best["symbol"] = best["symbol"].fillna(best["ensembl_id"])
    out = best[["ensembl_id", "symbol", "score", "direction", "context", "seed",
                "subtype", "lfc_shrunk", "padj", "replicates_any", "cohorts_disagree", "in_universe"]]
    common.write_result(out, "s1_de")
    print(f"genes {len(out):,} (up {int((out.direction == 'up').sum()):,}, down {int((out.direction == 'down').sum()):,}); "
          f"replicating {int(out.replicates_any.sum()):,}; seeds {int(out.seed.sum())}; "
          f"best subtype: {out.subtype.value_counts().to_dict()}")
    print(out.head(15)[["symbol", "score", "direction", "seed", "context"]].to_string(index=False))


if __name__ == "__main__":
    main()

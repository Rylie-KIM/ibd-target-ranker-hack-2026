"""Stage `s2_states` (PLAN §4 S2, feature `s2_score` in §6.3). Owner: Dae.

Inflammatory myeloid states (S100A8/9+ monocytes, SOD2+ monocytes, CCL3/4+ CXCL9/10+
macrophages) barely exist in healthy tissue (3-5 healthy donors), so there is no within-state
inflamed-vs-healthy DE. S2 scores genes that mark a state which expands in inflammation:

  1. proportions.py  per-donor share of each state among all macrophages + monocytes;
                     CD_inflamed vs Healthy, Wilcoxon rank-sum -> expansion effect (log2 ratio of
                     mean shares, pseudocount 1e-3); expanding = effect > 0 and p < 0.05
  2. markers.py      paired pseudobulk DE, state vs resident CD163-hi + CD163-lo macrophages in
                     the same donors (~ individual_id + group), apeglm-shrunk log2FC
  3. score(g)        = expansion effect x shrunk log2FC, over markers that are up in the state
                     with padj < 0.05, expanding states only; best state wins
                     (direction = up, context = state label)
  4. seeds           top N_SEEDS genes by score (genes in U)

Ambient rule (28 Nov, Seoyeon's review, option b): state cells carry little RNA, so RNA from other
lineages makes up a larger share of their libraries and can look like a state marker. A gene gets no
score from a state if (1) it is one of the 66 genes flagged `ambient` in results/de/de_summary.csv, or
(2) its CPM in any non-myeloid lineage of results/de/lineage_cpm.csv is >= AMBIENT_FOLD x its CPM in
that state (the same 20x rule the first-pass DE used, applied to each state's own cells).
Excluded (gene, state) pairs are listed in ambient_excluded.csv.

Reads   atlas (data/)
Writes  results/s2_states/
          s2_states.csv              main file (common.write_result); genes absent here have
                                     s2_score 0
          proportions_per_donor.csv  every donor: myeloid counts and shares, kept flag
          proportion_tests.csv       every myeloid label x (inflamed, uninflamed) vs healthy
          markers_<state>.csv        full DE table per state
          marker_runs.csv            donors, design rank, genes tested per state
          ambient_excluded.csv       (gene, state) pairs dropped by the ambient rule
          README.md

Run from the repo root:  .venv/bin/python -m src.s2_states.run
"""
from __future__ import annotations

import datetime as dt
import time

import anndata as ad
import pandas as pd

from src import common
from src.s2_states import markers, proportions

OUT = common.results_dir("s2_states")
PADJ = 0.05
N_SEEDS = 50
AMBIENT_FOLD = 20
OTHER_LINEAGES = ["cat:Enterocyte", "cat:Stem cell", "cat:Secretory", "cat:Plasma B cell",
                  "cat:B cell", "cat:T cell", "cat:Mesenchymal"]


def ambient_exclusions(marker_res: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """(ensembl_id, state short name, reason) pairs that the ambient rule removes."""
    de = pd.read_csv(common.DE_FIRST_PASS / "de_summary.csv", usecols=["ensembl_id", "exclude_reason"], dtype=str)
    flagged = set(de.loc[de["exclude_reason"].fillna("").str.contains("ambient"), "ensembl_id"].dropna())
    cpm = pd.read_csv(common.DE_FIRST_PASS / "lineage_cpm.csv")
    cpm = cpm.set_index(cpm.columns[0])
    rows = []
    for short, r in marker_res.items():
        own = cpm[short].reindex(r["symbol"].values).values
        other = cpm[OTHER_LINEAGES].reindex(r["symbol"].values)
        fold = other.max(axis=1).values / pd.Series(own).clip(lower=1e-3).values
        for e, s, f, lin in zip(r.index, r["symbol"], fold, other.idxmax(axis=1).values):
            reasons = []
            if e in flagged:
                reasons.append("ambient-flagged (first-pass DE)")
            if f >= AMBIENT_FOLD:
                reasons.append(f"{f:.0f}x higher in {lin}")
            if reasons:
                rows.append({"ensembl_id": e, "symbol": s, "state": short, "reason": "; ".join(reasons)})
    return pd.DataFrame(rows, columns=["ensembl_id", "symbol", "state", "reason"])
SANITY = ["IL1B", "OSM", "TREM1"]


def load_u() -> set[str] | None:
    """Gene universe U (PLAN §4), or None if results/universe/universe.csv is not built yet."""
    try:
        return set(common.load_universe()["ensembl_id"].astype(str))
    except FileNotFoundError:
        return None


def score_genes(tests: pd.DataFrame, marker_res: dict[str, pd.DataFrame], universe: set[str] | None,
                excluded: pd.DataFrame | None = None) -> pd.DataFrame:
    infl = tests[tests["contrast"] == "CD_inflamed_vs_Healthy"].set_index("label")
    drop = set() if excluded is None else set(zip(excluded["ensembl_id"], excluded["state"]))
    per_state = []
    for short, label in proportions.STATES.items():
        r = marker_res.get(short)
        if r is None or not infl.loc[label, "expanding"]:
            continue
        eff = float(infl.loc[label, "effect_log2"])
        up = r[(r["lfc_shrunk"] > 0) & (r["padj"] < PADJ)]
        up = up[[(e, short) not in drop for e in up.index]]
        per_state.append(pd.DataFrame({
            "ensembl_id": up.index, "score": eff * up["lfc_shrunk"].values, "context": label,
            "expansion_effect": eff, "marker_lfc_shrunk": up["lfc_shrunk"].values,
            "marker_padj": up["padj"].values,
        }))
    cols = ["ensembl_id", "symbol", "score", "direction", "context", "seed"]
    if not per_state:
        return pd.DataFrame(columns=cols)
    allp = pd.concat(per_state, ignore_index=True)
    n_states = allp.groupby("ensembl_id").size().rename("n_expanding_states_marked")
    best = (allp.sort_values(["score", "ensembl_id"], ascending=[False, True])
            .drop_duplicates("ensembl_id").set_index("ensembl_id"))
    best = best.join(n_states).reset_index()
    best["symbol"] = common.ensembl_to_symbol(best["ensembl_id"]).values
    best["direction"] = "up"
    best = best.sort_values(["score", "ensembl_id"], ascending=[False, True]).reset_index(drop=True)
    # Seeds start the network walk (§5): only genes in U can be in it, so take the top N_SEEDS
    # among U genes. Without U yet, fall back to the top N_SEEDS overall (rerun once U exists).
    if universe is None:
        best["in_universe"] = pd.NA
        eligible = pd.Series(True, index=best.index)
    else:
        best["in_universe"] = best["ensembl_id"].isin(universe).astype(int)
        eligible = best["in_universe"] == 1
    seed_rank = eligible.cumsum().where(eligible)
    best["seed"] = (seed_rank <= N_SEEDS).fillna(False).astype(int)
    best["rank"] = best.index + 1
    return best[cols + [c for c in best.columns if c not in cols]]


def sanity(marker_res: dict[str, pd.DataFrame]) -> pd.DataFrame:
    r = marker_res.get("mono_S100A8")
    if r is None:
        return pd.DataFrame()
    rows = []
    for sym in SANITY:
        hit = r[r["symbol"] == sym]
        if hit.empty:
            rows.append({"symbol": sym, "tested": 0})
            continue
        h = hit.iloc[0]
        rows.append({"symbol": sym, "tested": 1, "lfc_shrunk": round(h["lfc_shrunk"], 2),
                     "padj": f"{h['padj']:.2g}", "up_marker": int(h["lfc_shrunk"] > 0 and h["padj"] < PADJ)})
    return pd.DataFrame(rows)


def write_readme(per_donor, tests, runs, main, checks, lineage, universe, seconds):
    kept = per_donor[per_donor["kept"] == 1]
    n_by = kept["condition"].value_counts().to_dict()
    t = tests[tests["is_s2_state"] == 1].copy()
    t["p_ranksum"] = t["p_ranksum"].map(lambda p: f"{p:.2g}")
    for c in ["mean_share_arm", "mean_share_healthy", "effect_log2"]:
        t[c] = t[c].round(3)
    ctx = main["context"].value_counts().to_dict() if len(main) else {}
    top = "(none)"
    if len(main):
        top = (main.head(20)[["rank", "symbol", "score", "context", "marker_lfc_shrunk", "marker_padj"]]
               .assign(score=lambda d: d["score"].round(3),
                       marker_lfc_shrunk=lambda d: d["marker_lfc_shrunk"].round(2),
                       marker_padj=lambda d: d["marker_padj"].map(lambda p: f"{p:.2g}"))
               .to_markdown(index=False))
    lines = [
        "# S2 myeloid states (`s2_states`)", "",
        "Command: `.venv/bin/python -m src.s2_states.run` (from the repo root)  ",
        f"Run: {dt.date.today().isoformat()}, {seconds/60:.0f} min. Input: `data/IBDverse_TI_atlas_300k_cells.h5ad` only.",
        "", "Method and settings: PLAN §4 S2 and the docstrings in `src/s2_states/` "
        "(fixed before looking at where known targets rank).",
        "", "## 1. Proportions", "",
        f"Denominator: all {len(proportions.MYELOID)} macrophage + monocyte labels in the atlas "
        f"({', '.join(proportions.MYELOID)}). Donors with ≥ {proportions.MIN_MYELOID} myeloid cells: "
        f"{len(kept)} of {len(per_donor)} ({', '.join(f'{k} {v}' for k, v in sorted(n_by.items()))}).",
        "", t[["label", "contrast", "n_arm", "n_healthy", "mean_share_arm", "mean_share_healthy",
               "effect_log2", "p_ranksum", "expanding"]].to_markdown(index=False),
        "", "`expanding` comes from the inflamed-vs-healthy row only; uninflamed is reported for context. "
        "Test: Mann-Whitney U (= Wilcoxon rank-sum), two-sided, tie-corrected.",
        "", "## 2. Markers (state vs resident CD163-hi + CD163-lo, paired)", "",
        f"Per donor: state sample and resident sample, each ≥ {markers.MIN_CELLS} cells; donors of any condition. "
        f"Gene filter ≥ {markers.GENE_MIN_COUNT} counts in ≥ {markers.GENE_MIN_SAMPLES} samples. "
        "PyDESeq2, apeglm-shrunk LFC. Donor-level covariates (incl. chip_version) are absorbed by `individual_id`.",
        "", runs.to_markdown(index=False),
        "", "`median_lfc_shrunk` far below 0 means most genes look lower in the state than in resident "
        "macrophages: the state libraries have far fewer genes per cell (CD163-hi cells dominate the resident "
        "pool). It moves the `lfc > 0` cut, not the order within a state.",
        "", "Lineage check: share of cells with ≥ 1 UMI (monocyte/macrophage genes vs neutrophil genes CSF3R, "
        "FCGR3B, CXCR2):", "", lineage.to_markdown(index=False),
        "", "## 3. Main file", "",
        f"`s2_states.csv`: {len(main)} genes with a score (up-markers with padj < {PADJ} of an expanding state; "
        f"best state kept), {int(main['seed'].sum()) if len(main) else 0} seeds. "
        + (f"Seeds = top {N_SEEDS} by score among genes in U ({int(main['in_universe'].sum())} scored genes are in U). "
           if universe is not None else
           f"**Provisional seeds:** `results/universe/universe.csv` did not exist at run time, so seeds = top "
           f"{N_SEEDS} of all scored genes (lncRNAs included); rerun this stage once U is built. ")
        +
        f"Best state: {', '.join(f'{k} {v}' for k, v in ctx.items()) or 'none'}. "
        "Genes not in the file have `s2_score` 0.",
        "", "Top 20:", "", top,
        "", "## Sanity check (pre-specified): markers of S100A8/9+ monocytes", "",
        checks.to_markdown(index=False) if len(checks) else "(S100A8/9+ marker run missing)", "",
    ]
    (OUT / "README.md").write_text("\n".join(lines))


def main() -> None:
    t0 = time.time()
    a = ad.read_h5ad(common.ATLAS, backed="r")
    obs = a.obs.copy()
    a.file.close()

    per_donor = proportions.donor_shares(obs)
    per_donor.to_csv(OUT / "proportions_per_donor.csv", index=False)
    tests = proportions.test_states(per_donor)
    tests.to_csv(OUT / "proportion_tests.csv", index=False)
    print(tests[tests["is_s2_state"] == 1][["label", "contrast", "n_arm", "n_healthy", "effect_log2",
                                            "p_ranksum", "expanding"]].to_string(index=False), flush=True)

    X, mobs, genes = markers.load_cells(proportions.MYELOID)
    print(f"loaded {X.shape[0]} myeloid cells in {time.time()-t0:.0f}s", flush=True)
    marker_res, runs = {}, []
    for short, label in proportions.STATES.items():
        res, info = markers.run_state(X, mobs, genes, label)
        runs.append({"short": short, **info})
        print(f"[{short}] {info}", flush=True)
        if res is not None:
            res.to_csv(OUT / f"markers_{short}.csv")
            marker_res[short] = res
    runs = pd.DataFrame(runs)
    runs.to_csv(OUT / "marker_runs.csv", index=False)

    universe = load_u()
    if universe is None:
        print("WARNING: results/universe/universe.csv not found; seeds = top "
              f"{N_SEEDS} of all scored genes. Rerun after `python -m src.universe.run`.", flush=True)
    excluded = ambient_exclusions(marker_res)
    excluded.to_csv(OUT / "ambient_excluded.csv", index=False)
    print(f"ambient rule: {len(excluded)} (gene, state) pairs excluded", flush=True)
    main_df = score_genes(tests, marker_res, universe, excluded)
    common.write_result(main_df, "s2_states")
    checks = sanity(marker_res)
    print(checks.to_string(index=False))
    lineage = markers.lineage_detection(X, mobs, genes, list(proportions.STATES.values()) + markers.RESIDENT)
    lineage.to_csv(OUT / "lineage_detection.csv", index=False)
    write_readme(per_donor, tests, runs, main_df, checks, lineage, universe, time.time() - t0)
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()

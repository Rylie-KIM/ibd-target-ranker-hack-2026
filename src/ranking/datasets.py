"""The two learned-ranker datasets (PLAN §6.3): dataset_ml (no network) and dataset_rwr (with network).

  dataset_ml.csv   rows: every gene in the universe U (results/universe/universe.csv, 15,129 genes)
                   features: ML_FEATURES (8; no network features, so the table is not limited to STRING,
                   and no genetics, because genetics is the target)
                   target: target_ibd_genetic_score (last column) = Open Targets IBD genetic association
  dataset_rwr.csv  rows: genes in U that are in the STRING network (network_z.csv `in_string` = 1)
                   features: RWR_FEATURES (ML_FEATURES + rwr_score, net_degree, s3_macro_z; the network
                   features exist only for genes in STRING). Not trained, so no target column. No Open
                   Targets data: no genetics input, and rwr_score leaves out the S5 (Open Targets
                   genetics) walk.

Columns: ensembl_id, symbol, then the features (the only columns a model may see), then
  never features (flags, review fields):
    s3_tested, s3_passed                                               S3 flags (never features)
    s3_macro_tested, s3_macro_passed                                   (dataset_rwr only) S3 macrophage flags
    filter_action, filter_reason                                       results/filters/exclusions.csv
    de_myeloid_subtype, expr_max_subtype                               which subtype the DE values come from

Features:
  de_lfc_fibro, de_p_fibro, de_lfc_myeloid, de_p_myeloid, expr_max   results/s1_de/pseudobulk/de_features.csv
  s2_score     S2 `score` (best marker score in an expanding state); 0 if not scored
  lr_score     S4 `score` (-log10 p of the best ligand-receptor pair); 0 if in no pair
  s3_z        Geneformer knockout z against null genes; 0 for untested genes
  rwr_score    (dataset_rwr only) mean over S1, S2, S4 (DE, myeloid states, ligand-receptor; all from
               the atlas) of the percentile over U of the degree-corrected RWR z. S5 (Open Targets
               genetics) is left out.
  net_degree   (dataset_rwr only) log(1 + STRING degree)
  s3_macro_z   (dataset_rwr only) Geneformer knockout z in ITGA4+ macrophages (S3 second context,
               results/s3_geneformer/macrophage/s3_macrophage.csv); 0 for untested genes. Same method
               as s3_z with the cell type swapped; the two barely correlate (r = 0.05).

Target (dataset_ml only, last column):
  target_ibd_genetic_score
               Open Targets `IBD_genetic_association` (results/opentargets/ibd_gene_evidence.csv; 0-1),
               0 for genes with no IBD genetic evidence. Genetics only: no drug, trial, literature or
               `overall` score. IBD only, not Crohn's: every gene with Crohn's genetic evidence also has
               IBD genetic evidence, and Crohn's is higher for only 6 genes. Continuous; the model step
               decides whether to binarise it.

No clinical data: known drug targets, trial verdicts and clinical scores (results/labels/) are in neither
dataset, as features, target or extra columns, to keep clinical-trial bias out (reviewer feedback,
28 Nov). Anyone evaluating against known targets joins results/labels/ themselves, outside this table.

Values are stored as measured: fold changes are not clipped and nothing is scaled. The model pipeline
does that on the training folds only (PLAN §6.3: clip fold changes to ±5, z-score every column).
-log10 P is already capped at 10, and expr_max and net_degree are already log(1 + x): do not log again.

Filters: rows are kept whatever their filter, with filter_action / filter_reason alongside. Drop
filter_action == "remove" before training; "demote" rows stay in. In dataset_ml that is 102 genes
(85 ribosomal, 13 mitochondrially encoded, 2 sex markers, plus IL17A and IL17RA, whose blockade
worsened Crohn's); in dataset_rwr only IL17A and IL17RA, since the network drops the others.

Run from the repo root:  .venv/bin/python -m src.ranking.datasets
Writes  results/ranking/dataset_ml.csv, results/ranking/dataset_rwr.csv
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import common

OUT_DIR = common.results_dir("ranking")
OUT = {"ml": OUT_DIR / "dataset_ml.csv", "rwr": OUT_DIR / "dataset_rwr.csv"}
DE_FEATURES = common.ROOT / "results" / "s1_de" / "pseudobulk" / "de_features.csv"

DE_COLS = ["de_lfc_fibro", "de_p_fibro", "de_lfc_myeloid", "de_p_myeloid", "expr_max"]
ML_FEATURES = DE_COLS + ["s2_score", "lr_score", "s3_z"]
RWR_FEATURES = DE_COLS + ["s2_score", "lr_score", "rwr_score", "net_degree", "s3_z", "s3_macro_z"]
S3_MACRO = common.results_dir("s3_geneformer") / "macrophage" / "s3_macrophage.csv"
FEATURES = {"ml": ML_FEATURES, "rwr": RWR_FEATURES}
RWR_SOURCES = ["s1", "s2", "s4"]  # not s5: its seeds are Open Targets genetics
TARGET = "target_ibd_genetic_score"
OT_GENETIC = "IBD_genetic_association"


def source_score(stage: str, index: pd.Index) -> pd.Series:
    """A source's direct `score` on `index`; genes it did not score get 0."""
    df = common.read_result(stage)
    if df is None:
        raise FileNotFoundError(f"results/{stage}: main file missing, run that stage first")
    s = df.drop_duplicates("ensembl_id").set_index("ensembl_id")["score"]
    return s.reindex(index).fillna(0.0)


def rwr_score(net: pd.DataFrame, universe: pd.Index) -> pd.Series:
    """Mean over the four sources of the percentile over U of the degree-corrected RWR z."""
    pct = [common.percentile_over_universe(net[f"z_{k}"], universe) for k in RWR_SOURCES]
    return pd.concat(pct, axis=1).mean(axis=1)


def geneformer(index: pd.Index) -> pd.DataFrame:
    """s3_z (0 for untested genes) and the two flags."""
    s3 = common.read_result("s3_geneformer")
    if s3 is None:
        raise FileNotFoundError("results/s3_geneformer/s3_geneformer.csv missing or empty: merge S3 first")
    s3 = s3.drop_duplicates("ensembl_id").set_index("ensembl_id").reindex(index)
    tested = s3["tested"].fillna(0).astype(int)
    if s3.loc[tested == 1, "z"].isna().any():
        raise ValueError("S3 genes marked tested without a z")
    return pd.DataFrame({
        "s3_z": s3["z"].where(tested == 1, 0.0).fillna(0.0),
        "s3_tested": tested,
        "s3_passed": s3["passed"].fillna(0).astype(int),
    }, index=index)


def geneformer_macro(index: pd.Index) -> pd.DataFrame:
    """s3_macro_z (0 for untested genes) and its two flags, from the ITGA4+ macrophage screen."""
    if not S3_MACRO.exists():
        raise FileNotFoundError(f"{S3_MACRO.relative_to(common.ROOT)} missing: run src.s3_geneformer.macrophage")
    m = pd.read_csv(S3_MACRO, dtype={"ensembl_id": str}).drop_duplicates("ensembl_id").set_index("ensembl_id")
    m = m.reindex(index)
    tested = m["tested"].fillna(0).astype(int)
    if m.loc[tested == 1, "z"].isna().any():
        raise ValueError("S3 macrophage genes marked tested without a z")
    return pd.DataFrame({
        "s3_macro_z": m["z"].where(tested == 1, 0.0).fillna(0.0),
        "s3_macro_tested": tested,
        "s3_macro_passed": m["passed"].fillna(0).astype(int),
    }, index=index)


def full_table() -> pd.DataFrame:
    """Every gene in U with every feature; rwr_score and net_degree are blank outside STRING."""
    u = common.load_universe().drop_duplicates("ensembl_id").set_index("ensembl_id")
    idx = u.index.sort_values()
    t = pd.DataFrame({"symbol": u.loc[idx, "symbol"]}, index=idx)

    de = pd.read_csv(DE_FEATURES, dtype={"ensembl_id": str}).set_index("ensembl_id")
    missing = idx.difference(de.index)
    if len(missing):
        raise ValueError(f"{len(missing)} universe genes missing from de_features.csv, e.g. {list(missing[:3])}")
    if "expr_max" not in de.columns:
        raise ValueError("de_features.csv has no expr_max: run `python -m src.s1_de.pseudobulk --features-only`")
    for c in DE_COLS + ["de_myeloid_subtype", "expr_max_subtype"]:
        t[c] = de.loc[idx, c]
    t["s2_score"] = source_score("s2_states", idx)
    t["lr_score"] = source_score("s4_signalling", idx)
    ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
    ot = ot.drop_duplicates("ensembl_id").set_index("ensembl_id")
    t[TARGET] = ot[OT_GENETIC].reindex(idx).fillna(0.0)

    net = common.read_result("network").drop_duplicates("ensembl_id").set_index("ensembl_id")
    t["in_string"] = net["in_string"].reindex(idx).fillna(0).astype(int)
    on = t["in_string"] == 1
    t["rwr_score"] = rwr_score(net, u.index).reindex(idx).where(on)
    t["net_degree"] = np.log1p(net["degree"].reindex(idx)).where(on)
    t = t.join(geneformer(idx)).join(geneformer_macro(idx))

    ex = common.read_result("filters")
    ex = ex.drop_duplicates("ensembl_id").set_index("ensembl_id") if ex is not None else pd.DataFrame()
    t["filter_action"] = ex["action"].reindex(idx) if len(ex) else pd.NA
    t["filter_reason"] = ex["reason"].reindex(idx) if len(ex) else pd.NA
    return t


def dataset(t: pd.DataFrame, name: str) -> pd.DataFrame:
    """Rows and columns of one dataset."""
    d = (t if name == "ml" else t[t["in_string"] == 1]).copy()
    print(f"[{name}] rows: {len(d):,} of {len(t):,} universe genes")
    feats = FEATURES[name]
    blank = [c for c in feats if d[c].isna().any()]
    if blank:
        raise ValueError(f"[{name}] blank feature values in {blank}")
    rwr_only = {"rwr_score", "net_degree", "s3_macro_z", "s3_macro_tested", "s3_macro_passed"}
    drop = {"in_string", TARGET} | (rwr_only - set(feats) if name == "ml" else set())
    meta = [c for c in d.columns if c not in set(feats) | drop | {"symbol"}]
    if name == "ml":  # genetics is the target here, not an input; last column
        meta.append(TARGET)
    return d[["symbol"] + feats + meta].rename_axis("ensembl_id").reset_index()


def build() -> dict[str, pd.DataFrame]:
    t = full_table()
    return {name: dataset(t, name) for name in FEATURES}


def main() -> None:
    for name, d in build().items():
        d.to_csv(OUT[name], index=False)
        target = f", {TARGET} > 0 for {int((d[TARGET] > 0).sum()):,} genes" if TARGET in d else ""
        print(f"wrote {OUT[name].relative_to(common.ROOT)}: {len(d):,} genes x {len(FEATURES[name])} features{target}")
        print(d[FEATURES[name]].describe().T[["mean", "std", "min", "max"]].round(3).to_string(), "\n")


if __name__ == "__main__":
    main()

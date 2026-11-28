"""Shared helpers for every pipeline stage (PLAN §10, "Code layout" and "common.py"). Owner: Batuhan.

Only what every stage must do the same way lives here:
  paths          ROOT, ATLAS, external_dir(stage), results_dir(stage)
  gene key       clean_ensembl(), atlas_genes(), symbol_to_ensembl(), ensembl_to_symbol()
  universe U     load_universe(), percentile_over_universe()
  main files     write_result(df, stage) checks a stage's main file against the PLAN contract;
                 read_result(stage) returns None when a stage has not produced it yet;
                 write_submission(genes, n) writes and checks a `rank,gene` submission.

Analysis code (DE, RWR, ligand-receptor scoring, ...) does not belong here: put it in the stage's
own folder. Ask Batuhan (or edit PLAN §10 first) before changing anything in this file.
"""
from __future__ import annotations

import re
from functools import lru_cache
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

# ---------------------------------------------------------------- paths
ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
ATLAS = DATA / "IBDverse_TI_atlas_300k_cells.h5ad"

# Finished inputs written by scripts/ before the src/ layout existed. Read them, never overwrite.
DE_FIRST_PASS = ROOT / "results" / "de"
OPENTARGETS = ROOT / "results" / "opentargets"
LABELS = ROOT / "results" / "labels"

STAGES = (
    "universe", "s1_de", "baseline_de", "s2_states", "s3_geneformer", "s4_signalling",
    "s5_genetics", "network", "filters", "mechanisms", "ranking", "eval", "submissions",
)


def _check_stage(stage: str) -> None:
    if stage not in STAGES:
        raise ValueError(f"unknown stage {stage!r}; expected one of {STAGES}")


def external_dir(stage: str) -> Path:
    """Input data for one stage: external/<stage>/ (record every file in its SOURCE.md)."""
    _check_stage(stage)
    return ROOT / "external" / stage


def results_dir(stage: str) -> Path:
    """Outputs of one stage: results/<stage>/ (created if missing)."""
    _check_stage(stage)
    d = ROOT / "results" / stage
    d.mkdir(parents=True, exist_ok=True)
    return d


# ---------------------------------------------------------------- gene key
ENSG = re.compile(r"^ENSG\d{11}$")


def clean_ensembl(ids):
    """'ENSG00000232810.3 ' -> 'ENSG00000232810'. Works on a str or a pandas Series."""
    if isinstance(ids, pd.Series):
        return ids.astype("string").str.strip().str.replace(r"\.\d+$", "", regex=True)
    return re.sub(r"\.\d+$", "", str(ids).strip())


@lru_cache(maxsize=1)
def atlas_genes() -> pd.DataFrame:
    """All 33,538 atlas genes: ensembl_id, symbol (true symbol), var_name (as in the h5ad).

    The h5ad makes 24 duplicated symbols unique with a '-1' suffix (RGS5 / RGS5-1). Those get their
    true symbol back here; real symbols that end in '-1' (e.g. NKX2-1) are left alone.
    """
    import anndata as ad

    adata = ad.read_h5ad(ATLAS, backed="r")
    var = adata.var
    names = pd.Series(var.index.astype(str), index=var.index)
    known = set(names)
    symbol = names.where(
        ~(names.str.endswith("-1") & names.str[:-2].isin(known)), names.str[:-2]
    )
    adata.file.close()
    return pd.DataFrame({
        "ensembl_id": clean_ensembl(pd.Series(var["gene_ids"].astype(str).values)).values,
        "symbol": symbol.values,
        "var_name": names.values,
    })


def symbol_to_ensembl(symbols: Iterable[str]) -> pd.Series:
    """Map symbols (or atlas var_names such as RGS5-1) to Ensembl IDs; unknown -> <NA>.

    A plain symbol shared by two Ensembl genes maps to the first one, as in the atlas.
    """
    g = atlas_genes()
    by_var = dict(zip(g["var_name"], g["ensembl_id"]))
    s = pd.Series(list(symbols), dtype="string")
    return s.map(by_var).astype("string")


def ensembl_to_symbol(ids: Iterable[str]) -> pd.Series:
    """Map Ensembl IDs to true symbols (no '-1' suffix); unknown -> <NA>."""
    g = atlas_genes()
    m = dict(zip(g["ensembl_id"], g["symbol"]))
    return clean_ensembl(pd.Series(list(ids), dtype="string")).map(m).astype("string")


# ---------------------------------------------------------------- universe U
def load_universe() -> pd.DataFrame:
    """results/universe/universe.csv (PLAN §4: protein-coding, detected in >= 5% of one label)."""
    f = ROOT / "results" / "universe" / "universe.csv"
    if not f.exists():
        raise FileNotFoundError(f"{f} not found: run `python -m src.universe.run` first (owner Batuhan)")
    return pd.read_csv(f, dtype={"ensembl_id": str})


def percentile_over_universe(scores: pd.Series, universe: Iterable[str] | None = None) -> pd.Series:
    """Percentile (0-1, higher = more evidence) of each gene in U; genes with no score get 0.

    `scores` is indexed by ensembl_id. Ties share the average rank. Scores of genes outside U are
    ignored. The result is indexed by every gene in U.
    """
    u = pd.Index(load_universe()["ensembl_id"] if universe is None else list(universe))
    s = pd.to_numeric(scores, errors="coerce")
    s.index = clean_ensembl(pd.Series(s.index.astype(str))).values
    s = s[~s.index.duplicated(keep="first")].reindex(u)
    has = s.notna()
    pct = pd.Series(0.0, index=u)
    pct[has] = s.fillna(-np.inf).rank(method="average", pct=True)[has]
    return pct


# ---------------------------------------------------------------- main-file contracts (PLAN §10)
SOURCE_COLS = ["ensembl_id", "symbol", "score", "direction", "context", "seed"]

MAIN_FILES = {
    # stage: (file name, required columns)
    "universe": ("universe.csv", ["ensembl_id", "symbol", "biotype", "max_detect_frac", "best_label"]),
    "s1_de": ("s1_de.csv", SOURCE_COLS),
    "s2_states": ("s2_states.csv", SOURCE_COLS),
    "s4_signalling": ("s4_signalling.csv", SOURCE_COLS),
    "s5_genetics": ("s5_genetics.csv", SOURCE_COLS),
    "baseline_de": ("baseline_de.csv", ["ensembl_id", "symbol", "rank"]),
    "network": ("network_z.csv", ["ensembl_id", "symbol", "degree", "in_string", "z_s1", "z_s2", "z_s4", "z_s5"]),
    "filters": ("exclusions.csv", ["ensembl_id", "symbol", "action", "reason"]),
    "mechanisms": ("mechanisms.csv", ["ensembl_id", "symbol", "mechanism"]),
    "s3_geneformer": ("s3_geneformer.csv", ["ensembl_id", "symbol", "tested", "delta", "z", "ci_low", "passed"]),
    "ranking": ("gene_table.csv", ["ensembl_id", "symbol"]),
}

DIRECTIONS = ("up", "down", "none")
SEED_VALUES = (0, 1)
ACTIONS = ("remove", "demote")
SUBMISSION_COLS = ["rank", "gene"]
# Written with plain hyphens; PLAN §6.2 may use en dashes (JAK–STAT), the sync check treats them alike.
MECHANISMS = (
    "TNF", "IL-23/Th17", "JAK-STAT/cytokine receptors", "IL-1/inflammasome", "OSM/stromal",
    "leukocyte and monocyte trafficking", "microbe sensing/autophagy", "epithelial barrier",
    "interferon", "fibrosis/remodelling", "IL-10 axis", "TL1A/DR3",
)


def _fail(stage: str, msg: str) -> None:
    raise ValueError(f"[{stage}] main file rejected: {msg}")


def _check_values(df: pd.DataFrame, stage: str) -> None:
    if MAIN_FILES[stage][1] is SOURCE_COLS:
        if not pd.api.types.is_numeric_dtype(df["score"]) or df["score"].isna().any():
            _fail(stage, "`score` must be numeric with no blanks (leave out genes without a score)")
        bad = set(df["direction"].astype(str)) - set(DIRECTIONS)
        if bad:
            _fail(stage, f"`direction` must be up/down/none, got {sorted(bad)[:5]}")
        if not set(df["seed"].unique()) <= set(SEED_VALUES):
            _fail(stage, "`seed` must be 0 or 1")
    elif stage == "filters":
        bad = set(df["action"].astype(str)) - set(ACTIONS)
        if bad:
            _fail(stage, f"`action` must be remove/demote, got {sorted(bad)}")
        if df["reason"].isna().any():
            _fail(stage, "every exclusion needs a `reason`")
    elif stage == "mechanisms":
        bad = set(df["mechanism"].astype(str)) - set(MECHANISMS)
        if bad:
            _fail(stage, f"unknown mechanism(s) {sorted(bad)}; allowed: {MECHANISMS}")
    elif stage == "s3_geneformer":
        for c in ("tested", "passed"):
            if not set(df[c].unique()) <= {0, 1}:
                _fail(stage, f"`{c}` must be 0 or 1")


def write_result(df: pd.DataFrame, stage: str) -> Path:
    """Check `df` against the stage's contract and write results/<stage>/<main file>.

    Refuses: missing columns, blank or non-Ensembl IDs, duplicated genes, out-of-range values.
    Extra columns are kept after the required ones. Returns the path written.
    """
    _check_stage(stage)
    if stage not in MAIN_FILES:
        _fail(stage, "this stage has no gene-level main file (use write_submission for submissions)")
    name, cols = MAIN_FILES[stage]
    missing = [c for c in cols if c not in df.columns]
    if missing:
        _fail(stage, f"missing columns {missing}; required {cols}")
    out = df.copy()
    out["ensembl_id"] = clean_ensembl(out["ensembl_id"])
    bad_ids = out.loc[~out["ensembl_id"].fillna("").str.match(ENSG), "ensembl_id"]
    if len(bad_ids):
        _fail(stage, f"{len(bad_ids)} rows without a valid Ensembl ID, e.g. {bad_ids.head(3).tolist()}")
    dup = out.loc[out["ensembl_id"].duplicated(), "ensembl_id"]
    if len(dup):
        _fail(stage, f"{len(dup)} duplicated genes (one row per gene), e.g. {dup.head(3).tolist()}")
    _check_values(out, stage)
    out = out[cols + [c for c in out.columns if c not in cols]]
    path = results_dir(stage) / name
    out.to_csv(path, index=False)
    print(f"[{stage}] wrote {path.relative_to(ROOT)}: {len(out):,} genes")
    return path


def read_result(stage: str) -> pd.DataFrame | None:
    """A stage's main file, or None if it does not exist yet or is empty (= source not available)."""
    _check_stage(stage)
    name, _ = MAIN_FILES[stage]
    f = ROOT / "results" / stage / name
    if not f.exists() or f.stat().st_size == 0:
        return None
    df = pd.read_csv(f, dtype={"ensembl_id": str})
    return None if df.empty else df


def write_submission(genes: Iterable[str], n: int) -> Path:
    """Write results/submissions/submission_<n>.csv as `rank,gene` after the §9 format checks."""
    g = pd.Series(list(genes), dtype="string").str.strip()
    if len(g) != 100:
        raise ValueError(f"submission needs 100 genes, got {len(g)}")
    if g.isna().any() or (g == "").any():
        raise ValueError("submission has blank genes")
    if g.duplicated().any():
        raise ValueError(f"duplicated genes: {g[g.duplicated()].tolist()}")
    if g.str.match(r".+-1$").any():
        print("warning: genes ending in '-1' — check they are real symbols, not atlas duplicates")
    path = results_dir("submissions") / f"submission_{n}.csv"
    pd.DataFrame(dict(zip(SUBMISSION_COLS, [range(1, 101), g]))).to_csv(path, index=False)
    print(f"[submissions] wrote {path.relative_to(ROOT)}")
    return path

"""Tests for expr_max (src/s1_de/pseudobulk.py) and the two learned-ranker datasets (src/ranking/datasets.py).

Run from the repo root, either way:
    .venv/bin/python -m pytest tests/test_datasets.py      (if pytest is installed)
    .venv/bin/python -m tests.test_datasets                (no pytest needed)

The dataset tests read the committed stage outputs in results/; the expr_max test uses synthetic DE
tables only.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd

from src import common
from src.ranking import datasets as ds

try:
    import pytest
    skip = pytest.skip
except ImportError:  # plain-python runner below
    pytest = None

    class _Skip(Exception):
        pass

    def skip(msg):
        raise _Skip(msg)

NEVER_FEATURES = {"target_ibd_genetic_score", "target_score", "s3_fibro_tested", "s3_fibro_passed",
                  "s3_macrophage_tested", "s3_macrophage_passed", "filter_action", "filter_reason",
                  "filter_rule", "clin_score", "in_string"}


def _de_run(base_mean: dict) -> pd.DataFrame:
    ids = list(base_mean)
    return pd.DataFrame({"baseMean": list(base_mean.values()), "lfc_shrunk": 0.1, "padj": 0.5,
                         "log2FoldChange": 0.1}, index=pd.Index(ids, name="ensembl_id"))


def test_expr_max_normalises_each_subtype():
    from src.s1_de import pseudobulk as pb

    genes = pd.DataFrame({"ensembl_id": ["G1", "G2", "G3", "G4"], "symbol": ["A", "B", "C", "D"]})
    # fibro is 10x deeper than the macrophages; G2 is the same share (25%) of both, G1 is 50% of the
    # macrophages only. G4 is untested everywhere. G3 is ambient.
    results = {
        ("fibro", "all"): _de_run({"G1": 500.0, "G2": 250.0, "G3": 250.0}),
        ("macro_CD163hi", "all"): _de_run({"G1": 50.0, "G2": 25.0, "G3": 25.0}),
    }
    real = pb.ambient_ids
    pb.ambient_ids = lambda: {"G3"}
    try:
        f = pb.features(results, genes).set_index("ensembl_id")
    finally:
        pb.ambient_ids = real
    assert np.isclose(f.at["G1", "expr_max"], np.log1p(0.5e6))
    assert np.isclose(f.at["G2", "expr_max"], np.log1p(0.25e6))  # same share -> same value, not 10x
    assert f.at["G3", "expr_max"] == 0 and f.at["G3", "expr_max_subtype"] == ""
    assert f.at["G4", "expr_max"] == 0 and f.at["G4", "expr_max_subtype"] == ""


@lru_cache(maxsize=1)
def _built() -> dict:
    return ds.build()


def test_rows():
    b = _built()
    u = set(common.load_universe()["ensembl_id"])
    net = common.read_result("network").set_index("ensembl_id")
    in_string = set(net.index[net["in_string"] == 1])
    ex = common.read_result("filters")
    excluded = set(ex.loc[ex.action.eq("remove") | ex.rule.str.split(";").map(lambda r: "housekeeping" in r),
                          "ensembl_id"])
    ml, rw = b["ml"], b["rwr"]
    assert not ml["ensembl_id"].duplicated().any() and not rw["ensembl_id"].duplicated().any()
    assert set(ml["ensembl_id"]) == u
    assert set(rw["ensembl_id"]) == (u & in_string) - excluded
    assert not rw["filter_action"].fillna("").eq("remove").any()
    assert not rw["filter_rule"].fillna("").str.split(";").map(lambda r: "housekeeping" in r).any()


def test_feature_columns():
    b = _built()
    for name, d in b.items():
        feats = ds.FEATURES[name]
        assert list(d.columns[2:2 + len(feats)]) == feats
        assert not d[feats].isna().any().any()
        assert not NEVER_FEATURES & set(feats)
    assert not {"gen_score", "rwr_score", "net_degree"} & set(b["ml"].columns)
    assert set(ds.RWR_FEATURES) - set(ds.ML_FEATURES) == {"rwr_score", "net_degree"}
    assert set(ds.GENEFORMER_FEATURES) == {"s3_z_fibro", "s3_z_macrophage"}
    assert "gen_score" not in b["rwr"].columns and "s5" not in ds.RWR_SOURCES
    assert ds.TARGET not in ds.ML_FEATURES and "gen_score" not in ds.ML_FEATURES


def test_shared_features_agree():
    b = _built()
    ml = b["ml"].set_index("ensembl_id")
    rw = b["rwr"].set_index("ensembl_id")
    pd.testing.assert_frame_equal(ml.loc[rw.index, ds.ML_FEATURES], rw[ds.ML_FEATURES])


def test_geneformer_matches_s3():
    ml = _built()["ml"].set_index("ensembl_id")
    paths = {
        "fibro": common.results_dir("s3_geneformer") / "s3_geneformer.csv",
        "macrophage": common.results_dir("s3_geneformer") / "macrophage" / "s3_macrophage.csv",
    }
    for context, path in paths.items():
        s3 = pd.read_csv(path, dtype={"ensembl_id": str}).drop_duplicates("ensembl_id")
        s3 = s3.set_index("ensembl_id").reindex(ml.index)
        tested = s3["tested"].fillna(0) == 1
        assert (ml[f"s3_{context}_tested"] == tested.astype(int)).all()
        assert np.allclose(ml.loc[tested, f"s3_z_{context}"], s3.loc[tested, "z"])
        assert (ml.loc[~tested, f"s3_z_{context}"] == 0).all()


def test_target_is_genetics_only():
    b = _built()
    ml, rw = b["ml"].set_index("ensembl_id"), b["rwr"].set_index("ensembl_id")
    assert b["ml"].columns[-1] == ds.TARGET and ds.TARGET not in rw.columns
    assert not {"train_weight", "clin_score", "s6_clin_score"} & (set(ml.columns) | set(rw.columns))
    ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
    ot = ot.drop_duplicates("ensembl_id").set_index("ensembl_id")
    assert np.allclose(ml[ds.TARGET], ot["IBD_genetic_association"].reindex(ml.index).fillna(0.0))
    assert not {"target_score", "IBD_overall"} & set(ml.columns)


def test_no_clinical_columns():
    clinical = {"label", "train_weight", "verdict", "mechanism_group", "expressed_in_focus", "s6_positive",
                "clin_score", "s6_clin_score", "status", "best_stage", "drugs"}
    for d in _built().values():
        assert not clinical & set(d.columns)


def test_network_features():
    rw = _built()["rwr"].set_index("ensembl_id")
    net = common.read_result("network").set_index("ensembl_id")
    u = common.load_universe()["ensembl_id"]
    g = rw.index[:50]
    manual = np.mean([common.percentile_over_universe(net[f"z_{k}"], u).reindex(g) for k in ds.RWR_SOURCES], axis=0)
    assert np.allclose(rw.loc[g, "rwr_score"], manual)
    assert np.allclose(rw["net_degree"], np.log1p(net.loc[rw.index, "degree"]))


def test_written_files_match_build():
    for name, d in _built().items():
        if not ds.OUT[name].exists():
            skip(f"{ds.OUT[name].name} not written yet")
        on_disk = pd.read_csv(ds.OUT[name], dtype={"ensembl_id": str})
        cols = list(d.columns)
        pd.testing.assert_frame_equal(on_disk[cols], d[cols], check_dtype=False)


if __name__ == "__main__":
    import sys
    import warnings

    warnings.filterwarnings("ignore")
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, fn in tests:
        try:
            fn()
            print(f"PASS {name}")
        except Exception as exc:  # noqa: BLE001
            if type(exc).__name__ in ("_Skip", "Skipped"):
                print(f"SKIP {name}: {exc}")
            else:
                failed += 1
                print(f"FAIL {name}: {type(exc).__name__}: {exc}")
    print(f"\n{len(tests) - failed} of {len(tests)} passed or skipped, {failed} failed")
    sys.exit(1 if failed else 0)

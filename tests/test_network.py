"""Tests for the network stage (PLAN §5): STRING graph, random walk with restart, null, output.

Run from the repo root, either way:
    .venv/bin/python -m pytest tests/test_network.py          (if pytest is installed)
    .venv/bin/python -m tests.test_network                    (no pytest needed)
Set RUN_SLOW=1 to include the reproducibility test, which reruns the whole stage (~15 s) and checks
that results/network/network_z.csv comes out byte-identical.

Needs the git-ignored STRING files in external/network/ (see SOURCE.md) and the atlas in data/
(for gene symbols); tests that need them are skipped when they are missing.
"""
from __future__ import annotations

import hashlib
import os
from functools import lru_cache

import numpy as np
import pandas as pd
import scipy.sparse as sp

from src import common
from src.network import run as nr
from src.network import string_graph as sg

try:
    import pytest
    skip = pytest.skip
except ImportError:  # plain-python runner below
    pytest = None

    class _Skip(Exception):
        pass

    def skip(msg):
        raise _Skip(msg)


def _need_string():
    if not (sg.LINKS.exists() and sg.ALIASES.exists()):
        skip("STRING files missing in external/network/ (git-ignored; see SOURCE.md)")


@lru_cache(maxsize=1)
def _graph():
    e = sg.edges()
    hubs = sg.hub_genes()
    nodes, A, degree = sg.graph(e, nr.CUTOFF, hubs)
    W = (A @ sp.diags(1.0 / np.asarray(A.sum(axis=0)).ravel())).tocsr()
    return e, hubs, nodes, A, degree, W


# ---------------------------------------------------------------- graph
def test_adjacency_symmetric_no_self_loops():
    _need_string()
    _, _, _, A, _, _ = _graph()
    assert abs(A - A.T).nnz == 0
    assert A.diagonal().sum() == 0


def test_edge_scores_within_cutoff():
    _need_string()
    _, _, _, A, _, _ = _graph()
    assert A.data.min() >= nr.CUTOFF - 1e-12
    assert A.data.max() <= 1 + 1e-12


def test_hubs_removed():
    _need_string()
    _, hubs, nodes, _, _, _ = _graph()
    assert len(hubs) > 200
    assert not set(nodes) & hubs


def test_transition_matrix_column_stochastic():
    _need_string()
    *_, W = _graph()
    assert np.allclose(np.asarray(W.sum(axis=0)).ravel(), 1)


def test_known_interactions_kept():
    _need_string()
    e, *_ = _graph()
    g = common.atlas_genes()
    sym = dict(zip(g.symbol, g.ensembl_id))
    for a, b in [("TNF", "TNFRSF1A"), ("IL23R", "IL12RB1"), ("JAK1", "STAT3"), ("ITGA4", "ITGB7"), ("OSM", "OSMR")]:
        lo, hi = sorted([sym[a], sym[b]])
        assert ((e.a == lo) & (e.b == hi) & (e.s >= nr.CUTOFF)).any(), f"{a}-{b} missing"


def test_enough_universe_genes_connected():
    _need_string()
    _, _, nodes, _, _, _ = _graph()
    u = set(common.load_universe()["ensembl_id"])
    assert nodes.isin(u).sum() >= nr.MIN_U_CONNECTED


# ---------------------------------------------------------------- random walk
def test_rwr_matches_exact_solution_small_graph():
    W = sp.csr_matrix(np.array([[0, .5, 1], [.5, 0, 0], [.5, .5, 0]]))
    p0 = np.array([[1.0], [0], [0]])
    p, _ = nr.rwr(W, p0)
    exact = nr.RESTART * np.linalg.solve(np.eye(3) - (1 - nr.RESTART) * W.toarray(), p0)
    assert np.allclose(p, exact, atol=1e-9)


def test_rwr_conserves_mass_and_is_fixed_point():
    _need_string()
    *_, W = _graph()
    p0 = np.zeros((W.shape[0], 1))
    p0[:5, 0] = 0.2
    p, _ = nr.rwr(W, p0)
    assert abs(p.sum() - 1) < 1e-9
    assert np.abs((1 - nr.RESTART) * (W @ p) + nr.RESTART * p0 - p).max() < 1e-9


# ---------------------------------------------------------------- null
def test_null_starts_degree_matched():
    rng = np.random.default_rng(0)
    bins = np.repeat(np.arange(4), 25)               # 100 genes, 4 degree bins of 25
    by_bin = {b: np.flatnonzero(bins == b) for b in range(4)}
    idx = np.array([0, 1, 30, 60, 61, 62])           # seeds: bins 0, 0, 1, 2, 2, 2
    P0 = nr.null_starts(bins, by_bin, idx, n=100, n_null=200, rng=rng)
    assert P0.shape == (100, 200)
    assert np.allclose(P0.sum(axis=0), 1)             # each null set has total weight 1
    for j in range(P0.shape[1]):
        picked = np.flatnonzero(P0[:, j])
        assert len(picked) == len(idx)                # same size, no repeats
        assert sorted(bins[picked]) == sorted(bins[idx])   # same degree bins as the real seeds


# ---------------------------------------------------------------- output
def test_output_contract_and_coverage():
    _need_string()
    _, _, nodes, _, _, _ = _graph()
    nz = common.read_result("network")
    assert nz is not None, "run `python -m src.network.run` first"
    assert nz.ensembl_id.is_unique
    assert set(nodes) <= set(nz.ensembl_id)
    assert (nz.loc[nz.in_string == 0, ["z_s1", "z_s2", "z_s4", "z_s5"]].isna().all().all())


def test_seeds_score_high():
    nz = common.read_result("network")
    if nz is None:
        skip("network_z.csv missing")
    z = nz.set_index("ensembl_id")["z_s4"]
    seeds = common.read_result("s4_signalling").query("seed == 1").ensembl_id
    assert z.reindex(seeds).dropna().median() > z.dropna().quantile(0.95)


def test_reproducible_rerun():
    if not os.environ.get("RUN_SLOW"):
        skip("set RUN_SLOW=1 to rerun the whole stage")
    _need_string()
    f = common.ROOT / "results" / "network" / "network_z.csv"
    before = hashlib.sha256(f.read_bytes()).hexdigest()
    nr.main()
    assert hashlib.sha256(f.read_bytes()).hexdigest() == before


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

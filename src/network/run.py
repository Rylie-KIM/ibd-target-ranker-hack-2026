"""Stage `network` (PLAN §5). Owner: Seoyeon.

One random walk with restart (RWR) per evidence source (S1, S2, S4, S5) over the STRING graph
(src/network/string_graph.py), z-scored against degree-matched random seed sets.

  graph   STRING v12 experimental + database edges, s >= CUTOFF (0.7); if fewer than MIN_U_CONNECTED U
          genes are connected, CUTOFF_FALLBACK (0.4) instead. Ribosomal and respiratory-chain genes dropped.
          W = column-normalised weighted adjacency.
  walk    p0 = equal weight over the source's seeds that are in the graph;
          p <- (1 - r) W p + r p0 until max change < TOL, r = RESTART (0.5).
  null    N_NULL (1,000) random seed sets per source, same size, each seed drawn from the same STRING
          degree decile as a real seed (fixed RNG seed); all null walks run as one dense matrix.
          z(g) = (p(g) - mean_null(g)) / sd_null(g).

Reads   main files of s1_de, s2_states, s4_signalling, s5_genetics (seed column); universe;
        external/network/ STRING files; external/filters/hgnc_genes.tsv (hub groups)
Writes  results/network/network_z.csv   ensembl_id, symbol, degree, in_string, z_s1, z_s2, z_s4, z_s5
                                         (+ p_<source> raw walk scores); rows = graph genes and U genes
        results/network/graph_summary.md cutoff, graph size, seeds used, Spearman rho(z, degree)

Run from the repo root:  .venv/bin/python -m src.network.run
"""
from __future__ import annotations

import datetime as dt
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

from src import common
from src.network import string_graph as sg

STAGE = "network"
SOURCES = {"s1": "s1_de", "s2": "s2_states", "s4": "s4_signalling", "s5": "s5_genetics"}
CUTOFF, CUTOFF_FALLBACK, MIN_U_CONNECTED = 0.7, 0.4, 8000
RESTART, TOL, MAX_IT = 0.5, 1e-10, 200
N_NULL, N_BINS, RNG_SEED = 1000, 10, 20261128


def rwr(W, P0: np.ndarray) -> tuple[np.ndarray, int]:
    P = P0.copy()
    for it in range(1, MAX_IT + 1):
        nxt = (1 - RESTART) * (W @ P) + RESTART * P0
        if np.abs(nxt - P).max() < TOL:
            return nxt, it
        P = nxt
    return P, MAX_IT


def null_starts(bins: np.ndarray, by_bin: dict, idx: np.ndarray, n: int, n_null: int, rng) -> np.ndarray:
    """Restart vectors (n x n_null) of degree-matched random seed sets: each real seed is replaced by a
    random gene from its own degree bin (no repeats within a set); weight 1/len(idx) per seed."""
    P0 = np.zeros((n, n_null))
    for b, cnt in pd.Series(bins[idx]).value_counts().items():
        pool = by_bin[b]
        picks = np.array([rng.choice(pool, size=cnt, replace=False) for _ in range(n_null)])
        P0[picks, np.arange(n_null)[:, None]] = 1.0 / len(idx)
    return P0


def main() -> None:
    t0 = time.time()
    U = set(common.load_universe()["ensembl_id"])
    e = sg.edges()
    hubs = sg.hub_genes()
    cutoff = CUTOFF
    nodes, A, degree = sg.graph(e, cutoff, hubs)
    u_conn = int(nodes.isin(U).sum())
    if u_conn < MIN_U_CONNECTED:
        print(f"only {u_conn} U genes connected at s >= {cutoff}; using fallback {CUTOFF_FALLBACK}")
        cutoff = CUTOFF_FALLBACK
        nodes, A, degree = sg.graph(e, cutoff, hubs)
        u_conn = int(nodes.isin(U).sum())
    n = len(nodes)
    colsum = np.asarray(A.sum(axis=0)).ravel()
    W = (A @ sp.diags(1.0 / colsum)).tocsr()
    bins = pd.qcut(pd.Series(degree), N_BINS, labels=False, duplicates="drop").to_numpy()
    by_bin = {b: np.flatnonzero(bins == b) for b in np.unique(bins)}
    print(f"graph: cutoff {cutoff}, {n:,} genes ({u_conn:,} in U), {A.nnz // 2:,} edges, "
          f"{len(hubs & set(e.a) | hubs & set(e.b)):,} hub genes dropped ({time.time() - t0:.0f}s)", flush=True)

    out = pd.DataFrame({"ensembl_id": nodes, "degree": degree, "in_string": 1})
    rng = np.random.default_rng(RNG_SEED)
    summary = []
    for k, stage in SOURCES.items():
        df = common.read_result(stage)
        if df is None:
            out[f"z_{k}"] = np.nan
            summary.append({"source": k, "status": "main file missing"})
            continue
        seeds = df.loc[df["seed"] == 1, "ensembl_id"]
        idx = nodes.get_indexer(seeds)
        idx = idx[idx >= 0]
        p0 = np.zeros((n, 1))
        p0[idx, 0] = 1.0 / len(idx)
        p, it = rwr(W, p0)
        P0 = null_starts(bins, by_bin, idx, n, N_NULL, rng)
        Pn, itn = rwr(W, P0)
        mu, sd = Pn.mean(axis=1), Pn.std(axis=1, ddof=1)
        z = np.where(sd > 0, (p[:, 0] - mu) / np.where(sd > 0, sd, 1), np.nan)
        out[f"p_{k}"], out[f"z_{k}"] = p[:, 0], z
        rho = spearmanr(z, degree, nan_policy="omit").statistic
        top = out.assign(_z=z).nlargest(200, "_z")
        summary.append({"source": k, "seeds": int(len(seeds)), "seeds_in_graph": int(len(idx)),
                        "iterations": it, "null_iterations": itn,
                        "rho_z_degree": round(float(rho), 3),
                        "median_degree_top200_z": int(np.median(top.degree)),
                        "median_degree_all": int(np.median(degree))})
        print(summary[-1], f"({time.time() - t0:.0f}s)", flush=True)

    extra = pd.DataFrame({"ensembl_id": sorted(U - set(nodes)), "degree": 0, "in_string": 0})
    out = pd.concat([out, extra], ignore_index=True)
    out["symbol"] = common.ensembl_to_symbol(out["ensembl_id"]).fillna(out["ensembl_id"]).values
    cols = ["ensembl_id", "symbol", "degree", "in_string", "z_s1", "z_s2", "z_s4", "z_s5"]
    out = out[cols + [c for c in out.columns if c not in cols]]
    common.write_result(out, STAGE)

    s = pd.DataFrame(summary)
    (common.results_dir(STAGE) / "graph_summary.md").write_text(
        f"# results/network\n\nWritten by `python -m src.network.run` on {dt.datetime.now():%Y-%m-%d %H:%M} "
        f"({time.time() - t0:.0f}s).\n\n"
        f"- STRING v12 human, experimental + database channels, s = 1 − (1 − exp)(1 − db), **s ≥ {cutoff}**\n"
        f"- Graph: {n:,} genes ({u_conn:,} in U; U has {len(U):,}), {A.nnz // 2:,} edges; "
        f"ribosomal and respiratory-chain genes removed\n"
        f"- RWR restart {RESTART}; null: {N_NULL} degree-matched seed sets per source ({len(by_bin)} degree bins), "
        f"RNG seed {RNG_SEED}\n"
        f"- `network_z.csv`: {len(out):,} rows (graph genes + U genes not in the graph with in_string = 0 and blank z)\n\n"
        f"```\n{s.to_string(index=False)}\n```\n\n"
        "`rho_z_degree` near 0 means the z-scores no longer favour hubs; PLAN §9 checks the final "
        "evidence score against degree (ρ > 0.5 = hub bias remains).\n")
    print(s.to_string(index=False))


if __name__ == "__main__":
    main()

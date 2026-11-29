"""Weighted RWR over the evidence network, with degree-matched null correction.

Primary: top 5% node-weight seeds, proportional restart weights, restart=0.5, 1,000 nulls.
Sensitivity: restart 0.3/0.7 and seed fractions 2.5%/10%.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import spearmanr

from src import common

OUT = common.results_dir("network")
NODE_FILE = OUT / "evidence_network_nodes.csv"
EDGE_FILE = OUT / "evidence_network_edges.csv"
RESTART, SEED_FRACTION = 0.5, 0.05
N_NULL, N_BINS, RNG_SEED = 1000, 10, 20261129
TOL, MAX_IT = 1e-10, 200
CONFIGS = [("primary", 0.5, 0.05), ("restart_03", 0.3, 0.05), ("restart_07", 0.7, 0.05),
           ("seeds_025", 0.5, 0.025), ("seeds_10", 0.5, 0.10)]


def rwr(W, P0: np.ndarray, restart: float) -> tuple[np.ndarray, int]:
    p = P0.copy()
    for iteration in range(1, MAX_IT + 1):
        nxt = (1 - restart) * (W @ p) + restart * P0
        if np.abs(nxt - p).max() < TOL:
            return nxt, iteration
        p = nxt
    return p, MAX_IT


def graph(nodes: pd.DataFrame, edges: pd.DataFrame):
    connected = sorted(set(edges.source) | set(edges.target))
    ids = pd.Index(connected)
    i, j = ids.get_indexer(edges.source), ids.get_indexer(edges.target)
    A = sp.coo_matrix((np.r_[edges.string_score, edges.string_score],
                       (np.r_[i, j], np.r_[j, i])), shape=(len(ids), len(ids))).tocsr()
    degree = np.diff(A.indptr)
    W = (A @ sp.diags(1 / np.asarray(A.sum(axis=0)).ravel())).tocsr()
    return ids, W, degree


def null_starts(bins: np.ndarray, seed_idx: np.ndarray, seed_weights: np.ndarray,
                n: int, rng: np.random.Generator) -> np.ndarray:
    """Degree-matched random seeds retaining the observed restart-weight distribution."""
    P0 = np.zeros((n, N_NULL))
    for b in np.unique(bins[seed_idx]):
        observed = seed_weights[bins[seed_idx] == b]
        pool = np.flatnonzero(bins == b)
        picks = np.array([rng.choice(pool, len(observed), replace=False) for _ in range(N_NULL)])
        for k in range(N_NULL):
            P0[picks[k], k] = rng.permutation(observed)
    return P0


def run_one(ids: pd.Index, W, degree: np.ndarray, weights: pd.Series,
            restart: float, seed_fraction: float, rng: np.random.Generator):
    n_seed = math.ceil(len(ids) * seed_fraction)
    seed_idx = np.argsort(weights.to_numpy())[-n_seed:]
    seed_weights = weights.iloc[seed_idx].to_numpy()
    seed_weights = seed_weights / seed_weights.sum()
    p0 = np.zeros((len(ids), 1))
    p0[seed_idx, 0] = seed_weights
    bins = pd.qcut(pd.Series(degree), N_BINS, labels=False, duplicates="drop").to_numpy()
    null = null_starts(bins, seed_idx, seed_weights, len(ids), rng)
    scores, iterations = rwr(W, np.column_stack([p0, null]), restart)
    mu, sd = scores[:, 1:].mean(axis=1), scores[:, 1:].std(axis=1, ddof=1)
    z = np.divide(scores[:, 0] - mu, sd, out=np.full(len(ids), np.nan), where=sd > 0)
    return scores[:, 0], z, seed_idx, iterations


def build():
    if not NODE_FILE.exists() or not EDGE_FILE.exists():
        raise FileNotFoundError("build the evidence network before running RWR")
    nodes = pd.read_csv(NODE_FILE, dtype={"ensembl_id": str})
    edges = pd.read_csv(EDGE_FILE, dtype={"source": str, "target": str})
    ids, W, degree = graph(nodes, edges)
    weights = nodes.set_index("ensembl_id").loc[ids, "node_weight"]
    results, details = {}, []
    for offset, (name, restart, fraction) in enumerate(CONFIGS):
        p, z, seed_idx, iterations = run_one(
            ids, W, degree, weights, restart, fraction, np.random.default_rng(RNG_SEED + offset))
        results[name] = {"p": p, "z": z, "seeds": set(ids[seed_idx])}
        details.append({"run": name, "restart": restart, "seed_fraction": fraction,
                        "n_seeds": len(seed_idx), "iterations": iterations})
    out = nodes.set_index("ensembl_id")
    out["in_rwr_graph"] = out.index.isin(ids).astype(int)
    out["rwr_degree"] = pd.Series(degree, index=ids).reindex(out.index).fillna(0).astype(int)
    out["rwr_seed"] = out.index.isin(results["primary"]["seeds"]).astype(int)
    out["rwr_score"] = pd.Series(results["primary"]["p"], index=ids).reindex(out.index)
    for name in results:
        out[f"rwr_z_{name}"] = pd.Series(results[name]["z"], index=ids).reindex(out.index)
    return out.reset_index(), pd.DataFrame(details), results


def side_by_side(out: pd.DataFrame, n: int = 100) -> pd.DataFrame:
    """Top-n gene rankings for the primary and every sensitivity configuration."""
    ranked = {"rank": np.arange(1, n + 1)}
    for name, _, _ in CONFIGS:
        top = out.dropna(subset=[f"rwr_z_{name}"]).nlargest(n, f"rwr_z_{name}")
        ranked[f"{name}_gene"] = top.symbol.to_numpy()
        ranked[f"{name}_z"] = top[f"rwr_z_{name}"].to_numpy()
    return pd.DataFrame(ranked)


def main() -> None:
    out, details, results = build()
    primary = pd.Series(results["primary"]["z"])
    top = set(primary.nlargest(100).index)
    details["spearman_vs_primary"] = [
        spearmanr(primary, pd.Series(results[r]["z"]), nan_policy="omit").statistic for r in details.run]
    details["top100_overlap"] = [len(top & set(pd.Series(results[r]["z"]).nlargest(100).index))
                                  for r in details.run]
    out.to_csv(OUT / "evidence_rwr.csv", index=False)
    details.to_csv(OUT / "evidence_rwr_sensitivity.csv", index=False)
    side_by_side(out).to_csv(OUT / "evidence_rwr_rankings_side_by_side.csv", index=False)
    (OUT / "evidence_rwr_summary.md").write_text(
        "# Evidence-weighted RWR\n\n"
        f"Primary run: STRING edge weights; top {SEED_FRACTION:.0%} ({details.iloc[0].n_seeds:.0f}) node-weight "
        f"seeds; restart {RESTART}; {N_NULL:,} degree-matched weighted null sets; "
        f"tolerance {TOL}; maximum {MAX_IT} iterations; RNG seed {RNG_SEED}.\n\n"
        "`rwr_z_primary` is the degree-corrected primary result. Network-derived columns were not used "
        "to define seeds or restart weights.\n\n"
        f"```\n{details.to_string(index=False)}\n```\n")
    print(details.to_string(index=False))


if __name__ == "__main__":
    main()

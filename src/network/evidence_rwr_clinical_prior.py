"""Target-informed S5 RWR; deliberately not a held-out evaluation."""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import common
from src.network import evidence_network as EN
from src.network import evidence_rwr as ER
from src.network import evidence_rwr_s5 as S5

OUT = common.results_dir("network")
RNG_SEED = 20262179


def clinical_targets(dataset: pd.DataFrame) -> pd.DataFrame:
    symbol_to_id = dataset.drop_duplicates("symbol").set_index("symbol").ensembl_id
    labels = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    labels = labels[labels.label_positive].copy()
    labels["ensembl_id"] = labels.symbol.map(symbol_to_id)
    excluded = common.read_result("filters")
    removed = set(excluded.loc[excluded.action == "remove", "ensembl_id"])
    labels = labels[labels.ensembl_id.notna() & ~labels.ensembl_id.isin(removed)]
    table = common.read_result("ranking")
    return (labels[["ensembl_id", "symbol", "clin_score"]]
            .merge(table[["ensembl_id", "n_support", "rrf"]], on="ensembl_id", how="left")
            .fillna({"n_support": 0, "rrf": 0})
            .sort_values(["clin_score", "n_support", "rrf"], ascending=False).head(40))


def run_variant(nodes: pd.DataFrame, edges: pd.DataFrame, clinical: pd.DataFrame,
                components: list[str], suffix: str) -> pd.DataFrame:
    nodes["node_weight"] = nodes[components + ["weight_clinical"] * 4].mean(axis=1)
    ids, W, degree = ER.graph(nodes, edges)
    indexed = nodes.set_index("ensembl_id")
    old_n_null, ER.N_NULL = ER.N_NULL, 1000
    try:
        p, z, seed_idx, iterations = ER.run_one(
            ids, W, degree, indexed.loc[ids, "node_weight"], 0.5, 0.10, np.random.default_rng(RNG_SEED))
    finally:
        ER.N_NULL = old_n_null

    out = indexed.copy()
    out["in_rwr_graph"] = out.index.isin(ids).astype(int)
    out["rwr_degree"] = pd.Series(degree, index=ids).reindex(out.index).fillna(0).astype(int)
    out["rwr_seed"] = out.index.isin(ids[seed_idx]).astype(int)
    out["rwr_score"] = pd.Series(p, index=ids).reindex(out.index)
    out["rwr_z"] = pd.Series(z, index=ids).reindex(out.index)
    out.reset_index().to_csv(OUT / f"evidence_rwr_clinical_prior{suffix}.csv", index=False)
    top = out.dropna(subset=["rwr_z"]).nlargest(100, "rwr_z")
    pd.DataFrame({"rank": range(1, 101), "gene": top.symbol, "rwr_z": top.rwr_z}).to_csv(
        OUT / f"evidence_rwr_clinical_prior{suffix}_top100.csv", index=False)
    print(f"{suffix or '_combined_gf'}: iterations={iterations}; "
          f"known-prior hits@100={top.index.isin(clinical.ensembl_id).sum()}")
    return out


def main() -> None:
    dataset = S5.dataset_with_genetics()
    nodes = S5.nodes_for(dataset, S5.VARIANTS["with_gf"])
    nodes["weight_gf_combined"] = nodes[["weight_gf_fibro", "weight_gf_macrophage"]].mean(axis=1)
    clinical = clinical_targets(dataset)
    score = clinical.set_index("ensembl_id").clin_score
    nodes["weight_clinical"] = EN.positive_percentile(nodes.ensembl_id.map(score).fillna(0)).to_numpy()
    edges = pd.read_csv(OUT / "evidence_network_edges.csv", dtype={"source": str, "target": str})
    run_variant(nodes.copy(), edges, clinical,
                ["weight_de", "weight_s2", "weight_lr", "weight_genetic", "weight_gf_combined"], "")
    run_variant(nodes.copy(), edges, clinical,
                ["weight_de", "weight_s2", "weight_lr", "weight_genetic"], "_no_gf")


if __name__ == "__main__":
    main()

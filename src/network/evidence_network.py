"""Build the evidence-weighted STRING network from results/ranking/dataset_rwr.csv.

Edges remain STRING v12 experimental/database associations at the existing 0.7 cutoff. Node weights
are the equal mean of five 0-1 evidence percentiles: DE, S2, ligand-receptor, fibroblast Geneformer,
and ITGA4+ macrophage Geneformer. Network-derived rwr_score and net_degree are deliberately excluded.

Run: .venv/bin/python -m src.network.evidence_network
Writes: results/network/evidence_network_{nodes,edges}.csv and evidence_network_summary.md
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import common
from src.network import run as network_run
from src.network import string_graph as sg

OUT = common.results_dir("network")
DATASET = common.results_dir("ranking") / "dataset_rwr.csv"
COMPONENTS = ["weight_de", "weight_s2", "weight_lr", "weight_gf_fibro", "weight_gf_macrophage"]


def positive_percentile(values: pd.Series) -> pd.Series:
    """Rank positive evidence to 0-1 while keeping absent/non-positive evidence at zero."""
    x = pd.to_numeric(values, errors="coerce").fillna(0).clip(lower=0)
    out = pd.Series(0.0, index=x.index)
    hit = x > 0
    out.loc[hit] = x.loc[hit].rank(method="average", pct=True)
    return out


def node_table(dataset: pd.DataFrame) -> pd.DataFrame:
    required = {"ensembl_id", "symbol", "de_lfc_fibro", "de_p_fibro", "de_lfc_myeloid",
                "de_p_myeloid", "s2_score", "lr_score", "s3_z_fibro", "s3_z_macrophage",
                "filter_action", "filter_rule"}
    missing = sorted(required - set(dataset.columns))
    if missing:
        raise ValueError(f"dataset_rwr.csv missing columns: {missing}")
    hard_remove = dataset["filter_action"].fillna("").eq("remove")
    housekeeping = dataset["filter_rule"].fillna("").str.split(";").map(lambda rules: "housekeeping" in rules)
    excluded = hard_remove | housekeeping
    d = dataset.loc[~excluded].copy()
    fibro_de = (positive_percentile(d.de_lfc_fibro.abs()) + positive_percentile(d.de_p_fibro)) / 2
    myeloid_de = (positive_percentile(d.de_lfc_myeloid.abs()) + positive_percentile(d.de_p_myeloid)) / 2
    d["weight_de"] = np.maximum(fibro_de, myeloid_de)
    d["weight_s2"] = positive_percentile(d.s2_score)
    d["weight_lr"] = positive_percentile(d.lr_score)
    d["weight_gf_fibro"] = positive_percentile(d.s3_z_fibro)
    d["weight_gf_macrophage"] = positive_percentile(d.s3_z_macrophage)
    d["node_weight"] = d[COMPONENTS].mean(axis=1)
    return d[["ensembl_id", "symbol", "node_weight"] + COMPONENTS +
             ["filter_action", "filter_reason", "filter_rule"]].sort_values("ensembl_id")


def edge_table(nodes: pd.DataFrame) -> pd.DataFrame:
    e = sg.edges()
    e = e[(e.s >= network_run.CUTOFF) & ~e.a.isin(sg.hub_genes()) & ~e.b.isin(sg.hub_genes())]
    weights = nodes.set_index("ensembl_id")["node_weight"]
    e = e[e.a.isin(weights.index) & e.b.isin(weights.index)].copy()
    e["weighted_score"] = e.s * np.sqrt(e.a.map(weights) * e.b.map(weights))
    return e.rename(columns={"a": "source", "b": "target", "s": "string_score"})[
        ["source", "target", "string_score", "weighted_score"]].sort_values(["source", "target"])


def build() -> tuple[pd.DataFrame, pd.DataFrame]:
    if not DATASET.exists():
        raise FileNotFoundError(f"{DATASET.relative_to(common.ROOT)} missing: build ranking datasets first")
    nodes = node_table(pd.read_csv(DATASET, dtype={"ensembl_id": str}))
    edges = edge_table(nodes)
    return nodes, edges


def main() -> None:
    nodes, edges = build()
    connected = set(edges.source) | set(edges.target)
    isolated = len(set(nodes.ensembl_id) - connected)
    nodes.to_csv(OUT / "evidence_network_nodes.csv", index=False)
    edges.to_csv(OUT / "evidence_network_edges.csv", index=False)
    (OUT / "evidence_network_summary.md").write_text(
        "# Evidence-weighted STRING network\n\n"
        f"- Nodes: {len(nodes):,} genes after excluding hard `remove` genes and the explicit `housekeeping` rule\n"
        f"- Isolated nodes: {isolated:,} genes whose qualifying STRING links are only outside this dataset\n"
        f"- Edges: {len(edges):,} STRING v12 experimental/database associations at score >= {network_run.CUTOFF}\n"
        "- Node weight: equal mean of percentile(DE), percentile(S2), percentile(LR), "
        "positive-percentile(fibroblast Geneformer z), and positive-percentile(ITGA4+ macrophage Geneformer z)\n"
        "- DE: maximum of the fibroblast and myeloid context scores; each context is the mean percentile "
        "of absolute log2 fold-change and -log10 adjusted P\n"
        "- Excluded from node weights: `rwr_score`, `net_degree`, clinical labels and filter metadata\n"
        "- `weighted_score = string_score * sqrt(source_node_weight * target_node_weight)`; "
        "`string_score` remains the primary biological linkage\n")
    print(f"wrote {len(nodes):,} nodes and {len(edges):,} edges")


if __name__ == "__main__":
    main()

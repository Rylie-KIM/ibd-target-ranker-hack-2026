"""Matched RWR runs with Geneformer limited to 10%, without and with S5 genetics."""
from __future__ import annotations

import numpy as np
import pandas as pd

from src import common
from src.network import evidence_network as en
from src.network import evidence_rwr as er

OUT = common.results_dir("network")
GF_EACH = 0.05


def weights(nodes: pd.DataFrame) -> dict[str, pd.Series]:
    d = nodes.set_index("ensembl_id")
    no_s5 = (0.30 * d.weight_de + 0.30 * d.weight_s2 + 0.30 * d.weight_lr
             + GF_EACH * d.weight_gf_fibro + GF_EACH * d.weight_gf_macrophage)
    s5 = common.read_result("s5_genetics").drop_duplicates("ensembl_id").set_index("ensembl_id")["score"]
    s5_weight = en.positive_percentile(s5.reindex(d.index))
    with_s5 = (0.225 * d.weight_de + 0.225 * d.weight_s2 + 0.225 * d.weight_lr
               + 0.225 * s5_weight + GF_EACH * d.weight_gf_fibro + GF_EACH * d.weight_gf_macrophage)
    return {"no_s5": no_s5, "s5": with_s5}


def build() -> dict[str, pd.DataFrame]:
    nodes = pd.read_csv(er.NODE_FILE, dtype={"ensembl_id": str})
    edges = pd.read_csv(er.EDGE_FILE, dtype={"source": str, "target": str})
    ids, W, degree = er.graph(nodes, edges)
    results = {}
    for offset, (name, w) in enumerate(weights(nodes).items(), start=600):
        p, z, seed_idx, iterations = er.run_one(
            ids, W, degree, w.loc[ids], er.RESTART, er.SEED_FRACTION,
            np.random.default_rng(er.RNG_SEED + offset))
        out = nodes[["ensembl_id", "symbol"]].set_index("ensembl_id")
        out["node_weight"] = w
        out["rwr_degree"] = pd.Series(degree, index=ids).reindex(out.index).fillna(0).astype(int)
        out["rwr_seed"] = out.index.isin(ids[seed_idx]).astype(int)
        out["rwr_score"] = pd.Series(p, index=ids).reindex(out.index)
        out["rwr_z"] = pd.Series(z, index=ids).reindex(out.index)
        out.attrs.update(iterations=iterations, n_seeds=len(seed_idx))
        results[name] = out.reset_index()
    return results


def main() -> None:
    for name, out in build().items():
        directory = OUT / f"evidence_rwr_{name}"
        directory.mkdir(parents=True, exist_ok=True)
        out.to_csv(directory / "evidence_rwr.csv", index=False)
        top = out.nlargest(100, "rwr_z")[["symbol", "rwr_z"]].reset_index(drop=True)
        top.insert(0, "rank", np.arange(1, len(top) + 1))
        top.to_csv(directory / "top100.csv", index=False)
        (directory / "README.md").write_text(
            f"# Low-Geneformer RWR: {name}\n\n"
            "Geneformer total weight: 10% (5% fibroblast, 5% macrophage). "
            + ("DE/S2/LR: 30% each; no genetics input.\n" if name == "no_s5" else
               "DE/S2/LR/Open Targets S5 genetics: 22.5% each. Do not evaluate this run on Open Targets genetics.\n")
            + f"Primary parameters: restart 0.5, top-5% seeds, 1,000 degree-matched nulls; "
              f"seeds {out.attrs['n_seeds']}, iterations {out.attrs['iterations']}.\n")
        print(name, top.head(20).symbol.tolist())


if __name__ == "__main__":
    main()

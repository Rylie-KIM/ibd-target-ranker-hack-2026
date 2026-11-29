"""Dae's evidence-weighted RWR with S5 genetics added as a node weight (separate experiment).

Same method and parameters as src/network/evidence_network.py + evidence_rwr.py (Dae, primary run):
  STRING v12 experimental/database edges, score >= 0.7; top 5% node-weight seeds; restart 0.5;
  1,000 degree-matched null runs; 10 degree bins; RNG seed 20261129; tolerance 1e-10, max 200
  iterations; genes ranked by the null-corrected RWR z. Sensitivity: restart 0.3/0.7, seeds 2.5%/10%.
Only change: an `ot_genetic_score` column (Open Targets genetic association, max of IBD and Crohn's =
S5 `score`, 0 when absent) is added to a copy of dataset_rwr, and its positive percentile
`weight_genetic` joins the equal-mean node weight.

Two variants:
  with_gf   DE + S2 + LR + Geneformer fibroblast + Geneformer macrophage + genetics (Dae's primary + S5)
  no_gf     DE + S2 + LR + genetics (Geneformer left out: S3 is annotation only, PLAN §4 S3c)

Reads   results/ranking/dataset_rwr.csv, results/s5_genetics/s5_genetics.csv, STRING (via src/network)
Writes  results/network/evidence_rwr_s5/ only (never Dae's files in results/network/):
          dataset_rwr_with_genetics.csv
          <variant>/evidence_rwr.csv, evidence_rwr_sensitivity.csv, evidence_rwr_rankings_side_by_side.csv
          summary.md (parameters, both variants, evaluation against held-out S6 and Submission 3)

Run from the repo root:  .venv/bin/python -m src.network.evidence_rwr_s5
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from src import common
from src.network import evidence_network as EN
from src.network import evidence_rwr as ER

OUT = common.results_dir("network") / "evidence_rwr_s5"
BASE = ["weight_de", "weight_s2", "weight_lr"]
GF = ["weight_gf_fibro", "weight_gf_macrophage"]
VARIANTS = {"with_gf": BASE + GF + ["weight_genetic"], "no_gf": BASE + ["weight_genetic"]}
ISG = r"^(GBP\d|MX[12]|OAS[123L]|ISG\d+|IFI[T]?\d*|IFIT\d|PARP9|PARP14|DTX3L|STAT1|IRF[179]|HERC[56]|RSAD2|XAF1|SAMD9L?|EPSTI1|BST2|USP18|TRIM22|PLSCR1)"


def dataset_with_genetics() -> pd.DataFrame:
    d = pd.read_csv(EN.DATASET, dtype={"ensembl_id": str})
    s5 = common.read_result("s5_genetics").drop_duplicates("ensembl_id").set_index("ensembl_id")["score"]
    d["ot_genetic_score"] = d["ensembl_id"].map(s5).fillna(0.0)
    return d


def nodes_for(d: pd.DataFrame, components: list[str]) -> pd.DataFrame:
    """Dae's node table (same DE/S2/LR/Geneformer weights and filter rule) plus weight_genetic."""
    EN.COMPONENTS = BASE + GF  # node_table computes every weight; node_weight is recomputed below
    nodes = EN.node_table(d)
    g = d.set_index("ensembl_id")["ot_genetic_score"]
    nodes["ot_genetic_score"] = nodes["ensembl_id"].map(g).fillna(0.0)
    nodes["weight_genetic"] = EN.positive_percentile(nodes["ot_genetic_score"]).to_numpy()
    nodes["node_weight"] = nodes[components].mean(axis=1)
    return nodes


def run_variant(d: pd.DataFrame, name: str, components: list[str]) -> pd.DataFrame:
    """ER.build() on this variant's nodes; writes into OUT/<name>/."""
    nodes = nodes_for(d, components)
    edges = EN.edge_table(nodes)
    ids, W, degree = ER.graph(nodes, edges)
    weights = nodes.set_index("ensembl_id").loc[ids, "node_weight"]
    results, details = {}, []
    for offset, (run, restart, fraction) in enumerate(ER.CONFIGS):
        p, z, seed_idx, iterations = ER.run_one(
            ids, W, degree, weights, restart, fraction, np.random.default_rng(ER.RNG_SEED + offset))
        results[run] = {"p": p, "z": z, "seeds": set(ids[seed_idx])}
        details.append({"run": run, "restart": restart, "seed_fraction": fraction,
                        "n_seeds": len(seed_idx), "iterations": iterations})
    out = nodes.set_index("ensembl_id")
    out["in_rwr_graph"] = out.index.isin(ids).astype(int)
    out["rwr_degree"] = pd.Series(degree, index=ids).reindex(out.index).fillna(0).astype(int)
    out["rwr_seed"] = out.index.isin(results["primary"]["seeds"]).astype(int)
    out["rwr_score"] = pd.Series(results["primary"]["p"], index=ids).reindex(out.index)
    for run in results:
        out[f"rwr_z_{run}"] = pd.Series(results[run]["z"], index=ids).reindex(out.index)
    out = out.reset_index()
    details = pd.DataFrame(details)
    primary = pd.Series(results["primary"]["z"])
    top = set(primary.nlargest(100).index)
    details["spearman_vs_primary"] = [spearmanr(primary, pd.Series(results[r]["z"]), nan_policy="omit").statistic
                                      for r in details.run]
    details["top100_overlap"] = [len(top & set(pd.Series(results[r]["z"]).nlargest(100).index)) for r in details.run]
    folder = OUT / name
    folder.mkdir(parents=True, exist_ok=True)
    out.to_csv(folder / "evidence_rwr.csv", index=False)
    details.to_csv(folder / "evidence_rwr_sensitivity.csv", index=False)
    ER.side_by_side(out).to_csv(folder / "evidence_rwr_rankings_side_by_side.csv", index=False)
    out.attrs["details"] = details
    return out


def evaluate(orders: dict[str, list[str]]) -> pd.DataFrame:
    """Held-out S6 test and proxies, as in src/eval/run.py (labels never used above)."""
    from src.eval.run import score, de_baseline
    lab = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    lab = lab[lab["label_positive"] == True]
    lab = lab.assign(ensembl_id=common.symbol_to_ensembl(lab["symbol"]).values).dropna(subset=["ensembl_id"])
    pos = set(lab["ensembl_id"]); groups = dict(zip(lab["ensembl_id"], lab["mechanism_group"]))
    ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
    gen = ot[["IBD_genetic_association", "Crohn_genetic_association"]].max(axis=1)
    broad = pos | set(ot.loc[(gen >= 0.5) | (ot["IBD_animal_model"].fillna(0) >= 0.5), "ensembl_id"])
    sym = common.load_universe().set_index("ensembl_id")["symbol"]
    base100 = set(de_baseline()[:100])
    sub3 = orders.get("Submission 3 (PLAN §6.1)", [])[:100]
    rows = []
    for name, o in orders.items():
        a = score(o, pos, groups); top = o[:100]
        rows.append({"ranking": name, "S6 hits@100": a["hits@100"], "S6 hits@300": a["hits@300"],
                     "S6 groups@100": a["groups@100"], "S6 median rank": a["median_rank"],
                     "broad proxy hits@100": score(o, broad, groups)["hits@100"],
                     "interferon-response genes@100": int(sym.reindex(top).fillna("").str.match(ISG).sum()),
                     "overlap DE baseline": len(set(top) & base100),
                     "overlap Submission 3": len(set(top) & set(sub3))})
    return pd.DataFrame(rows)


def main() -> None:
    from src.eval.run import md_table
    from src.ranking.run import evidence_table
    OUT.mkdir(parents=True, exist_ok=True)
    d = dataset_with_genetics()
    d.to_csv(OUT / "dataset_rwr_with_genetics.csv", index=False)
    orders, seeds_in_top = {}, {}
    for name, comp in VARIANTS.items():
        out = run_variant(d, name, comp)
        g = out[out["in_rwr_graph"] == 1].sort_values("rwr_z_primary", ascending=False)
        orders[f"Dae RWR + S5, {name}"] = g["ensembl_id"].tolist()
        seeds_in_top[name] = int(g.head(100)["rwr_seed"].sum())
        print(f"{name}: done; seeds in top 100 = {seeds_in_top[name]}")
    dae = pd.read_csv(common.results_dir("network") / "evidence_rwr.csv", dtype={"ensembl_id": str})
    orders["Dae RWR as on main (no S5, with GF)"] = (
        dae[dae["in_rwr_graph"] == 1].sort_values("rwr_z_primary", ascending=False)["ensembl_id"].tolist())
    orders["Submission 3 (PLAN §6.1)"] = evidence_table(network=True)["ensembl_id"].tolist()
    res = evaluate(orders)
    sym = common.load_universe().set_index("ensembl_id")["symbol"]
    tops = "\n".join(f"- {k}: {', '.join(sym.reindex(v[:20]).fillna('?'))}" for k, v in orders.items())
    (OUT / "summary.md").write_text(
        "# Dae's evidence RWR + S5 genetics (separate experiment)\n\n"
        "Code: `src/network/evidence_rwr_s5.py`. Dae's files in `results/network/` are not touched.\n\n"
        "**Parameters (Dae's primary, unchanged):** STRING v12 experimental/database edges, score >= 0.7; "
        "top 5% weighted seeds; restart 0.5; 1,000 degree-matched null runs; 10 degree bins; RNG seed 20261129; "
        "tolerance 1e-10, max 200 iterations; ranked by null-corrected RWR z. Removed and demoted genes are "
        "excluded before the walk (as in `dataset_rwr.csv` on main).\n\n"
        "**Change:** `ot_genetic_score` (Open Targets genetic association, max of IBD and Crohn's = S5 `score`; "
        "0 when absent) added to `dataset_rwr_with_genetics.csv`; its positive percentile `weight_genetic` joins "
        "the equal-mean node weight.\n\n"
        "| Variant | Node weight = equal mean of | Seeds in top 100 |\n|---|---|---|\n"
        f"| `with_gf` | DE, S2, LR, Geneformer fibroblast, Geneformer macrophage, genetics | {seeds_in_top['with_gf']} |\n"
        f"| `no_gf` | DE, S2, LR, genetics | {seeds_in_top['no_gf']} |\n\n"
        "## Evaluation (S6 held out of every input; same metrics as `results/eval/eval.md`)\n\n"
        f"{md_table(res)}\n\n## Top 20\n\n{tops}\n\n"
        "## Sensitivity (top-100 overlap with primary)\n\n"
        + "\n".join(f"- {name}: " + ", ".join(
            f"{r.run} {r.top100_overlap}" for r in pd.read_csv(OUT / name / "evidence_rwr_sensitivity.csv").itertuples())
            for name in VARIANTS) + "\n")
    print(md_table(res))


if __name__ == "__main__":
    main()

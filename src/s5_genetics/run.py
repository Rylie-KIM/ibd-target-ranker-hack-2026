"""Stage `s5_genetics` (PLAN §4 S5). Owner: Batuhan.

Reads   results/opentargets/ibd_gene_evidence.csv (Open Targets 26.09)
Writes  results/s5_genetics/s5_genetics.csv

Score = max(IBD_genetic_association, Crohn_genetic_association): genetic evidence only, never the
`*_overall` score (it contains drug data). Seeds = top 150 genes in U by score.

Run from the repo root:  .venv/bin/python -m src.s5_genetics.run
"""
import pandas as pd

from src import common

N_SEEDS = 150


def main() -> None:
    ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
    ot["score"] = ot[["IBD_genetic_association", "Crohn_genetic_association"]].max(axis=1)
    ot = ot[ot["score"] > 0].copy()
    ot["ensembl_id"] = common.clean_ensembl(ot["ensembl_id"])
    ot = ot.sort_values("score", ascending=False).drop_duplicates("ensembl_id")
    u = set(common.load_universe()["ensembl_id"])
    seeds = ot.loc[ot["ensembl_id"].isin(u), "ensembl_id"].head(N_SEEDS)
    ot["seed"] = ot["ensembl_id"].isin(seeds).astype(int)
    ot["direction"] = "none"
    ot["context"] = "Open Targets genetic association (max of IBD, Crohn's)"
    common.write_result(ot[common.SOURCE_COLS], "s5_genetics")
    print(f"genes with genetic evidence: {len(ot):,}; seeds: {ot.seed.sum()}; top 10:",
          ", ".join(ot["symbol"].head(10)))


if __name__ == "__main__":
    main()

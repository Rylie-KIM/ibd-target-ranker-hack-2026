"""Split the atlas genes three ways to run the Geneformer knockouts, then join the results back.

The split exists only to share out the Helical runs. After everyone has run their block, `--merge`
joins the three result files into one table, and that table is what S3 uses (PLAN §4 S3).

How genes are shared out: all 33,538 genes of the IBDverse atlas, in the atlas's own gene order,
cut into three consecutive blocks (Pat, Dae, Batuhan). Block sizes differ by at most one gene.
Every gene is in exactly one block, and the split is identical every time.

Each list has `atlas_position` (1-based position in the h5ad), `ensembl_id` and `symbol`. `symbol`
is the name exactly as in the h5ad (`var_names`, so duplicates keep their "-1" suffix, e.g. RGS5-1),
because that is the name the knockout has to match.

Run from the repo root:
    python -m src.s3_geneformer.split_genes            # write the three gene lists (needs the atlas)
    python -m src.s3_geneformer.split_genes --merge    # join everyone's results into one file

Reads   data/IBDverse_TI_atlas_300k_cells.h5ad (gene order and IDs only, via common.atlas_genes)
Writes  results/s3_geneformer/split/genes_<person>.csv      one gene list per person
        results/s3_geneformer/split/README.md               who has what
With --merge:
Reads   results/s3_geneformer/split/results_<person>.csv    each person's Geneformer output
Writes  results/s3_geneformer/split/merged_results.csv
"""
from __future__ import annotations

import argparse
import sys

import pandas as pd

from src.common import ROOT, atlas_genes

PEOPLE = ["pat", "dae", "batuhan"]  # block order: first, middle, last
OUT = ROOT / "results" / "s3_geneformer" / "split"


def split(genes: pd.DataFrame) -> pd.DataFrame:
    """Return the atlas genes with `atlas_position` and an `owner` column, in consecutive blocks."""
    g = genes.reset_index(drop=True).copy()
    if g["ensembl_id"].duplicated().any():
        raise ValueError("atlas has duplicated ensembl_id values; the split needs one row per gene")
    g.insert(0, "atlas_position", range(1, len(g) + 1))
    n, k = len(g), len(PEOPLE)
    sizes = [n // k + (1 if i < n % k else 0) for i in range(k)]  # first blocks take the remainder
    g["owner"] = [p for p, size in zip(PEOPLE, sizes) for _ in range(size)]
    return g


def check(assigned: pd.DataFrame, n_genes: int) -> None:
    """Fail loudly if any gene is missing, duplicated or owned twice."""
    if len(assigned) != n_genes or assigned["ensembl_id"].duplicated().any():
        raise AssertionError("split does not cover every atlas gene exactly once")
    if assigned["owner"].isna().any():
        raise AssertionError("some genes were not given to anyone")


def write_lists(assigned: pd.DataFrame) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for p in PEOPLE:
        sub = assigned.loc[assigned["owner"] == p, ["atlas_position", "ensembl_id", "symbol"]]
        sub.to_csv(OUT / f"genes_{p}.csv", index=False)
        rows.append((p, sub))
        print(f"{p:8s} {len(sub):>6,} genes -> {OUT / f'genes_{p}.csv'}")
    total = len(assigned)
    lines = [
        "# Geneformer gene split",
        "",
        f"All {total:,} genes in the IBDverse atlas, in the atlas's own gene order, cut into three "
        "consecutive blocks. Every gene is in exactly one file.",
        "",
        "| Person | File | Atlas positions | Genes | First gene | Last gene |",
        "|---|---|---|---:|---|---|",
    ]
    for p, sub in rows:
        lo, hi = sub["atlas_position"].iloc[0], sub["atlas_position"].iloc[-1]
        lines.append(
            f"| {p.capitalize()} | `genes_{p}.csv` | {lo:,}–{hi:,} | {len(sub):,} | "
            f"{sub['symbol'].iloc[0]} | {sub['symbol'].iloc[-1]} |"
        )
    lines.append(f"| **Total** | | 1–{total:,} | **{total:,}** | | |")
    (OUT / "README.md").write_text("\n".join(lines) + "\n")


def merge() -> None:
    """Join results_<person>.csv into merged_results.csv, checking it matches the split."""
    frames = []
    for p in PEOPLE:
        genes = pd.read_csv(OUT / f"genes_{p}.csv", dtype={"ensembl_id": str})
        f = OUT / f"results_{p}.csv"
        if not f.exists():
            sys.exit(f"missing {f}: {p} has not handed back results yet")
        res = pd.read_csv(f, dtype={"ensembl_id": str})
        extra = set(res["ensembl_id"]) - set(genes["ensembl_id"])
        if extra:
            sys.exit(f"{p}'s results contain {len(extra)} genes that are not on {p}'s list")
        not_done = set(genes["ensembl_id"]) - set(res["ensembl_id"])
        if not_done:
            print(f"warning: {p} has no result for {len(not_done)} of their genes")
        frames.append(res.assign(run_by=p))
    merged = pd.concat(frames, ignore_index=True)
    if merged["ensembl_id"].duplicated().any():
        sys.exit("the same gene appears in two people's results")
    merged.to_csv(OUT / "merged_results.csv", index=False)
    print(f"merged {len(merged):,} genes -> {OUT / 'merged_results.csv'}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--merge", action="store_true", help="join everyone's results instead of splitting")
    args = ap.parse_args()
    if args.merge:
        merge()
        return
    genes = atlas_genes()[["ensembl_id", "var_name"]].rename(columns={"var_name": "symbol"})
    assigned = split(genes)
    check(assigned, len(genes))
    write_lists(assigned)


if __name__ == "__main__":
    main()

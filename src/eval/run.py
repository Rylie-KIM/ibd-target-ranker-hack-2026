"""Stage `eval` (PLAN §7 held-out test and §9 checks). Owner: Batuhan.

Reads   results/ranking/gene_table.csv, results/submissions/submission_<n>.csv, results/de/ (DE baseline
        replica), results/labels/ibd_target_labels.csv, results/opentargets/ibd_gene_evidence.csv
Writes  results/eval/eval.md

Known targets are never inputs to the evidence ranking, so its recovery of them is a fair test.
The final list contains the clinical block by construction, so its recovery of S6 positives is not a test.

Run from the repo root:  .venv/bin/python -m src.eval.run [submission number, default 1]
"""
import sys
import numpy as np
import pandas as pd

from src import common
from src.ranking.run import evidence_table

FOCUS = ["fibro", "macro_CD163lo", "macro_CD163hi", "macro_ITGA4", "mono_S100A8"]


def de_baseline() -> list:
    """Replica of a plain DE baseline: up-regulated genes, inflamed vs healthy, ranked by best padj; no filters."""
    best = {}
    for s in FOCUS:
        d = pd.read_csv(common.DE_FIRST_PASS / f"de_{s}_infl_vs_healthy_all.csv", index_col=0)
        d = d[(d["log2FoldChange"] > 0) & d["padj"].notna()]
        for g, p in d["padj"].items():
            best[g] = min(p, best.get(g, 1.0))
    sym = pd.Series(best).sort_values()
    return common.symbol_to_ensembl(sym.index).dropna().drop_duplicates().tolist()


def score(order: list, pos: set, groups: dict, n=100) -> dict:
    top = order[:n]
    hits = [g for g in top if g in pos]
    rank = {g: i + 1 for i, g in enumerate(order)}
    ranks = [rank.get(g, len(order) + 1) for g in pos]
    return {"hits@100": len(hits), "hits@300": sum(g in pos for g in order[:300]),
            "groups@100": len({groups.get(g) for g in hits if groups.get(g)}),
            "median_rank": int(np.median(ranks))}


def main() -> None:
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    lab = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    lab = lab[lab["label_positive"] == True]
    lab = lab.assign(ensembl_id=common.symbol_to_ensembl(lab["symbol"]).values).dropna(subset=["ensembl_id"])
    pos = set(lab["ensembl_id"]); groups = dict(zip(lab["ensembl_id"], lab["mechanism_group"]))
    ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
    gen = ot[["IBD_genetic_association", "Crohn_genetic_association"]].max(axis=1)
    animal = ot["IBD_animal_model"].fillna(0)
    broad = pos | set(ot.loc[(gen >= 0.5) | (animal >= 0.5), "ensembl_id"])
    no_gen = pos | set(ot.loc[animal >= 0.5, "ensembl_id"])

    gt = pd.read_csv(common.results_dir("ranking") / "gene_table.csv", dtype={"ensembl_id": str})
    ev = gt.sort_values("evidence_rank")["ensembl_id"].tolist()
    t = evidence_table()
    cands = {"DE baseline replica (no filters)": de_baseline()}
    for k in t.attrs["sources"]:
        cands[f"{k} alone"] = t.sort_values(f"s_{k}", ascending=False)["ensembl_id"].tolist()
    atlas = [k for k in t.attrs["sources"] if k != "s5_genetics"]
    tc = evidence_table(atlas)
    cands[f"ranking C, atlas only ({'+'.join(atlas)})"] = tc["ensembl_id"].tolist()
    cands["evidence count + RRF (default, no clinical block)"] = ev
    cands["FINAL list L (clinical block + evidence)"] = gt.sort_values("rank_L")["ensembl_id"].tolist()

    rows = []
    for name, order in cands.items():
        a = score(order, pos, groups); b = score(order, broad, groups); c = score(order, no_gen, groups)
        rows.append({"ranking": name, "S6 hits@100": a["hits@100"], "S6 hits@300": a["hits@300"],
                     "S6 groups@100": a["groups@100"], "S6 median rank": a["median_rank"],
                     "broad proxy hits@100": b["hits@100"], "proxy w/o genetics hits@100": c["hits@100"]})
    res = pd.DataFrame(rows)

    sym = dict(zip(gt["ensembl_id"], gt["symbol"]))
    sub = pd.read_csv(common.results_dir("submissions") / f"submission_{n}.csv")
    clin = set(gt.loc[gt["block"] == "clinical", "symbol"])
    must = ["TNF", "IL23A", "IL12B", "ITGA4", "ITGB7", "JAK1", "TYK2", "S1PR1", "TNFSF15"]
    erank = dict(zip(gt["symbol"], gt["evidence_rank"]))
    watch = ["OSM", "IL23R", "NOD2", "OSMR", "IL1B", "MADCAM1"]
    base100 = set(cands["DE baseline replica (no filters)"][:100])
    overlap = len(base100 & set(gt.sort_values("rank_L")["ensembl_id"].head(100)))

    md = [f"# Evaluation, submission {n}", "",
          f"Sources used: {', '.join(t.attrs['sources'])} (S2, S3, network not available yet).",
          f"Positives: {len(pos)} S6 genes in {len(set(groups.values()))} mechanism groups. "
          f"Broad proxy for the hidden list: S6 + Open Targets genetic or animal-model score >= 0.5 ({len(broad)} genes; "
          f"its genetic part overlaps S5, so S5-based rankings are flattered). Proxy without genetics: {len(no_gen)} genes.", "",
          res.to_markdown(index=False), "",
          "## §9 checks", "",
          f"- 100 unique genes, header rank,gene: {len(sub) == 100 and sub['gene'].is_unique and list(sub.columns) == ['rank', 'gene']}",
          f"- Clinical block has the expected targets: missing = {[g for g in must if g not in clin] or 'none'}",
          f"- Evidence rank of watch genes: " + ", ".join(f"{g} {int(erank[g]) if g in erank and pd.notna(erank[g]) else 'not in U'}" for g in watch),
          f"- Top-100 overlap with the DE baseline replica: {overlap}/100"]
    out = common.results_dir("eval") / "eval.md"
    out.write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()

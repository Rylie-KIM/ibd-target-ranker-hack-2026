"""Stage `eval` (PLAN §7 held-out test and §9 checks). Owner: Batuhan.

Reads   results/submissions/submission_{1,2,3}.csv, every stage's main file (via src.ranking.run),
        results/network/network_z.csv (degree), results/de/ (DE baseline replica),
        results/labels/ibd_target_labels.csv, results/opentargets/ibd_gene_evidence.csv
Writes  results/eval/eval.md (all submissions side by side)

Known targets (S6) are never inputs to the evidence ranking, so its recovery of them is a fair test.
Submission 1 placed a clinical block first, so its recovery of S6 positives is not a test.
Submission 2 = evidence ranking on direct scores (`src.ranking.run --direct`); Submission 3 = the same
with network z (PLAN §6.1, the default).

Run from the repo root:  .venv/bin/python -m src.eval.run
"""
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from src import common
from src.ranking.run import evidence_table, SOURCES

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


def md_table(df: pd.DataFrame) -> str:
    """Markdown table without the optional `tabulate` dependency."""
    rows = [list(df.columns)] + df.astype(str).values.tolist()
    return "\n".join(["| " + " | ".join(map(str, r)) + " |" for r in rows[:1]] + ["|" + "---|" * len(df.columns)]
                     + ["| " + " | ".join(r) + " |" for r in rows[1:]])


def main() -> None:
    lab = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    lab = lab[lab["label_positive"] == True]
    lab = lab.assign(ensembl_id=common.symbol_to_ensembl(lab["symbol"]).values).dropna(subset=["ensembl_id"])
    pos = set(lab["ensembl_id"]); groups = dict(zip(lab["ensembl_id"], lab["mechanism_group"]))
    ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
    gen = ot[["IBD_genetic_association", "Crohn_genetic_association"]].max(axis=1)
    animal = ot["IBD_animal_model"].fillna(0)
    broad = pos | set(ot.loc[(gen >= 0.5) | (animal >= 0.5), "ensembl_id"])
    no_gen = pos | set(ot.loc[animal >= 0.5, "ensembl_id"])

    ex = common.read_result("filters")
    removed = set(ex.loc[ex["action"] == "remove", "ensembl_id"])
    nz = common.read_result("network").drop_duplicates("ensembl_id").set_index("ensembl_id")
    U = common.load_universe()["ensembl_id"]
    deg = nz["degree"].reindex(U).fillna(0)
    t2, t3 = evidence_table(network=False), evidence_table(network=True)
    full = {2: t2, 3: t3}

    cands = {"DE baseline replica (no filters)": de_baseline(),
             "degree only (STRING connections)": deg[~deg.index.isin(removed)].sort_values(ascending=False).index.tolist()}
    for k in t2.attrs["sources"]:
        cands[f"{k} alone (direct)"] = t2.sort_values(f"s_{k}", ascending=False)["ensembl_id"].tolist()
    atlas = [k for k in t2.attrs["sources"] if k != "s5_genetics"]
    cands["ranking C, atlas only, direct"] = evidence_table(atlas, network=False)["ensembl_id"].tolist()
    cands["ranking C, atlas only, network z"] = evidence_table(atlas, network=True)["ensembl_id"].tolist()
    cands["**Submission 2**: evidence count, direct scores"] = t2["ensembl_id"].tolist()
    cands["**Submission 3**: evidence count, network z (PLAN 6.1)"] = t3["ensembl_id"].tolist()

    subs = {}
    for n in (1, 2, 3):
        f = common.results_dir("submissions") / f"submission_{n}.csv"
        if f.exists():
            subs[n] = pd.read_csv(f)
    if 1 in subs:
        cands["Submission 1 list (clinical block, not a test; top 100 only)"] = (
            common.symbol_to_ensembl(subs[1]["gene"]).dropna().tolist())

    rows = []
    for name, order in cands.items():
        a = score(order, pos, groups); b = score(order, broad, groups); c = score(order, no_gen, groups)
        rows.append({"ranking": name, "S6 hits@100": a["hits@100"], "S6 hits@300": a["hits@300"] if len(order) > 100 else "-",
                     "S6 groups@100": a["groups@100"], "S6 median rank": a["median_rank"] if len(order) > 100 else "-",
                     "broad proxy hits@100": b["hits@100"], "proxy w/o genetics hits@100": c["hits@100"]})
    res = pd.DataFrame(rows)

    base100 = set(cands["DE baseline replica (no filters)"][:100])
    must = ["TNF", "IL23A", "IL12B", "ITGA4", "ITGB7", "JAK1", "TYK2", "S1PR1", "TNFSF15"]
    watch = ["OSM", "IL23R", "NOD2", "OSMR", "IL1B", "MADCAM1"]
    md = ["# Evaluation: submissions 1, 2 and 3", "",
          f"Positives: {len(pos)} S6 genes in {len(set(groups.values()))} mechanism groups, held out of every input. "
          f"Broad proxy for the hidden list: S6 + Open Targets genetic or animal-model score >= 0.5 ({len(broad)} genes; "
          f"its genetic part overlaps S5, so S5-based rankings are flattered). Proxy without genetics: {len(no_gen)} genes.",
          f"Sources: {', '.join(t2.attrs['sources'])}; S3 is annotation only (blank `score`, supports no gene). "
          f"Network z (Submission 3) for: {', '.join(t3.attrs['network'])}. Diversity cap not applied (no mechanisms.csv).", "",
          md_table(res), "", "## §9 checks", ""]
    for n, sub in subs.items():
        ids = common.symbol_to_ensembl(sub["gene"])
        md += [f"### Submission {n}" + (" (clinical block first; submitted Saturday)" if n == 1 else ""), "",
               f"- 100 unique genes, header rank,gene, ranks 1-100: "
               f"{len(sub) == 100 and sub['gene'].is_unique and list(sub.columns) == ['rank', 'gene'] and sub['rank'].tolist() == list(range(1, 101))}",
               f"- Genes the filters remove: {int(ids.isin(removed).sum())}",
               f"- Top-100 overlap with the DE baseline replica: {len(base100 & set(ids.dropna()))}/100"]
        if n in subs and n != 1 and 1 in subs:
            md.append(f"- Top-100 overlap with Submission 1: {len(set(sub['gene']) & set(subs[1]['gene']))}/100")
        if n == 3 and 2 in subs:
            md.append(f"- Top-100 overlap with Submission 2: {len(set(sub['gene']) & set(subs[2]['gene']))}/100")
        if n in full:
            t = full[n]
            x = t.set_index("ensembl_id"); d = nz["degree"].reindex(x.index); m = d.notna()
            rank = dict(zip(t["symbol"], t["evidence_rank"]))
            loo = []
            for k in [s for s in t.attrs["sources"] if s != "s3_geneformer"]:
                tk = evidence_table([s for s in SOURCES if s != k], network=(n == 3))
                loo.append(f"{k} {100 - len(set(tk['ensembl_id'][:100]) & set(t['ensembl_id'][:100]))}")
            md += [f"- Spearman rho(RRF, STRING degree): {spearmanr(x['rrf'][m], d[m]).correlation:.2f} (> 0.5 = hub bias)",
                   f"- Supporting sources in the top 100: {t.head(100)['n_support'].value_counts().sort_index().to_dict()}",
                   f"- Leave one source out, top-100 genes changed: {', '.join(loo)}",
                   f"- Evidence rank of key targets: " + ", ".join(f"{g} {rank.get(g, 'not in U')}" for g in must),
                   f"- Evidence rank of watch genes: " + ", ".join(f"{g} {rank.get(g, 'not in U')}" for g in watch),
                   f"- CCL2 (example target): rank {rank.get('CCL2')}"]
        md.append("")
    out = common.results_dir("eval") / "eval.md"
    out.write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()

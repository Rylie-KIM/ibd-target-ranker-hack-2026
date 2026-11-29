"""Stage `filters` (PLAN §8 "avoiding certain genes"). Owner: Seoyeon.

Marks atlas genes that must not be ranked (remove) or whose evidence is suspect (demote: the
ranking takes one supporting source away, PLAN §6.1). Every row carries its reason.

Reads   atlas gene list (common.atlas_genes(): 33,538 genes)
        external/filters/hgnc_genes.tsv                      HGNC: locus group/type, gene groups
        external/filters/van_den_brink_2017_dissociation_genes.txt
        external/filters/regev_lab_cell_cycle_genes.txt     (Tirosh et al. 2016, 97 genes)
        external/filters/CRISPRInferredCommonEssentials.csv  DepMap 26Q3 common essentials (2,263 genes)
        external/filters/hart_CEGv2.txt                      Hart CEGv2, fallback if the DepMap file is missing
        results/labels/ibd_target_labels.csv                 S6 positives: REPORT ONLY (never used to decide; 28 Nov)
        results/s5_genetics/s5_genetics.csv if present, else results/opentargets/ibd_gene_evidence.csv
Writes  results/filters/exclusions.csv   ensembl_id, symbol, action (remove/demote), reason, rule
        results/filters/README.md        run summary

Remove (PLAN §8): non-protein-coding; mitochondrial-encoded; cytoplasmic ribosomal proteins;
immunoglobulin / T cell receptor genes; haemoglobin; technical sex markers; IL17A, IL17RA.
NOT removed: the 66 "ambient" genes of the first-pass DE (decision 28 Nov, Seoyeon). That flag means
"probably contamination in the focus-cell DE", so S1 already ignores their DE; removing them here
would drop real targets of other cell types (CD3D, CD6, CDH1, BACH2), which the organisers score.
Demote (only if not removed; at most one demote row per gene, reasons joined): dissociation stress
(van den Brink 2017); cell cycle (Tirosh 2016, + MKI67); histones (HGNC H1/H2A/H2B/H3/H4 groups);
housekeeping list from PLAN; common essential genes, unless genetics-supported (top 5% of U in S5).
S6 clinical labels are never used to decide (no tailored priors, 28 Nov); they are only reported.

Run from the repo root:  .venv/bin/python -m src.filters.run
"""
from __future__ import annotations

import datetime as dt

import numpy as np
import pandas as pd

from src import common

STAGE = "filters"
EXT = common.external_dir(STAGE)

SEX_MARKERS = {"XIST", "RPS4Y1", "DDX3Y"}
HARMFUL = {"IL17A": "IL-17A blockade (secukinumab) worsened Crohn's disease",
           "IL17RA": "IL-17RA blockade (brodalumab) worsened Crohn's disease"}
HOUSEKEEPING = {"HSPA1A", "FOS", "JUN", "MKI67", "ACTB", "GAPDH", "B2M"}
RIBOSOMAL_GROUPS = {"L ribosomal proteins", "S ribosomal proteins"}      # cytoplasmic only
HISTONE_GROUPS = {"H1 histones", "H2A histones", "H2B histones", "H3 histones", "H4 histones"}
HAEMOGLOBIN_GROUPS = {"Hemoglobin subunits"}
IG_TCR_TYPES = {"immunoglobulin gene", "T cell receptor gene",
                "immunoglobulin pseudogene", "T cell receptor pseudogene"}
KEEP_ALWAYS = {"RPS6KA1", "IGF1R"}          # PLAN §8: look like Rb / Ig names but are not
GENETICS_TOP = 0.95                        # essential genes with genetics in the top 5% are exempt


def read_list(name: str) -> set[str]:
    return {l.strip() for l in (EXT / name).read_text().splitlines()
            if l.strip() and not l.startswith("GENE")}


DEPMAP = "CRISPRInferredCommonEssentials.csv"


def core_essentials() -> set[str]:
    """Common essential genes as Ensembl IDs.

    DepMap 26Q3 `CRISPRInferredCommonEssentials.csv` (PLAN §8), rows like "AARS1 (16)", mapped by
    current HGNC symbol, then previous symbol. If that file is missing, Hart CEGv2 is used instead,
    mapped through its HGNC IDs (it uses 2017 symbols, e.g. AARS for today's AARS1).
    """
    h = pd.read_csv(EXT / "hgnc_genes.tsv", sep="\t", dtype=str).fillna("")
    if (EXT / DEPMAP).exists():
        dm = pd.read_csv(EXT / DEPMAP).iloc[:, 0].str.replace(r"\s*\(\d+\)$", "", regex=True)
        prev = h.assign(p=h.prev_symbol.str.split("|")).explode("p")
        ens = dm.map(dict(zip(h.symbol, h.ensembl_gene_id))).fillna(dm.map(dict(zip(prev.p, prev.ensembl_gene_id))))
        missing = dm[ens.isna() | (ens == "")].tolist()
        print(f"essentials: DepMap {DEPMAP}, {len(dm):,} genes" + (f", unmapped {missing}" if missing else ""))
        return set(ens.dropna()) - {""}
    print("essentials: DepMap file missing, using Hart CEGv2")
    ceg = pd.read_csv(EXT / "hart_CEGv2.txt", sep="\t", dtype=str)
    ens = ceg.HGNC_ID.map(h.set_index("hgnc_id").ensembl_gene_id)
    missing = ceg.GENE[ens.isna() | (ens == "")].tolist()
    if missing:
        print(f"note: {len(missing)} CEGv2 genes without an Ensembl ID: {missing[:10]}")
    return set(ens.dropna()) - {""}


def hgnc_table(genes: pd.DataFrame) -> pd.DataFrame:
    """HGNC record per atlas gene: by Ensembl ID, then symbol, then previous symbol."""
    h = pd.read_csv(EXT / "hgnc_genes.tsv", sep="\t", dtype=str).fillna("")
    by_ens = h[h.ensembl_gene_id != ""].drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id", drop=False)
    by_sym = h.drop_duplicates("symbol").set_index("symbol", drop=False)
    prev = h.assign(prev=h.prev_symbol.str.split("|")).explode("prev")
    by_prev = prev[prev.prev != ""].drop_duplicates("prev").set_index("prev", drop=False)
    cols = ["symbol", "locus_group", "locus_type", "gene_group", "location"]
    out = []
    for e, s in zip(genes.ensembl_id, genes.symbol):
        for table, key, how in ((by_ens, e, "ensembl"), (by_sym, s, "symbol"), (by_prev, s, "prev_symbol")):
            if key in table.index:
                r = table.loc[key, cols]
                out.append([*r.values, how])
                break
        else:
            out.append(["", "", "", "", "", "none"])
    return pd.DataFrame(out, columns=["hgnc_" + c for c in cols] + ["hgnc_match"], index=genes.index)


def genetics_supported(genes: pd.DataFrame, keep: pd.Series) -> tuple[set[str], str]:
    """Genes whose genetic evidence is in the top 5% (S5 if available, else Open Targets genetics)."""
    s5 = common.read_result("s5_genetics")
    pool = genes.loc[keep, "ensembl_id"]
    if s5 is not None:
        scores, src = s5.set_index("ensembl_id").score, "results/s5_genetics (S5 score)"
    else:
        ot = pd.read_csv(common.OPENTARGETS / "ibd_gene_evidence.csv", dtype={"ensembl_id": str})
        scores = ot.set_index("ensembl_id")[["IBD_genetic_association", "Crohn_genetic_association"]].max(axis=1)
        src = "Open Targets genetic association (S5 not built yet)"
    try:
        pct = common.percentile_over_universe(scores)
        src += ", percentile over U"
    except FileNotFoundError:
        pct = common.percentile_over_universe(scores, universe=pool)
        src += ", percentile over non-removed protein-coding atlas genes (U not built yet)"
    return set(pct[pct >= GENETICS_TOP].index), src


def main() -> None:
    g = common.atlas_genes()[["ensembl_id", "symbol"]].drop_duplicates("ensembl_id").reset_index(drop=True)
    g = g.join(hgnc_table(g))
    sym = g.symbol
    groups = g.hgnc_gene_group.str.split("|").map(set)

    # ---------------- remove
    remove_rules = [
        ("non_coding", "not protein-coding (HGNC locus group: " + g.hgnc_locus_group.replace("", "no HGNC record") + ")",
         g.hgnc_locus_group != "protein-coding gene"),
        ("mito_encoded", "mitochondrially encoded", sym.str.startswith("MT-")),
        ("ribosomal", "cytoplasmic ribosomal protein", groups.map(lambda s: bool(s & RIBOSOMAL_GROUPS))),
        ("ig_tcr", "immunoglobulin / T cell receptor segment", g.hgnc_locus_type.isin(IG_TCR_TYPES)),
        ("haemoglobin", "haemoglobin subunit", groups.map(lambda s: bool(s & HAEMOGLOBIN_GROUPS))),
        ("sex_marker", "technical sex marker", sym.isin(SEX_MARKERS)),
        ("harmful", sym.map(HARMFUL).fillna(""), sym.isin(set(HARMFUL))),
    ]
    rows = []
    removed = pd.Series(False, index=g.index)
    for rule, reason, mask in remove_rules:
        mask = mask & ~sym.isin(KEEP_ALWAYS)
        reason = reason if isinstance(reason, pd.Series) else pd.Series(reason, index=g.index)
        rows.append(pd.DataFrame({"i": g.index[mask], "action": "remove", "rule": rule, "reason": reason[mask]}))
        removed |= mask

    # ---------------- demote (only genes not removed)
    labels = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    s6 = set(common.symbol_to_ensembl(labels.loc[labels.label_positive, "symbol"]).dropna())
    gen_ok, gen_src = genetics_supported(g, ~removed)
    essential = g.ensembl_id.isin(core_essentials())
    # Decision 28 Nov: no tailored priors. Only genetic evidence exempts an essential gene; S6 labels
    # (known drug targets) are read below only to report which positives a filter touches.
    exempt = g.ensembl_id.isin(gen_ok)
    demote_rules = [
        ("dissociation_stress", "dissociation-induced stress gene (van den Brink 2017)",
         sym.isin(read_list("van_den_brink_2017_dissociation_genes.txt"))),
        ("cell_cycle", "cell-cycle gene (Tirosh 2016)", sym.isin(read_list("regev_lab_cell_cycle_genes.txt") | {"MKI67"})),
        ("histone", "histone", groups.map(lambda s: bool(s & HISTONE_GROUPS))),
        ("housekeeping", "housekeeping (PLAN §8 list)", sym.isin(HOUSEKEEPING)),
        ("essential", "common essential gene (DepMap 26Q3 CRISPRInferredCommonEssentials)", essential & ~exempt),
    ]
    for rule, reason, mask in demote_rules:
        mask = mask & ~removed
        rows.append(pd.DataFrame({"i": g.index[mask], "action": "demote", "rule": rule, "reason": reason}))

    long = pd.concat(rows, ignore_index=True)
    out = (long.groupby(["i", "action"], as_index=False)
           .agg(rule=("rule", ";".join), reason=("reason", "; ".join)))
    out = out[~((out.action == "demote") & out.i.isin(out.loc[out.action == "remove", "i"]))]
    out = out.assign(ensembl_id=g.loc[out.i, "ensembl_id"].values, symbol=g.loc[out.i, "symbol"].values,
                     hgnc_match=g.loc[out.i, "hgnc_match"].values)
    out = out[["ensembl_id", "symbol", "action", "reason", "rule", "hgnc_match"]].sort_values(["action", "rule", "symbol"])
    common.write_result(out, STAGE)

    # ---------------- checks and summary
    by_rule = long.assign(n=1).groupby(["action", "rule"]).n.sum()
    hit_s6 = out[out.ensembl_id.isin(s6)]
    key = ["TNF", "IL23R", "IL23A", "IL12B", "ITGA4", "ITGB7", "JAK1", "TYK2", "S1PR1", "TNFSF15",
           "OSM", "OSMR", "IL1B", "MADCAM1", "NOD2", "PTGER4", "CXCL9", "IL6", "IL11", "IL13RA2"]
    key_hit = out[out.symbol.isin(key)]
    exempted = g[essential & exempt & ~removed].symbol.tolist()
    summary = (
        f"# results/filters\n\nWritten by `python -m src.filters.run` on {dt.datetime.now():%Y-%m-%d %H:%M}.\n\n"
        f"- Atlas genes: {len(g):,}; HGNC match by Ensembl {int((g.hgnc_match == 'ensembl').sum()):,}, "
        f"by symbol {int((g.hgnc_match == 'symbol').sum()):,}, by previous symbol "
        f"{int((g.hgnc_match == 'prev_symbol').sum()):,}, none {int((g.hgnc_match == 'none').sum()):,}\n"
        f"- **Remove: {int((out.action == 'remove').sum()):,} genes; demote: {int((out.action == 'demote').sum()):,} genes**\n"
        f"- Protein-coding atlas genes left after removal: {int((~removed).sum()):,}\n"
        f"- Essential-gene exemption source: {gen_src}; exempted: {', '.join(exempted) or 'none'}\n\n"
        f"Rule counts (a gene can match several rules):\n\n```\n{by_rule.to_string()}\n```\n\n"
        f"Clinical positives (S6) hit by a filter: "
        f"{', '.join(hit_s6.symbol + ' (' + hit_s6.action + ': ' + hit_s6.rule + ')') or 'none'}\n\n"
        f"Key IBD genes hit by a filter: "
        f"{', '.join(key_hit.symbol + ' (' + key_hit.action + ': ' + key_hit.rule + ')') or 'none'}\n"
    )
    (common.results_dir(STAGE) / "README.md").write_text(summary)
    print(summary)


if __name__ == "__main__":
    main()

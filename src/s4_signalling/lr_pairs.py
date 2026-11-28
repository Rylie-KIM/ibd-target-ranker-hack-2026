"""Build the ligand-receptor pair list for S4 (PLAN §4 S4). Owner: Seoyeon.

lr_pairs.csv = (A) LIANA `consensus` pairs confirmed by >= 2 curated resources
             ∪ (B) every interaction in CellPhoneDB v5.0.0 (original release, not LIANA's copy).

(A) LIANA's bundled `consensus` (liana 1.10.0; built on OmniPath). A pair is kept if at least
    MIN_CURATED of four curated resources also list it (any ligand subunit with any receptor
    subunit): CellChatDB, ICELLNET, connectomeDB2020 (LIANA's copies) and CellPhoneDB v5 original.
    LIANA's own CellPhoneDB copy is NOT used: it lacks TNF->TNFR1/2 and adds odd TNF partners.
(B) CellPhoneDB v5 original, from external/s4_signalling/cellphonedb_v5/ (ventolab/cellphonedb-data
    v5.0.0). Kept without a second source: every interaction is manually curated (curator, PMID).
    Ligand-Receptor rows: partner_a = ligand, partner_b = receptor (checked against the protein
    annotation: 2,002 vs 79 rows). Other rows (adhesion, ligand-ligand, receptor-receptor, gap
    junction) are symmetric and are kept in both directions. Small-molecule ligands (e.g.
    ProstaglandinE2_byPTGES) are represented by the genes of their synthesising enzymes /
    transporters: ligand_type = "small_molecule_via_enzyme".

(C) Definitely neuronal signals are removed: the atlas is ileal biopsies with no neurons, and the first
    S4 run made 14 seeds from them (GLS/SLC1A3 -> GRIN, NRXN/NLGN). Removed: CellPhoneDB v5 rows in
    NEURONAL_CLASSES (synaptic neurotransmitters glutamate/GABA/glycine and synapse organisers), plus any
    remaining row whose ligand or receptor is in a NEURONAL_FAMILIES gene family (same signals listed
    by consensus under other names). Kept: serotonin, melatonin (enterochromaffin cells), acetylcholine
    (tuft cells), histamine (mast cells), gut peptides (enteroendocrine cells), catecholamines, ephrins,
    semaphorins and other signals with known non-neuronal roles.

Complex subunits are joined by '_' in alphabetical order (IL6ST_OSMR), so the same pair from both
sources is merged into one row. Rationale and audit: external/s4_signalling/SOURCE.md.

Writes  external/s4_signalling/lr_pairs.csv       pairs S4 uses
        external/s4_signalling/lr_pairs_all.csv   every LIANA consensus pair with its curated
                                                  support (audit trail for filter A)

Needs `liana` (not in the project .venv; install it there or run with any env that has
liana + pandas + anndata):
    python -m src.s4_signalling.lr_pairs
"""
from __future__ import annotations

import hashlib
import warnings

import pandas as pd

from src import common

MIN_CURATED = 2
LIANA_CURATED = ("cellchatdb", "icellnet", "connectomedb2020")
V5 = "cellphonedb_v5"
NEURONAL_CLASSES = {
    "Signaling by Glutamate", "Signaling by GABA", "Signaling by Glycine",
    "Signaling by Neuroligin", "Signaling by Neurexin", "Signaling by Calsyntenin",
    "Signaling by Leucine-Rich Repeat Transmembrane Neuronal Protein",
    "Signaling by SLIT and NTRK-like protein", "Signaling by Teneurin",
}
# Neurotransmitter receptors and synapse organisers (gene-symbol prefixes, whole subunit match).
NEURONAL_FAMILIES = r"^(GRIN|GRIK|GRIA|GRID|GRM\d|GABR|GLR[AB]|NRXN|NLGN|LRRTM|SLITRK|CLSTN)"
# Pairs the final list must contain (ligand gene, receptor gene); the script stops if one is lost.
MUST_KEEP = [
    ("TNF", "TNFRSF1A"), ("TNF", "TNFRSF1B"), ("TNFSF15", "TNFRSF25"), ("MADCAM1", "ITGB7"),
    ("OSM", "OSMR"), ("IL23A", "IL23R"), ("IL1B", "IL1R1"), ("IL6", "IL6R"), ("IL11", "IL11RA"),
    ("IL13", "IL13RA2"), ("CXCL9", "CXCR3"), ("VCAM1", "ITGA4"), ("IFNG", "IFNGR1"),
    ("IL10", "IL10RA"), ("IL22", "IL22RA1"), ("CSF1", "CSF1R"),
    ("PTGES", "PTGER4"),  # PGE2 -> EP4; PTGER4 is a Crohn's GWAS gene; only CellPhoneDB v5 has it
]


def _norm(s: str) -> str:
    """Complex as alphabetically sorted subunits joined by '_'."""
    return "_".join(sorted(str(s).split("_")))


def _subunit_pairs(lig: pd.Series, rec: pd.Series) -> set[tuple[str, str]]:
    return {(a, b) for l, r in zip(lig.astype(str), rec.astype(str))
            for a in l.split("_") for b in r.split("_")}


def load_cellphonedb_v5() -> pd.DataFrame:
    d = common.external_dir("s4_signalling") / "cellphonedb_v5"
    inter = pd.read_csv(d / "interaction_input.csv")
    cx = pd.read_csv(d / "complex_input.csv")
    genes = pd.read_csv(d / "gene_input.csv").dropna(subset=["hgnc_symbol"])
    u2g = genes.groupby("uniprot").hgnc_symbol.first().to_dict()
    members = {r.complex_name: [u2g.get(r[f"uniprot_{i}"]) for i in range(1, 6)
                                if isinstance(r[f"uniprot_{i}"], str)]
               for _, r in cx.iterrows()}

    def to_genes(partner: str) -> str | None:
        g = members.get(partner, [u2g.get(partner)])
        return None if not g or any(x is None for x in g) else "_".join(sorted(set(g)))

    rows, unmapped = [], 0
    for r in inter.itertuples():
        a, b = to_genes(r.partner_a), to_genes(r.partner_b)
        if a is None or b is None:
            unmapped += 1
            continue
        meta = dict(v5_directionality=r.directionality, v5_classification=r.classification)
        small = lambda p: "small_molecule_via_enzyme" if "_by" in str(p) else "protein"
        rows.append(dict(ligand=a, receptor=b, ligand_type=small(r.partner_a), **meta))
        if r.directionality != "Ligand-Receptor" and a != b:
            rows.append(dict(ligand=b, receptor=a, ligand_type=small(r.partner_b), **meta))
    print(f"CellPhoneDB v5: {len(inter):,} interactions, {unmapped} with unmapped partners dropped, "
          f"{len(rows):,} directed rows")
    return pd.DataFrame(rows).drop_duplicates(["ligand", "receptor"])


def main() -> None:
    warnings.filterwarnings("ignore")
    import liana as li

    v5 = load_cellphonedb_v5()
    curated = {r: _subunit_pairs(*(lambda x: (x.ligand, x.receptor))(li.rs.select_resource(r)))
               for r in LIANA_CURATED}
    curated[V5] = _subunit_pairs(v5.ligand, v5.receptor)

    def support(l: str, r: str) -> str:
        sub = [(a, b) for a in l.split("_") for b in r.split("_")]
        return ";".join(k for k, s in curated.items() if any(x in s for x in sub))

    cons = li.rs.select_resource("consensus")[["ligand", "receptor"]].astype(str)
    cons = cons.assign(ligand=cons.ligand.map(_norm), receptor=cons.receptor.map(_norm)).drop_duplicates()
    cons["curated_in"] = [support(l, r) for l, r in zip(cons.ligand, cons.receptor)]
    cons["n_curated"] = cons.curated_in.str.split(";").map(lambda x: len([y for y in x if y]))
    cons_kept = cons[cons.n_curated >= MIN_CURATED].assign(source="consensus", ligand_type="protein")

    union = pd.concat([cons_kept[["ligand", "receptor", "source", "ligand_type"]],
                       v5.assign(source=V5)], ignore_index=True)
    union = (union.groupby(["ligand", "receptor"], as_index=False)
             .agg(source=("source", lambda s: ";".join(sorted(set(s)))),
                  ligand_type=("ligand_type", lambda s: "small_molecule_via_enzyme"
                               if (s == "small_molecule_via_enzyme").any() else "protein"),
                  v5_directionality=("v5_directionality", "first"),
                  v5_classification=("v5_classification", "first")))
    is_neuro_class = union.v5_classification.isin(NEURONAL_CLASSES)
    fam = lambda s: s.str.split("_").map(lambda gs: any(pd.Series(gs).str.match(NEURONAL_FAMILIES)))
    is_neuro_gene = fam(union.ligand) | fam(union.receptor)
    removed = union[is_neuro_class | is_neuro_gene]
    print(f"removed {len(removed):,} definitely neuronal rows ({int(is_neuro_class.sum()):,} by v5 class, "
          f"{int((is_neuro_gene & ~is_neuro_class).sum()):,} more by gene family)")
    union = union[~(is_neuro_class | is_neuro_gene)].copy()
    union["curated_in"] = [support(l, r) for l, r in zip(union.ligand, union.receptor)]
    union["n_curated"] = union.curated_in.str.split(";").map(lambda x: len([y for y in x if y]))
    union = union[["ligand", "receptor", "source", "n_curated", "curated_in", "ligand_type",
                   "v5_directionality", "v5_classification"]].sort_values(["ligand", "receptor"])

    have = _subunit_pairs(union.ligand, union.receptor)
    lost = [p for p in MUST_KEEP if p not in have]
    if lost:
        raise SystemExit(f"key IBD pairs missing from the merged list: {lost}")

    out = common.external_dir("s4_signalling")
    for name, df in [("lr_pairs.csv", union),
                     ("lr_pairs_all.csv", cons[["ligand", "receptor", "n_curated", "curated_in"]])]:
        df.to_csv(out / name, index=False)
        sha = hashlib.sha256((out / name).read_bytes()).hexdigest()
        print(f"{name}: {len(df):,} rows  sha256 {sha}")

    genes = set("_".join(pd.concat([union.ligand, union.receptor])).split("_"))
    atlas = set(common.atlas_genes()["symbol"]) if common.ATLAS.exists() else None
    print(f"lr_pairs.csv by source: {union.source.value_counts().to_dict()}")
    print(f"ligand types: {union.ligand_type.value_counts().to_dict()}")
    print(f"{len(genes):,} genes" + (f", {len(genes - atlas)} not in the atlas: "
                                     f"{sorted(genes - atlas)[:15]}" if atlas else ""))
    print(f"all {len(MUST_KEEP)} key IBD pairs present")


if __name__ == "__main__":
    main()

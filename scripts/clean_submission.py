"""Clean a ranked list into a submission: remove genes that past performance says to avoid, keep proven targets.

Run from the repo root:  ../.venv/bin/python scripts/clean_submission.py [n] [gene_table.csv]   (default n = 3)
Reads   a gene table with symbol + rank_L (default results/ranking/gene_table.csv; for Submission 1 use its
        table from git: git show 699a93a:results/ranking/gene_table.csv > /tmp/gt1.csv), results/labels/target_verdicts.csv
Writes  results/submissions/submission_<n>_clean.csv and submission_<n>_clean_changes.md

Removed, each with a reason:
  - consensus failures in IBD trials and non-disease-modifying targets (target_verdicts.csv:
    consensus_failure, not_disease_modifying)
  - wrong direction: blocking them causes colitis (immune-checkpoint genes CD274, PDCD1LG2, PDCD1, CTLA4)
  - not targets: shared signalling relays (heterotrimeric G-protein subunits GNA*/GNB*/GNG*, SHC adaptors,
    adenylyl cyclases ADCY*, CBFB), the antibody-like IGLL* segments, DYSF; IL1RN, which is itself the drug
    (anakinra) for the IL-1 pathway already in the list
Kept: every 'proven' target (approved IBD drug) in the top 100. Proven targets the evidence ranking leaves
below 100 are added at the bottom, in evidence order, and marked: this is a known-target prior (see PLAN §6.2,
decision 28 Nov), so it is reported, not hidden, and the held-out test must exclude them.
"""
import re, sys, pathlib
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src import common

WRONG_DIRECTION = {"CD274": "PD-L1: blocking it (cancer immunotherapy) causes colitis",
                   "PDCD1": "PD-1: blocking it (cancer immunotherapy) causes colitis",
                   "CTLA4": "CTLA-4: blocking it causes colitis; abatacept (CTLA4-Ig) failed in IBD",
                   "PDCD1LG2": "PD-L2: second PD-1 ligand; blocking the PD-1 pathway causes colitis"}
NOT_TARGET_RE = {r"^GN[ABG]\w*$": "heterotrimeric G-protein subunit shared by hundreds of receptors",
                 r"^SHC\d$": "SHC adaptor shared by many receptor pathways",
                 r"^ADCY\d+$": "adenylyl cyclase, shared second-messenger enzyme",
                 r"^IGLL\d$": "immunoglobulin-like segment (Ig filter miss)"}
NOT_TARGET = {"CBFB": "core-binding factor beta, partner of every RUNX factor",
              "DYSF": "dysferlin, muscle membrane repair; no IBD rationale",
              "IL1RN": "is itself the IL-1 blocking drug (anakinra); IL1R1 and IL1B are the targets"}


def main(n=3, table=None):
    table = pathlib.Path(table) if table else common.results_dir("ranking") / "gene_table.csv"
    gt = pd.read_csv(table, dtype={"ensembl_id": str}).sort_values("rank_L")
    v = pd.read_csv(common.LABELS / "target_verdicts.csv").drop_duplicates("symbol").set_index("symbol")
    reasons = {}
    for g in v.index[v["verdict"] == "consensus_failure"]:
        reasons[g] = "failed in IBD trials by consensus: " + str(v.at[g, "evidence"])[:140]
    for g in v.index[v["verdict"] == "not_disease_modifying"]:
        reasons[g] = "IBD drug only treats symptoms, not disease: " + str(v.at[g, "evidence"])[:120]
    reasons.update(WRONG_DIRECTION); reasons.update(NOT_TARGET)
    for g in gt["symbol"]:
        for pat, why in NOT_TARGET_RE.items():
            if re.match(pat, str(g)) and g not in reasons:
                reasons[g] = why

    kept = gt[~gt["symbol"].isin(reasons)].copy()
    proven = list(v.index[v["verdict"] == "proven"])
    erank = dict(zip(gt["symbol"], gt["rank_L"]))
    # every proven target gets a slot; the rest of the 100 go to the best non-proven genes by evidence.
    # Proven genes that rank inside that span keep their evidence position; the others go at the bottom.
    others = [g for g in kept["symbol"] if g not in proven]
    chosen = others[:100 - len(proven)]
    cutoff = erank[chosen[-1]]
    inside = [g for g in proven if erank.get(g, 10**9) <= cutoff]
    missing = sorted([g for g in proven if g not in inside], key=lambda g: erank.get(g, 10**9))
    final = sorted(chosen + inside, key=lambda g: erank[g]) + missing
    assert len(final) == 100 and len(set(final)) == 100
    removed_top = [(g, int(erank[g]), reasons[g]) for g in gt["symbol"].head(100) if g in reasons]
    bumped = [g for g in kept["symbol"].head(100) if g not in final]

    common.write_submission(final, f"{n}_clean")
    md = [f"# Submission {n} clean-up", "",
          f"Start: Submission {n} ranked list (`{table.name}`, rank_L order). Script: `scripts/clean_submission.py`.", "",
          f"## Removed from the original top 100 ({len(removed_top)})", "", "| Gene | Original rank | Reason |", "|---|---|---|"]
    md += [f"| {g} | {r} | {why} |" for g, r, why in removed_top]
    md += ["", f"Also removed wherever they rank (none in the top 100 unless listed above): "
           + ", ".join(sorted(g for g in reasons if g not in {x[0] for x in removed_top} and g in set(v.index))), "",
           f"## Proven targets added at the bottom ({len(missing)}): known-target prior, reported", "",
           "| Gene | Evidence rank | Final rank |", "|---|---|---|"]
    md += [f"| {g} | {int(erank[g]) if g in erank else 'not in U (too rarely detected)'} | {final.index(g) + 1} |" for g in missing]
    md += ["", f"Genes they displaced (the lowest-ranked of the cleaned top 100): {', '.join(bumped)}", "",
           "Proven targets already in the original top 100: "
           + ", ".join(f"{g} ({final.index(g) + 1})" for g in proven if g in final and g not in missing), "",
           "## Final list", "", ", ".join(f"{i + 1}. {g}" for i, g in enumerate(final))]
    out = common.results_dir("submissions") / f"submission_{n}_clean_changes.md"
    out.write_text("\n".join(md) + "\n"); print("\n".join(md[:60]))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3, sys.argv[2] if len(sys.argv) > 2 else None)

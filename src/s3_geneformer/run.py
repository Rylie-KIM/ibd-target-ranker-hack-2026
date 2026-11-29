"""Stage `s3_geneformer` (PLAN §4 S3). Owner: Pat. Merge the three screen blocks into the main file.

Pipeline (each step has its own module in this folder):
  1. sample_cells.py   fixed cells, testable genes, null pool            (shared, run once)
  2. knockout.py       --shared, then --person <name>: Helical input files
  3. Helical           embed every file with gf-12L-38M-i4096 (run ids in run_log.md)
  4. score.py          --shared, then --person <name>: split/results_<name>.csv
  5. run.py (this)     join split/results_{pat,dae,batuhan}.csv -> s3_geneformer.csv

Reads   results/s3_geneformer/testable_genes.csv, split/results_<person>.csv, screen/gates.json
Writes  results/s3_geneformer/s3_geneformer.csv  one row per atlas gene (33,538):
          ensembl_id, symbol, tested, delta, z, ci_low, passed, then extras (owner, n_cells,
          identity, det_infl_fibro, de_score_fibro, det_bin, de_bin, is_null, untested_reason)
        Blocks without a results file yet are written as tested = 0, untested_reason = not_run,
        and the coverage line says S3 is incomplete (PLAN: an incomplete screen is dropped as a
        source by Sunday 08:30).

Run from the repo root:  .venv/bin/python -m src.s3_geneformer.run
"""
import json

import pandas as pd

from src import common

S3 = common.results_dir("s3_geneformer")
PEOPLE = ["pat", "dae", "batuhan"]
PIPELINE_COLS = {"z_naive", "null_n", "identity", "is_null", "untested_reason", "owner"}
EXTRA = ["z_naive", "owner", "atlas_position", "n_cells", "n_donors", "delta_sd", "identity", "self_cos_median",
         "det_infl_fibro", "de_score_fibro", "det_bin", "de_bin", "is_null", "null_n", "untested_reason"]


def main() -> None:
    tg = pd.read_csv(S3 / "testable_genes.csv", dtype={"ensembl_id": str})
    frames, have = [], []
    for p in PEOPLE:
        f = S3 / "split" / f"results_{p}.csv"
        r = pd.read_csv(f, dtype={"ensembl_id": str}) if f.exists() else None
        if r is not None and not PIPELINE_COLS <= set(r.columns):
            print(f"skipping {f.name}: not written by src.s3_geneformer.score (missing "
                  f"{sorted(PIPELINE_COLS - set(r.columns))}); a different method cannot be merged. "
                  f"Rerun that block with knockout.py + score.py")
            r = None
        if r is not None:
            assert set(r["ensembl_id"]) == set(tg.loc[tg["owner"] == p, "ensembl_id"]), f"{f} != {p}'s gene list"
            frames.append(r)
            have.append(p)
        else:
            r = tg[tg["owner"] == p].copy()
            r["tested"], r["passed"] = 0, 0
            nul = pd.read_csv(S3 / "null_scores.csv", dtype={"ensembl_id": str})
            nul = nul[nul["owner"] == p].set_index("ensembl_id")   # already scored in the shared run
            r["untested_reason"] = r["testable"].map({1: "not_run", 0: ""})
            r.loc[(r["testable"] == 0) & ~r["in_vocab"].astype(bool), "untested_reason"] = "not_in_vocab"
            r.loc[(r["testable"] == 0) & r["in_vocab"].astype(bool), "untested_reason"] = "detection_lt_10pct"
            r = r.set_index("ensembl_id")
            for c in ("n_cells", "n_donors", "delta", "delta_sd", "ci_low", "z", "z_naive", "passed", "identity",
                      "self_cos_median", "null_n"):
                r.loc[nul.index, c] = nul[c]
            r.loc[nul.index, ["tested", "is_null", "untested_reason"]] = [1, 1, ""]
            r = r.reset_index()
            frames.append(r)
    df = pd.concat(frames, ignore_index=True)
    df["symbol"] = common.ensembl_to_symbol(df["ensembl_id"]).fillna(df["symbol"]).values
    for c in ("delta", "z", "ci_low"):
        if c not in df:
            df[c] = pd.NA
    df["tested"] = df["tested"].fillna(0).astype(int)
    df["passed"] = df["passed"].fillna(0).astype(int)
    df = df.sort_values("atlas_position")
    # S3's direct score is z (PLAN §4 S3). src/ranking/run.py reads a `score` column from every
    # source, so give it one: score = z, blank for untested genes (percentile 0 in the ranking).
    df["score"] = df["z"]
    cols = (["ensembl_id", "symbol", "tested", "delta", "z", "ci_low", "passed", "score"]
            + [c for c in EXTRA if c in df])
    common.write_result(df[cols], "s3_geneformer")
    n_testable, n_tested = int(tg["testable"].sum()), int(df["tested"].sum())
    gates = json.loads((S3 / "screen" / "gates.json").read_text()) if (S3 / "screen" / "gates.json").exists() else {}
    complete = n_tested == n_testable
    gates_ok = bool(gates.get("auroc_pass")) and bool(gates.get("identity_pass_nulls"))
    why = [m for m, bad in [("coverage incomplete", not complete), ("a gate failed or gates.json missing", not gates_ok)] if bad]
    status = "USABLE as a source" if not why else "NOT USABLE as a source (" + "; ".join(why) + ")"
    print(f"blocks merged: {have or 'none'}; tested {n_tested:,} of {n_testable:,} testable genes; "
          f"passed {int(df['passed'].sum()):,}; S3 is {status}")
    if gates:
        print(f"gates: AUROC {gates['auroc_donor_grouped']} (pass {gates['auroc_pass']}), "
              f"null identity median {gates['identity_median_null']}")


if __name__ == "__main__":
    main()

"""S3b scGPT check (PLAN §4 S3b), step 3: write the check into S3's main file.

Reads   results/s3_geneformer/s3_geneformer.csv, results/s3_scgpt/{gates.json, s3_scgpt.csv}
Writes  results/s3_geneformer/s3_geneformer.csv (through common.write_result), with
          scgpt_z, scgpt_ci_low, scgpt_confirmed   (Geneformer-passed genes only; blank elsewhere)
          score = Geneformer z for confirmed genes, blank for every other gene and for the 66
                  ambient genes. If the run-1 gates failed: score = z for Geneformer `passed` genes.
        `tested, delta, z, passed` keep the Geneformer values.

S3c (PLAN §4 S3c, rules fixed before the results): S3 stays a ranking source only if the S3c checks
pass. When results/s3_scgpt/axis_gates.json (scGPT on the all-fibroblast axis) says s3_is_source is
false AND results/s3_scgpt/gf_newaxis/summary.json (Geneformer screen on the all-fibroblast axis) says
screen_is_signal is false, `score` is blank for every gene (S3 = annotation only). The new-axis
Geneformer values are added as gf_z_newaxis, gf_passed_newaxis for the rationale.

Re-running src.s3_geneformer.run rewrites s3_geneformer.csv without these columns: run this again after it.

Run from the repo root:  .venv/bin/python -m src.s3_scgpt.apply
"""
import json

import pandas as pd

from src import common
from src.s1_de.pseudobulk import ambient_ids
from src.s3_scgpt.build import OUT, S3


def main():
    df = pd.read_csv(S3 / "s3_geneformer.csv", dtype={"ensembl_id": str})
    df = df.drop(columns=[c for c in ("scgpt_z", "scgpt_ci_low", "scgpt_confirmed") if c in df])
    gates = json.loads((OUT / "gates.json").read_text())
    amb = df["ensembl_id"].isin(ambient_ids())
    old = int(df["score"].notna().sum())
    if gates["pass"]:
        sc = pd.read_csv(OUT / "s3_scgpt.csv", dtype={"ensembl_id": str})
        sc = sc[sc["gf_passed"] == 1].set_index("ensembl_id")
        df["scgpt_z"] = df["ensembl_id"].map(sc["z"])
        df["scgpt_ci_low"] = df["ensembl_id"].map(sc["ci_low"])
        df["scgpt_confirmed"] = df["ensembl_id"].map(sc["confirmed"]).astype("Int64")
        keep = (df["passed"] == 1) & (df["scgpt_confirmed"] == 1) & ~amb
        rule = "Geneformer passed and scGPT confirmed"
    else:
        keep = (df["passed"] == 1) & ~amb
        rule = "Geneformer passed only (scGPT gates failed)"
    df = df.drop(columns=[c for c in ("gf_z_newaxis", "gf_passed_newaxis") if c in df])
    s3c, gfs = OUT / "axis_gates.json", OUT / "gf_newaxis" / "summary.json"
    if s3c.exists() and gfs.exists():
        a, g = json.loads(s3c.read_text()), json.loads(gfs.read_text())
        new = pd.read_csv(OUT / "gf_newaxis" / "s3_geneformer_newaxis.csv", dtype={"ensembl_id": str}).set_index("ensembl_id")
        df["gf_z_newaxis"] = df["ensembl_id"].map(new["z"])
        df["gf_passed_newaxis"] = df["ensembl_id"].map(new["passed"]).astype("Int64")
        if not a["s3_is_source"] and not g["screen_is_signal"]:
            keep = pd.Series(False, index=df.index)
            rule = (f"annotation only (S3c: scGPT hits {a['hits_confirm_rate']:.1%} vs nulls {a['null_confirm_rate']:.1%}, "
                    f"p = {a['binomial_p']}; Geneformer screen {g['pass_rate_screen']:.1%} vs nulls "
                    f"{g['pass_rate_nulls']:.1%}, p = {g['binomial_p_screen_vs_nulls']})")
    df["score"] = df["z"].where(keep)
    common.write_result(df, "s3_geneformer")
    print(f"S3 score now: {rule}; {int(keep.sum())} genes have a score (was {old}); "
          f"ambient genes blanked among passed: {int(((df['passed'] == 1) & amb).sum())}")


if __name__ == "__main__":
    main()

"""S3b scGPT check (PLAN §4 S3b), step 3: write the check into S3's main file.

Reads   results/s3_geneformer/s3_geneformer.csv, results/s3_scgpt/{gates.json, s3_scgpt.csv}
Writes  results/s3_geneformer/s3_geneformer.csv (through common.write_result), with
          scgpt_z, scgpt_ci_low, scgpt_confirmed   (Geneformer-passed genes only; blank elsewhere)
          score = Geneformer z for confirmed genes, blank for every other gene and for the 66
                  ambient genes. If the run-1 gates failed: score = z for Geneformer `passed` genes.
        `tested, delta, z, passed` keep the Geneformer values.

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
    df["score"] = df["z"].where(keep)
    common.write_result(df, "s3_geneformer")
    print(f"S3 score now: {rule}; {int(keep.sum())} genes have a score (was {old}); "
          f"ambient genes blanked among passed: {int(((df['passed'] == 1) & amb).sum())}")


if __name__ == "__main__":
    main()

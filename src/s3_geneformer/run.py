"""Stage `s3_geneformer` (PLAN §4 S3). Owner: Pat.

Reads   atlas (data/), results/ranking/gene_table.csv (shortlist), Helical
Writes  results/s3_geneformer/s3_geneformer.csv

Run from the repo root:  .venv/bin/python -m src.s3_geneformer.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "s3_geneformer") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage s3_geneformer is not written yet (owner Pat); see PLAN §4 S3")


if __name__ == "__main__":
    main()

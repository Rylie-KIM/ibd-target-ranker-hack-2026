"""Stage `s5_genetics` (PLAN §4 S5). Owner: Batuhan.

Reads   results/opentargets/ibd_gene_evidence.csv; external/s5_genetics/ (GWAS fallback)
Writes  results/s5_genetics/s5_genetics.csv

Run from the repo root:  .venv/bin/python -m src.s5_genetics.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "s5_genetics") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage s5_genetics is not written yet (owner Batuhan); see PLAN §4 S5")


if __name__ == "__main__":
    main()

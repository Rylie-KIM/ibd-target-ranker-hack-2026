"""Stage `ranking` (PLAN §6). Owner: Batuhan.

Reads   every stage's main file via common.read_result(); results/labels/ibd_target_labels.csv
Writes  results/ranking/gene_table.csv, results/submissions/submission_<n>.csv

Run from the repo root:  .venv/bin/python -m src.ranking.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "ranking") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage ranking is not written yet (owner Batuhan); see PLAN §6")


if __name__ == "__main__":
    main()

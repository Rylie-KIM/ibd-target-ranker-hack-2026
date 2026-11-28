"""Stage `eval` (PLAN §7 and §9). Owner: Batuhan.

Reads   results/ranking/gene_table.csv, results/baseline_de/, results/network/, results/labels/
Writes  results/eval/eval.md

Run from the repo root:  .venv/bin/python -m src.eval.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "eval") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage eval is not written yet (owner Batuhan); see PLAN §7 and §9")


if __name__ == "__main__":
    main()

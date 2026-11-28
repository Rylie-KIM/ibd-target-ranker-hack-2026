"""Stage `s1_de` (PLAN §4 S1). Owner: Dae.

Reads   results/de/de_summary.csv (Sub 1); atlas for the Sub 2 rerun (pseudobulk.py)
Writes  results/s1_de/s1_de.csv; rerun tables in results/s1_de/pseudobulk/

Run from the repo root:  .venv/bin/python -m src.s1_de.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "s1_de") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage s1_de is not written yet (owner Dae); see PLAN §4 S1")


if __name__ == "__main__":
    main()

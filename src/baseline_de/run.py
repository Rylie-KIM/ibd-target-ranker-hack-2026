"""Stage `baseline_de` (PLAN §7 candidate 1). Owner: Dae.

Reads   atlas (data/)
Writes  results/baseline_de/baseline_de.csv

Run from the repo root:  .venv/bin/python -m src.baseline_de.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "baseline_de") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage baseline_de is not written yet (owner Dae); see PLAN §7 candidate 1")


if __name__ == "__main__":
    main()

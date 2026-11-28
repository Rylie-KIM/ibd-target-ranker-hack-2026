"""Stage `filters` (PLAN §8). Owner: Seoyeon.

Reads   external/filters/ (DepMap, stress genes, Rb/Ig/TCR lists), results/de/de_summary.csv (exclude_reason)
Writes  results/filters/exclusions.csv

Run from the repo root:  .venv/bin/python -m src.filters.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "filters") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage filters is not written yet (owner Seoyeon); see PLAN §8")


if __name__ == "__main__":
    main()

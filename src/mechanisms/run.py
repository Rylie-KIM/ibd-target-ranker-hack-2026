"""Stage `mechanisms` (PLAN §6.2 diversity cap). Owner: Seoyeon.

Reads   external/mechanisms/ (12-mechanism panel)
Writes  results/mechanisms/mechanisms.csv

Run from the repo root:  .venv/bin/python -m src.mechanisms.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "mechanisms") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage mechanisms is not written yet (owner Seoyeon); see PLAN §6.2 diversity cap")


if __name__ == "__main__":
    main()

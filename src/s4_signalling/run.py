"""Stage `s4_signalling` (PLAN §4 S4). Owner: Seoyeon.

Reads   atlas (data/), external/s4_signalling/ (LIANA pairs)
Writes  results/s4_signalling/s4_signalling.csv

Run from the repo root:  .venv/bin/python -m src.s4_signalling.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "s4_signalling") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage s4_signalling is not written yet (owner Seoyeon); see PLAN §4 S4")


if __name__ == "__main__":
    main()

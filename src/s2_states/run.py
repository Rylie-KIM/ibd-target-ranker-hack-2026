"""Stage `s2_states` (PLAN §4 S2). Owner: Dae.

Reads   atlas (data/)
Writes  results/s2_states/s2_states.csv

Run from the repo root:  .venv/bin/python -m src.s2_states.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "s2_states") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage s2_states is not written yet (owner Dae); see PLAN §4 S2")


if __name__ == "__main__":
    main()

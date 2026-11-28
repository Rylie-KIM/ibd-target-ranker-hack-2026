"""Stage `network` (PLAN §5). Owner: Seoyeon.

Reads   external/network/ (STRING v12), seeds from results/s1_de, s2_states, s4_signalling, s5_genetics
Writes  results/network/network_z.csv

Run from the repo root:  .venv/bin/python -m src.network.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "network") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage network is not written yet (owner Seoyeon); see PLAN §5")


if __name__ == "__main__":
    main()

"""Stage `universe` (PLAN §4 gene universe U). Owner: Batuhan.

Reads   atlas (data/), external/universe/ (Ensembl BioMart, HGNC)
Writes  results/universe/universe.csv

Run from the repo root:  .venv/bin/python -m src.universe.run
Put helper modules for this stage in this folder; no other stage imports them.
Write the main file with common.write_result(df, "universe") so it is checked against PLAN §10.
"""
from src import common


def main() -> None:
    raise NotImplementedError("stage universe is not written yet (owner Batuhan); see PLAN §4 gene universe U")


if __name__ == "__main__":
    main()

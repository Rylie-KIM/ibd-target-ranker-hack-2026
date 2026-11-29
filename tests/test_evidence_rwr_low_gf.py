"""Checks for matched low-Geneformer RWR runs."""
import pandas as pd
from src import common
from src.network import evidence_rwr_low_gf as low


def test_low_gf():
    for name in ["no_s5", "s5"]:
        out = pd.read_csv(common.results_dir("network") / f"evidence_rwr_{name}" / "evidence_rwr.csv")
        assert out.ensembl_id.is_unique
        assert out.node_weight.between(0, 1).all()
        assert out.rwr_z.notna().sum() > 9000


if __name__ == "__main__":
    test_low_gf()
    print("PASS test_low_gf")

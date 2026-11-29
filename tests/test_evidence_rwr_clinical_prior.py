"""Contract check for the target-informed RWR inputs and saved ranking."""
import pandas as pd

from src.network import evidence_rwr_clinical_prior as cp
from src.network import evidence_rwr_s5 as s5


def test_clinical_prior():
    clinical = cp.clinical_targets(s5.dataset_with_genetics())
    assert len(clinical) == clinical.ensembl_id.nunique() == 40
    for suffix in ["", "_no_gf"]:
        ranked = pd.read_csv(cp.OUT / f"evidence_rwr_clinical_prior{suffix}_top100.csv")
        assert ranked.shape[0] == ranked.gene.nunique() == 100
        assert ranked["rank"].tolist() == list(range(1, 101))


if __name__ == "__main__":
    test_clinical_prior()
    print("PASS test_clinical_prior")

"""Contract checks for evidence-weighted RWR."""
import numpy as np

from src.network import evidence_rwr as er


def test_evidence_rwr():
    out, details, results = er.build()
    assert out.ensembl_id.is_unique
    assert out.rwr_seed.sum() == np.ceil(out.in_rwr_graph.sum() * er.SEED_FRACTION)
    assert out.loc[out.in_rwr_graph == 0, "rwr_score"].isna().all()
    assert abs(out.rwr_score.sum() - 1) < 1e-9
    assert np.isfinite(out.loc[out.in_rwr_graph == 1, "rwr_z_primary"]).all()
    assert len(details) == len(er.CONFIGS) == len(results)
    rankings = er.side_by_side(out)
    assert len(rankings) == 100 and rankings["rank"].tolist() == list(range(1, 101))
    assert all(f"{name}_gene" in rankings and f"{name}_z" in rankings for name, _, _ in er.CONFIGS)


if __name__ == "__main__":
    test_evidence_rwr()
    print("PASS test_evidence_rwr")

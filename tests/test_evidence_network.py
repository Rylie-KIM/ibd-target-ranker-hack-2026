"""Contract checks for the evidence-weighted STRING network."""
import numpy as np

from src.network import evidence_network as en


def test_evidence_network():
    nodes, edges = en.build()
    assert nodes.ensembl_id.is_unique
    assert not nodes.filter_action.fillna("").eq("remove").any()
    assert not nodes.filter_rule.fillna("").str.split(";").map(lambda r: "housekeeping" in r).any()
    assert edges[["source", "target"]].duplicated().sum() == 0
    assert nodes[en.COMPONENTS + ["node_weight"]].apply(lambda x: x.between(0, 1).all()).all()
    assert np.allclose(nodes.node_weight, nodes[en.COMPONENTS].mean(axis=1))
    assert set(edges.source) | set(edges.target) <= set(nodes.ensembl_id)
    assert edges.string_score.between(en.network_run.CUTOFF, 1).all()
    assert np.all(edges.weighted_score <= edges.string_score + 1e-12)


if __name__ == "__main__":
    test_evidence_network()
    print("PASS test_evidence_network")

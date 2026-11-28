"""STRING v12 human graph for the network stage (PLAN §5). Owner: Seoyeon.

Edges: experimental and database channels only (text mining favours famous genes), combined as
s = 1 - (1 - experimental)(1 - database) with channel scores scaled to 0-1. Proteins are mapped to
Ensembl gene IDs through STRING's `Ensembl_gene` aliases; a gene pair keeps its highest s. Ribosomal
and respiratory-chain genes are dropped before the walk (they are hubs), using HGNC gene groups.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp

from src import common

EXT = common.external_dir("network")
LINKS = EXT / "9606.protein.links.detailed.v12.0.txt.gz"
ALIASES = EXT / "9606.protein.aliases.v12.0.txt.gz"
HUB_GROUPS = {
    "L ribosomal proteins", "S ribosomal proteins", "Mitochondrial ribosomal proteins",
    "Large subunit mitochondrial ribosomal proteins", "Small subunit mitochondrial ribosomal proteins",
    "NADH:ubiquinone oxidoreductase core subunits", "NADH:ubiquinone oxidoreductase supernumerary subunits",
    "Mitochondrial complex II: succinate dehydrogenase subunits",
    "Mitochondrial complex III: ubiquinol-cytochrome c reductase complex subunits",
    "Mitochondrial complex IV: cytochrome c oxidase subunits",
    "Mitochondrial complex V: ATP synthase subunits",
}


def hub_genes() -> set[str]:
    h = pd.read_csv(common.external_dir("filters") / "hgnc_genes.tsv", sep="\t", dtype=str).fillna("")
    hit = h.gene_group.str.split("|").map(lambda g: bool(set(g) & HUB_GROUPS))
    return set(h.loc[hit & (h.ensembl_gene_id != ""), "ensembl_gene_id"])


def edges() -> pd.DataFrame:
    """Undirected gene-gene edges with score s (all s > 0), hubs not yet removed."""
    al = pd.read_csv(ALIASES, sep="\t", names=["protein", "alias", "source"], skiprows=1, dtype=str)
    p2g = al[al.source == "Ensembl_gene"].drop_duplicates("protein").set_index("protein")["alias"]
    ln = pd.read_csv(LINKS, sep=" ", usecols=["protein1", "protein2", "experimental", "database"])
    ln = ln[(ln.experimental > 0) | (ln.database > 0)]
    s = 1 - (1 - ln.experimental / 1000) * (1 - ln.database / 1000)
    e = pd.DataFrame({"a": ln.protein1.map(p2g), "b": ln.protein2.map(p2g), "s": s}).dropna()
    e = e[e.a != e.b]
    lo, hi = np.minimum(e.a, e.b), np.maximum(e.a, e.b)
    e = e.assign(a=lo, b=hi).groupby(["a", "b"], as_index=False).s.max()
    return e


def graph(e: pd.DataFrame, cutoff: float, drop: set[str]):
    """Nodes (Index of Ensembl IDs), weighted symmetric adjacency (CSR) and unweighted degree."""
    e = e[(e.s >= cutoff) & ~e.a.isin(drop) & ~e.b.isin(drop)]
    nodes = pd.Index(sorted(set(e.a) | set(e.b)))
    i, j = nodes.get_indexer(e.a), nodes.get_indexer(e.b)
    n = len(nodes)
    A = sp.coo_matrix((np.r_[e.s, e.s], (np.r_[i, j], np.r_[j, i])), shape=(n, n)).tocsr()
    degree = np.diff(A.indptr)
    return nodes, A, degree

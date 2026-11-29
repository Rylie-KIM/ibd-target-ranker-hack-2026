"""Cell contexts for S3b/S3c (PLAN §4): where each S3 Geneformer screen keeps its files.

  fibro  fibroblast screen (Pat, Dae, Batuhan): results/s3_geneformer/
  macro  ITGA4+ macrophage screen (Dae):         results/s3_geneformer/macrophage/

Every S3b/S3c script takes --context (default fibro). Fibroblast outputs keep their original paths
(results/s3_scgpt/...); macrophage outputs go to results/s3_scgpt/macrophage/.
"""
import json
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from src.common import ATLAS, ROOT

S3_ROOT = ROOT / "results" / "s3_geneformer"
OUT_ROOT = ROOT / "results" / "s3_scgpt"


@dataclass(frozen=True)
class Ctx:
    name: str
    label: str            # atlas `label` of the knocked-out cell type
    s3: Path              # S3 Geneformer folder: cells_sampled, testable_genes, null_genes, main csv
    main_csv: str         # S3 Geneformer main file (passed, z)
    de_col: str           # DE score column in testable_genes.csv
    out: Path             # S3b/S3c outputs
    prefix: str           # S3b file prefix (s3b / s3bm)
    axis_name: str        # S3c scGPT all-cells file
    gf_axis_name: str     # S3c Geneformer all-cells file
    gf_h5: Path           # Geneformer knockout h5ad + emb_<file>.npy
    gf_shared: str        # Geneformer shared file name

    @property
    def h5(self) -> Path:
        return self.out / "embeddings"

    def gf_files(self) -> list[str]:
        """Geneformer knockout screen files (without the shared file), from the screen manifests."""
        if self.name == "fibro":
            ms = [self.s3 / "screen" / f"manifest_{p}.json" for p in ("pat", "dae", "batuhan")]
        else:
            ms = [self.s3 / "manifest.json"]
        names = [f["name"] for m in ms for f in json.loads(m.read_text())["files"]]
        return [n for n in names if n != self.gf_shared]


CTX = {
    "fibro": Ctx("fibro", "Fibroblasts", S3_ROOT, "s3_geneformer.csv", "de_score_fibro", OUT_ROOT, "s3b",
                 "s3c_fibro_all", "s3c_gf_fibro_all", S3_ROOT / "embeddings" / "screen", "s3_shared"),
    "macro": Ctx("macro", "Macrophages ITGA4+", S3_ROOT / "macrophage", "s3_macrophage.csv", "de_score_macro",
                 OUT_ROOT / "macrophage", "s3bm", "s3cm_macro_all", "s3cm_gf_macro_all",
                 S3_ROOT / "embeddings" / "macrophage", "s3m_shared"),
}


def get(name: str) -> Ctx:
    c = CTX[name]
    c.h5.mkdir(parents=True, exist_ok=True)
    return c


def testable(c: Ctx) -> pd.DataFrame:
    """testable_genes.csv with the DE score under `de_score_fibro` (the name score.add_z reads)."""
    tg = pd.read_csv(c.s3 / "testable_genes.csv", dtype={"ensembl_id": str})
    if c.de_col != "de_score_fibro":
        tg["de_score_fibro"] = tg[c.de_col]
    return tg


def load_cells(c: Ctx):
    """The S3 sampled cells (reference, control, other_type) and the atlas var (Ensembl index)."""
    cells = pd.read_csv(c.s3 / "cells_sampled.csv")
    a = ad.read_h5ad(ATLAS, backed="r")
    blocks = {}
    for b in ("reference", "control", "other_type"):
        x = a[cells.loc[cells["block"] == b, "atlas_row"].to_numpy()].to_memory()
        x.X = sp.csr_matrix(x.X, dtype=np.float32)
        assert list(x.obs_names.astype(str)) == cells.loc[cells["block"] == b, "cell_id"].tolist()
        blocks[b] = x
    var = a.var.copy()
    var["symbol"] = var.index.astype(str)
    var.index = var["gene_ids"].astype(str).values
    return blocks, var


def all_cells(c: Ctx):
    """Every atlas cell of the context's label with condition Healthy or CD_inflamed (for S3c)."""
    a = ad.read_h5ad(ATLAS, backed="r")
    keep = np.flatnonzero((a.obs["label"].astype(str).values == c.label)
                          & a.obs["condition"].astype(str).isin(["Healthy", "CD_inflamed"]).values)
    x = a[keep].to_memory()
    var = a.var.copy()
    var["symbol"] = var.index.astype(str)
    var.index = var["gene_ids"].astype(str).values
    o = x.obs[["individual_id", "condition", "label", "chip_version"]].copy()
    o["block"] = np.where(o["condition"].astype(str) == "Healthy", "healthy", "inflamed")
    o["source_cell"] = o.index.astype(str)
    for col in o.columns:
        o[col] = o[col].astype(str)
    return sp.csr_matrix(x.X, dtype=np.float32), o, var

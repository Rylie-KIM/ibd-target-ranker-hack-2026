"""scGPT gene vocabulary and current HGNC symbols (PLAN §4 S3b).

scGPT's vocabulary is gene *symbols* (current HGNC: WARS1, CCN1), while the atlas has outdated
ones (WARS, CYR61). Helical reads `var_names` as symbols for scGPT, so every uploaded file uses the
current HGNC symbol of each Ensembl ID as `var_names` (atlas symbol when HGNC has no Ensembl link)
and keeps only genes in the vocabulary. Sources and checksums: external/s3_scgpt/SOURCE.md.
"""
import json
from functools import lru_cache

import pandas as pd

from src.common import ROOT

EXT = ROOT / "external" / "s3_scgpt"
VOCAB = EXT / "vocab.json"
HGNC = EXT / "hgnc_complete_set.txt"


@lru_cache(maxsize=1)
def scgpt_vocab() -> frozenset:
    """Gene symbols scGPT (whole-human, as served by Helical) has a token for; special tokens dropped."""
    d = json.loads(VOCAB.read_text())
    return frozenset(k for k in d if not k.startswith("<"))


@lru_cache(maxsize=1)
def hgnc_symbol() -> dict:
    """Ensembl gene ID -> current approved HGNC symbol (first row wins for the 3 shared IDs)."""
    h = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    h = h.drop_duplicates("ensembl_gene_id")
    return dict(zip(h["ensembl_gene_id"], h["symbol"]))


def scgpt_genes(var: pd.DataFrame) -> pd.DataFrame:
    """For atlas var (index = Ensembl ID, column `symbol`): one row per atlas gene with
    atlas_col, ensembl_id, symbol (atlas), scgpt_symbol (current), in_scgpt_vocab, used.

    `used` = in the vocabulary and the first atlas gene with that current symbol (17 symbols are
    shared by two Ensembl IDs; var_names must be unique). Only `used` genes are uploaded.
    """
    m = hgnc_symbol()
    g = pd.DataFrame({"atlas_col": range(len(var)), "ensembl_id": var.index.astype(str),
                      "symbol": var["symbol"].astype(str).values})
    g["scgpt_symbol"] = g["ensembl_id"].map(m).fillna(g["symbol"])
    g["in_scgpt_vocab"] = g["scgpt_symbol"].isin(scgpt_vocab())
    g["used"] = g["in_scgpt_vocab"] & ~g["scgpt_symbol"].duplicated()
    return g

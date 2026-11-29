"""Geneformer V2 gene vocabulary (gf-12L-38M-i4096 uses the gc104M token dictionary).

The pickle is read with an unpickler that refuses every class, so it can only yield built-in
dict/str/int values and cannot run code. Source and checksum: external/s3_geneformer/SOURCE.md.

Why this matters (S3 pilot, 28 Nov): Helical maps `var_names` *symbols* to Ensembl IDs itself.
The atlas uses older symbols (WARS, CYR61, WISP1, C16orf72), which map to nothing, so those genes
were silently absent from the model input. Writing Ensembl IDs as `var_names` and keeping only
genes in this dictionary removes that silent loss.
"""
import pickle
from functools import lru_cache

from src.common import external_dir

TOKEN_DICT = external_dir("s3_geneformer") / "token_dictionary_gc104M.pkl"
SHA256 = "67c445f4385127adfc48dcc072320cd65d6822829bf27dd38070e6e787bc597f"


class _NoClasses(pickle.Unpickler):
    def find_class(self, module, name):
        raise pickle.UnpicklingError(f"refusing to load {module}.{name}")


@lru_cache(maxsize=1)
def geneformer_vocab() -> frozenset:
    """Ensembl gene IDs Geneformer has a token for (special tokens dropped)."""
    with open(TOKEN_DICT, "rb") as f:
        d = _NoClasses(f).load()
    return frozenset(k for k in d if k.startswith("ENSG"))

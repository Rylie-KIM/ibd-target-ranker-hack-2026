# External inputs for `s3_geneformer`

| File | What | Source | Version | Downloaded | SHA-256 |
|---|---|---|---|---|---|
| `token_dictionary_gc104M.pkl` | Geneformer V2 token dictionary: Ensembl gene ID → token (20,271 genes + 4 special tokens). Vocabulary of `gf-12L-38M-i4096` | https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/token_dictionary_gc104M.pkl | `main` branch | 2026-11-28 | `67c445f4385127adfc48dcc072320cd65d6822829bf27dd38070e6e787bc597f` |

Read only through `src/s3_geneformer/vocab.py`, which unpickles without allowing any class (plain dict/str/int only).
19,671 of the atlas's 33,538 Ensembl IDs are in it.

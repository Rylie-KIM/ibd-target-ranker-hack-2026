# external/network: sources

STRING v12 human network for the network stage (PLAN §5). Owner: Seoyeon. Downloaded 2026-11-28. Both files are large and git-ignored (`.gitignore`: `external/network/*.gz`); re-download with the URLs below and check the SHA-256.

| File | Source URL | Version | SHA-256 | In git |
|---|---|---|---|---|
| `9606.protein.links.detailed.v12.0.txt.gz` | `https://stringdb-downloads.org/download/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz` | STRING v12.0, taxon 9606 (140 MB) | `28a2ea3b22c964e691c0f2f934c5e3e397a4b0a12c833d8787fa02b7847b91b6` | no |
| `9606.protein.aliases.v12.0.txt.gz` | `https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz` | STRING v12.0, taxon 9606 (20 MB) | `b65f730b993ed0c1bd72edf4565d3d425db42861101b29699704810e8f125680` | no |

Used columns: `protein1, protein2, experimental, database` (scores 0–1000) from the links file; `Ensembl_gene` rows of the aliases file (19,699 proteins → Ensembl gene IDs).

```bash
cd external/network
curl -LO https://stringdb-downloads.org/download/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz
curl -LO https://stringdb-downloads.org/download/protein.aliases.v12.0/9606.protein.aliases.v12.0.txt.gz
shasum -a 256 *.gz
```

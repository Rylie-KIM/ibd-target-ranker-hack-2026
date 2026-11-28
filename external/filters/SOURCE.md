# external/filters: sources

Gene lists for the filters stage (PLAN §8). Owner: Seoyeon. Downloaded 2026-11-28. Used by `src/filters/run.py`; method notes in `src/filters/README.md`.

| File | Source | Version | SHA-256 | In git |
|---|---|---|---|---|
| `hgnc_genes.tsv` | HGNC complete set, `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt`, trimmed to 9 columns (`hgnc_id, symbol, locus_group, locus_type, location, gene_group, ensembl_gene_id, prev_symbol, alias_symbol`) | 2026-11-28 download (45,470 genes) | `b6acb0a2f90e6be925667664dad6fed04fdfec5759a8524630bea9f20b6a26ee` (full file before trimming: `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651`) | yes (5 MB) |
| `van_den_brink_2017_dissociation_genes.txt` | van den Brink et al., *Nat Methods* 2017, dissociation-induced genes. Read from the `dissociation.genes` object of the pochi R package: `https://raw.githubusercontent.com/diegoalexespi/pochi/master/data/dissociation.genes.rda` | 137 genes; `.rda` SHA-256 `9ee730b64180688f576a1c07c931202cc99c0f14cfa4197be09ca8a947f51a70` | `ad4d3b6aa97fed3458e804e72159b2934b2f064302678e07d08b02aec702182b` | yes |
| `regev_lab_cell_cycle_genes.txt` | Tirosh et al., *Science* 2016 cell-cycle genes (43 S phase + 54 G2/M), as used by the Seurat and scanpy tutorials. From `https://www.dropbox.com/s/3dby3bjsaf5arrw/cell_cycle_vignette_files.zip` (linked from the scanpy cell-cycle how-to) | 97 genes; zip SHA-256 `6557fe2a2761d1550d41edf61b26c6d5ec9b42b4933d56c3161164a595f145ab` | `eb666ba4f7b7a8b2845e1586d42687feaf813e9fa1fdadba89dacd4093411ac0` | yes |
| `hart_CEGv2.txt` | Hart et al., *G3* 2017, core essential genes (CEGv2), `https://raw.githubusercontent.com/hart-lab/bagel/master/CEGv2.txt` | 684 genes | `1b1df46f829e2c47dc8a4c164f60f5f1dc67513bafba7d8b9609421e0c75d27e` | yes |

## Deviations from PLAN §8

- **DepMap common essentials → Hart CEGv2.**
  - DepMap's download API answers scripts with a browser-verification page, so the DepMap file could not be fetched automatically.
  - CEGv2 is the standard reference set of genes essential across CRISPR screens. It is smaller (684 genes) than DepMap's inferred common essentials (about 2,000), so the demotion is more conservative.
  - CEGv2 uses 2017 symbols (e.g. AARS, now AARS1), so it is mapped through its HGNC IDs.
  - To switch back, download `CRISPRInferredCommonEssentials.csv` from depmap.org by hand, add it here, and change `core_essentials()` in `src/filters/run.py`.
- **The "ambient" genes are not removed.** See PLAN §8 and `src/filters/README.md`.

## Not used

- The HGNC "Mitochondrial ribosomal proteins" groups (MRPL/MRPS): they are nuclear-encoded and not the cytoplasmic ribosomal proteins PLAN means. Those that are core essential are demoted by the essential rule instead.

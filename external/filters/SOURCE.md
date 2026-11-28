# external/filters: sources

Gene lists for the filters stage (PLAN §8). Owner: Seoyeon. Downloaded 2026-11-28. Used by `src/filters/run.py`; method notes in `src/filters/README.md`.

| File | Source | Version | SHA-256 | In git |
|---|---|---|---|---|
| `hgnc_genes.tsv` | HGNC complete set, `https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt`, trimmed to 9 columns (`hgnc_id, symbol, locus_group, locus_type, location, gene_group, ensembl_gene_id, prev_symbol, alias_symbol`) | 2026-11-28 download (45,470 genes) | `b6acb0a2f90e6be925667664dad6fed04fdfec5759a8524630bea9f20b6a26ee` (full file before trimming: `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651`) | yes (5 MB) |
| `van_den_brink_2017_dissociation_genes.txt` | van den Brink et al., *Nat Methods* 2017, dissociation-induced genes. Read from the `dissociation.genes` object of the pochi R package: `https://raw.githubusercontent.com/diegoalexespi/pochi/master/data/dissociation.genes.rda` | 137 genes; `.rda` SHA-256 `9ee730b64180688f576a1c07c931202cc99c0f14cfa4197be09ca8a947f51a70` | `ad4d3b6aa97fed3458e804e72159b2934b2f064302678e07d08b02aec702182b` | yes |
| `regev_lab_cell_cycle_genes.txt` | Tirosh et al., *Science* 2016 cell-cycle genes (43 S phase + 54 G2/M), as used by the Seurat and scanpy tutorials. From `https://www.dropbox.com/s/3dby3bjsaf5arrw/cell_cycle_vignette_files.zip` (linked from the scanpy cell-cycle how-to) | 97 genes; zip SHA-256 `6557fe2a2761d1550d41edf61b26c6d5ec9b42b4933d56c3161164a595f145ab` | `eb666ba4f7b7a8b2845e1586d42687feaf813e9fa1fdadba89dacd4093411ac0` | yes |
| `CRISPRInferredCommonEssentials.csv` | DepMap Public 26Q3, downloaded by hand from depmap.org (Data → All files; the download API answers scripts with a verification page). Rows are `SYMBOL (Entrez ID)` | 26Q3, 2,263 genes, all mapped to Ensembl via HGNC symbols | `149e173a83545f296a933ecaab337c2842b59900d4dc32e84f08569112b43613` | yes (31 KB) |
| `hart_CEGv2.txt` | **Fallback only**, used if the DepMap file is missing. Hart et al., *G3* 2017, core essential genes (CEGv2), `https://raw.githubusercontent.com/hart-lab/bagel/master/CEGv2.txt` | 684 genes | `1b1df46f829e2c47dc8a4c164f60f5f1dc67513bafba7d8b9609421e0c75d27e` | yes |

## Deviations from PLAN §8

- **DepMap is used, as PLAN says.** It was first replaced by Hart CEGv2 because DepMap's download blocks scripts. The file was then downloaded by hand (28 Nov) and the switch made. Comparison before switching:
  - 671 of Hart's 681 mapped genes are also DepMap essentials; DepMap adds 1,592 more.
  - The same 4 S6 positives are in both lists (DHODH, HDAC3, NCBP1, NCBP2).
  - No key IBD gene is in DepMap essentials (TNF, JAK1/2, TYK2, IL23R, S1PR1, ITGA4/B7, NOD2, PTGER4 and others checked).
  - The extra trial targets DepMap catches belong to broad immunosuppressants or other non-positive drugs: DHFR (methotrexate), IMPDH2 (mycophenolate), PPIA (cyclosporine), HMGCR, RRM2, DNA polymerases, mitochondrial complex I (NDUF*).
- **The "ambient" genes are not removed.** See PLAN §8 and `src/filters/README.md`.

## Not used

- The HGNC "Mitochondrial ribosomal proteins" groups (MRPL/MRPS): they are nuclear-encoded and not the cytoplasmic ribosomal proteins PLAN means. Those that are core essential are demoted by the essential rule instead.

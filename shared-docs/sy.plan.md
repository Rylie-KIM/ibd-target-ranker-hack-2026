# IBD Target Ranker: team concept guide

> Imperial BioHack, Helical track (28–29 Nov 2026). This guide gets a teammate who has never seen the data, models or method up to speed in about 30 minutes.
> All numbers come from the actual data file (`data/IBDverse_TI_atlas_300k_cells.h5ad`). **(inferred)** marks points Helical has not stated officially.

## Contents

0. [One-page summary](#0-one-page-summary)
1. [Task and scoring](#1-task-and-scoring)
2. [Data: where the counts come from](#2-data-where-the-counts-come-from)
3. [Data file structure (AnnData)](#3-data-file-structure-anndata)
4. [Cell types in the data](#4-cell-types-in-the-data)
5. [Foundation models: sentences, masked prediction, embeddings](#5-foundation-models-sentences-masked-prediction-embeddings)
6. [In silico perturbation: switching genes off and measuring the shift](#6-in-silico-perturbation-switching-genes-off-and-measuring-the-shift)
7. [Cell–cell communication (ligand–receptor)](#7-cellcell-communication-ligandreceptor)
8. [The hidden answer list and our blind spots](#8-the-hidden-answer-list-and-our-blind-spots)
9. [Genes to exclude](#9-genes-to-exclude)
10. [Rank fusion: combining several rankings](#10-rank-fusion-combining-several-rankings)
11. [Models, Helical MCP and credits](#11-models-helical-mcp-and-credits)
12. [External databases](#12-external-databases)
13. [Building the pipeline: all options and methods](#13-building-the-pipeline-all-options-and-methods)
14. [Glossary](#14-glossary)
15. [Open questions](#15-open-questions-ask-on-site)

---

## 0. One-page summary

```
  IBD atlas (.h5ad)                                          Submission
  300k cells × 33.5k genes                                   rank,gene
        │                                                     1,OSMR
        ├─▶ ① DE (patient-level pseudobulk) ───── ranking A ─┐  2,IL1B
        │      "genes that change most in disease"           │  ...
        │                                                    │  100,....
        ├─▶ ② Perturbation (Geneformer, scGPT) ─ ranking B ─┼─▶ ⑤ rank fusion ─▶ ④ filters ─▶ top-100 CSV
        │      "genes whose knockout moves cells             │                   (excluded genes,
        │       toward healthy"                              │                    druggability)
        └─▶ ③ Ligand–receptor ─────────────────── ranking C ─┘
               "macrophage ↔ fibroblast signalling loop"
```

**The core problem:** "genes that change most in disease" (DE) are not the same as "genes whose blocking would make the disease better" (good targets). Steps ② and ③ close that gap.

---

## 1. Task and scoring

- **Submission**
  - A CSV ranking the **top 100 IBD drug-target genes** (`rank, gene`; gene symbol or Ensembl ID).
  - A short biological rationale (about half a page).
- **Two submissions allowed**; the better score counts. Deadline: Sunday 12:00.

| Item | Points | What is judged |
|---|---|---|
| Hit recovery: overlap | 35 | How many of our top 100 are on Helical's **hidden list** of IBD targets (genetic, clinical and experimental evidence) |
| Hit recovery: ranking quality | 15 | How **high** we place the hits |
| Functional score | 25 | How **broadly** the 100 genes cover IBD biology (one pathway only probably scores badly, inferred) |
| Biological rationale | 25 | Data use, model use, ranking logic, which genes we avoid, one worked example target |
| Baseline | — | A plain DE ranking is on the leaderboard from the start; we must beat it |

**"Target" has two meanings here**

| | Drug target | ML target |
|---|---|---|
| Meaning | The **protein** a drug acts on, and the **gene** that encodes it | The value a model is trained to predict |
| In this project | **What we submit.** e.g. the OSMR gene (the OSM receptor protein) | The masked gene during pre-training (section 5.3) |
| Is it a sequence? | **No.** We submit gene names. The data contains no DNA/RNA sequence | — |

---

## 2. Data: where the counts come from

Each number in `X` (a **count**) means **"how many mRNA molecules of this gene were captured from this cell"**. The platform is 10x Genomics 3′ v3.

```
① Gut biopsy                   ② Enzymes break the tissue     ③ One cell + one barcoded bead
   (terminal ileum)               into single cells              go into one oil droplet
   ┌──────────┐                   ● ● ● ●                     ( ●+◎ )  ( ●+◎ )  ( ●+◎ )
   │ ~~~~~~~~ │  ─────────▶        ● ● ●       ─────────▶      cell A    cell B    cell C
   └──────────┘

④ The bead tags every mRNA molecule in its cell with two labels
     mRNA ──[cell barcode: "cell A"]──[UMI: unique molecule ID "#7f3a"]
     → if the same molecule is sequenced several times, the same UMI means it is counted once

⑤ Sequencing → each read is mapped to a gene (CellRanger) → count unique UMIs per (cell, gene)

           COL1A1   MMP3   OSMR   IL1B   ...
   cell A     12       3      4      0
   cell B      0       0      0      7      ← one row of X
```

**Things to know**

- Only about **10–30% of the mRNA in a cell is captured**. A count of 0 does not prove the gene is off (this is called dropout).
- In the focus cells, a typical cell has about **2,400 UMIs and 1,100 detected genes** (medians). The other ~32,000 genes are 0.
- **Detection** means count ≥ 1. "Detection 31%" means 31% of the cells in that group have at least one count of the gene.
- Cells differ in total captured RNA, so we normalise before comparing them, for example by scaling each cell to 10,000 total counts and taking the log.

One real cell (a fibroblast from a Crohn's patient with active inflammation; 5,506 UMIs, 2,392 genes detected):

```
gene     count      gene     count
MALAT1     72       RPL39     44
RPS8       55       ACTB      43
B2M        50       RPL11     33
CD74       47       RPL41     33
RPL10      47       ...       ...   (the other ~31,000 genes are 0)
```

The top genes are **genes that are high in every cell** (MALAT1, ribosomal RPL/RPS), not fibroblast genes. This matters for sections 5.1 and 9.

---

## 3. Data file structure (AnnData)

**File location**

- Local: `data/IBDverse_TI_atlas_300k_cells.h5ad` (2.2 GB, not in git)
- Download: `https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad`
- SHA-256 `cf1fbbb1…a979a`, checked

`.h5ad` is the **AnnData** format; inside, it is an HDF5 file (a file with a folder structure).

```
                                    var  (33,538 genes = column information)
                                    ┌─────────────────────────────────────────┐
                                    │ var_names : MIR1302-2HG … COL1A1 … IL1B  │ gene symbol
                                    │ gene_ids  : ENSG00000243485 …            │ Ensembl ID (used by Geneformer)
                                    │ feature_types : Gene Expression          │
                                    └─────────────────────────────────────────┘
  obs (300,000 cells = row information)        X  (cells × genes = counts)
  ┌────────────────────────────┐    ┌─────────────────────────────────────────┐
  │ obs_names : cell barcode     │    │        MIR1302-2HG  …  COL1A1  …  IL1B   │
  │ individual_id : donor ID     │    │ cell 1      0       …    12    …    0    │
  │ condition : Healthy / …      │◀──▶│ cell 2      0       …     0    …    7    │
  │ label : Fibroblasts / …      │    │   …                                       │
  │ cohort, sex, age, lots …     │    │ 300,000 rows × 33,538 columns, 91% zeros  │
  └────────────────────────────┘    └─────────────────────────────────────────┘

  uns    : source notes (E-MTAB-16999, "X is raw counts")
  layers / obsm / obsp / varm / varp : all empty
           → no normalised values, PCA, UMAP or embeddings; we compute what we need.
```

**Rule:** `X[i, j]` is the count of gene j (row j of `var`) in cell i (row i of `obs`).

### 3.1 X is stored as a sparse matrix (CSR)

- The table has 10 billion cells, but only **908.4 million (9%) are non-zero**.
- Storing every zero would need about 40 GB of memory; CSR stores only the non-zero values.

**Analogy:** a register that lists only the absentees. If 3,000 of 30,000 students are absent, you write down only their numbers and reasons, not 30,000 lines.

A small example with 3 cells and 6 genes:

```
gene number →     0       1      2      3      4      5
                ACTB   COL1A1  MMP3   OSMR   IL1B   CD163
cell 0 (fibro)     0      12      0      4      0      0
cell 1 (macro)     3       0      0      0      7      2
cell 2 (fibro)     0       9      1      0      0      0
```

Drop the zeros and write the non-zero entries left to right, top to bottom:

```
            ┌─ cell 0 ─┐ ┌──── cell 1 ────┐ ┌─ cell 2 ─┐
data    = [  12,    4,    3,    7,    2,     9,    1  ]   ← the non-zero values
indices = [   1,    3,    0,    4,    5,     1,    2  ]   ← which gene column each value is in
indptr  = [ 0,          2,                5,          7 ]   ← where each cell starts and ends in data
```

**Reading cell 1 back**

1. `indptr[1] = 2` and `indptr[2] = 5`, so cell 1's values are `data[2:5]` = `[3, 7, 2]`.
2. The matching `indices[2:5]` = `[0, 4, 5]`: genes 0 (ACTB), 4 (IL1B) and 5 (CD163).
3. So cell 1 is `ACTB=3, IL1B=7, CD163=2`, and every other gene is 0.

- The table has 18 entries; CSR stores 7. In the real file, 908 million instead of 10 billion.
- `anndata` and `scanpy` handle this for us. What matters is why the file is small and why we load only the cells we need.

Even in sparse form, loading everything takes about 7 GB. **Load only the cells you need.**

### 3.2 obs columns (information attached to each cell)

| Column | Values | Our use |
|---|---|---|
| `condition` | `Healthy` / `CD_uninflamed` / `CD_inflamed` | **Main comparison groups** |
| `label` | 57 fine cell types | **Pick the cells to analyse** |
| `category` | 8 major lineages (Myeloid, Mesenchymal, T cell …) | Coarse filter |
| `individual_id` | 343 donors | Pseudobulk unit; donor balancing |
| `cohort` | `Discovery` / `Replication` | Build the ranking on one, check it on the other |
| `sex`, `age_binned_10` | Sex, age band (20–70) | Covariates |
| `chip_lot`, `gem_lot`, `bead_lot`, `enzyme_lot_BLP`, `bead_version`, `chip_version` | 10x reagent lots | Batch-effect covariates |
| `disease_status`, `ti_ses_inflamed` | The columns `condition` was built from | Use `condition` instead |
| `atlas` | `atlas70` / `not_atlas70` | ⚠️ A sample-set flag from the original paper; its meaning is not documented, so do not use it |
| `sanger_sample_id`, `biopsy_type`, `f2_f1_ratio` | Sample ID etc. | Rarely needed |

Most columns are stored as categoricals: a list of unique values (`categories`) plus one number per cell (`codes`), which saves space.

### 3.3 Where this file comes from

- **IBDverse** is an atlas of 1.18 million cells from 343 terminal-ileum biopsies (*Nature Genetics* 2026; ArrayExpress E-MTAB-16999).
- An **atlas** is a reference dataset that catalogues which cells exist in a tissue, collected from many people and labelled, like a map book.
- For the hackathon, **300,000 cells** were sampled, keeping every focus cell (fibroblasts, macrophages, monocytes).
- Donors: 232 healthy and 111 Crohn's disease (64 inflamed, 47 uninflamed).
- **No ulcerative colitis patients.** This is Crohn's disease, terminal ileum only.

### 3.3a The original authors' code: our baseline reference

**Repository:** [github.com/andersonlab/sc_ti_atlas](https://github.com/andersonlab/sc_ti_atlas) (Anderson lab, Wellcome Sanger Institute). It holds the code behind the IBDverse paper (Krzak, Alegbe, Taylor, Jones et al.; preprint 2024, *Nature Genetics* 2026), i.e. the team that **made our dataset**. Our `cohort`, `condition` and `label` columns come from their work.

```
sc_ti_atlas
├── configs/dge/                          ← their DE settings                     ★ basis of our baseline (P1a)
│     params__TI-fr005-case-control.yml      (CD vs Healthy per cell type)
│     params__TI-fr005-cds_only.yml          (within CD: inflamed vs uninflamed)
│     params__TI-fr005-healthy_only.yml
├── configs/qc_cluster/                   ← QC and clustering settings
├── data/data-variable_gene_filter.tsv    ← 619 genes they exclude                ★ reuse in section 9
├── scripts/differential_abundance.R      ← cell-type proportion test (edgeR)     → P2
├── scripts/run_CELLEX.py                 ← cell-type-specific genes              → P11
├── scripts/train_celltypist.py           ← cell-type classifier
└── submodules: sc_nextflow (QC pipeline), sc_nf_diffexpression (DE pipeline), CELLECT/LDSC (GWAS heritability)
```

**What they did, and what we reuse**

| Their analysis | Their settings | We reuse it in |
|---|---|---|
| **Differential expression** | ① `deseq::pseudobulk::glmGamPoi`: pseudobulk per sample (`sanger_sample_id`), formula `~ n_genes_by_counts + disease_status + sex + age_binned`. ② `mast::singlecell::glmer`: cell-level mixed model, formula `~ n_genes_by_counts + disease_status + sex + age_binned + pct_mito + (1 \| sanger_sample_id)`. Target `disease_status` (Healthy vs CD), run per cell type. Genes kept if mean CP10k ≥ 1. "Inflamed vs healthy" = drop the uninflamed CD donors, and vice versa. Run separately on Discovery, Replication and Full cohorts | **P1a** (baseline replica), P1b, P12 |
| **Pathway enrichment** | fGSEA on Reactome (`c2.cp.reactome`) using the DE statistics | P9, functional-score check |
| **Gene filter** | 619 genes: 459 immunoglobulin, 147 ribosomal, 13 mitochondrial | Section 9 |
| **Differential abundance** | Cell counts per sample × cell type, edgeR + variancePartition | P2 |
| **Heritability** | CELLEX cell-type-specific genes + CELLECT/LDSC with IBD, CD and UC GWAS (de Lange et al. 2017) | P11 |
| **Data** | Full annotated h5ad files, an organoid dataset and the software containers on [Zenodo 14276773](https://zenodo.org/records/14276773) | Not needed now (we have the 300k subset) |

**Do not run their whole pipeline.** It needs Nextflow, Singularity containers and an LSF compute cluster. Copy the **settings and logic** into our own scripts.

**Why it matters:** the leaderboard's "simple DE baseline" is probably close to the authors' own DE (inferred; ask on site). So a replica of their DE (P1a) is our **local estimate of the baseline**: anything we submit must beat it, and running it ourselves shows what "plain DE" ranks high.

### 3.4 Code to open it

```python
import anndata as ad
a = ad.read_h5ad("data/IBDverse_TI_atlas_300k_cells.h5ad", backed="r")  # X stays on disk
a.obs["condition"].value_counts()

fib = a[a.obs["label"] == "Fibroblasts"].to_memory()  # load only the cells you need
fib[:, "OSMR"].X                                       # one gene column
```

Summary script: `.venv/bin/python scripts/explore_data.py data/IBDverse_TI_atlas_300k_cells.h5ad`

---

## 4. Cell types in the data

**The data is not only fibroblasts and macrophages.** All 57 cell types are present. "Focus cells" are the ones Helical asked us to concentrate on.

| category | cells | example labels |
|---|---|---|
| Myeloid | 72,856 | **4 macrophage and 2 monocyte labels**, cDC1, pDCs/cDC2, Mast cells |
| T cell | 68,233 | CD4+ memory, Treg, CD8+ tissue-resident, ILCs … (13 labels) |
| Enterocyte | 59,548 | 12 gut epithelial labels |
| Secretory | 37,907 | Goblet, Tuft, Enteroendocrine … |
| B cell | 25,151 | naive, memory, germinal centre … |
| Plasma B cell | 12,977 | 4 labels |
| Stem cell | 12,042 | 3 labels |
| Mesenchymal | 11,286 | **Fibroblasts**, Endothelial cells, Pericyte cells |

### All 57 cell types (`label`), by lineage (`category`)

★ = focus cell type (every cell kept). Other counts are capped by the subsampling (see 4.2), so **5,742 means "hit the cap"**, not "this many in the tissue".

```
Myeloid (9 types, 72,856 cells)                     Mesenchymal (3 types, 11,286 cells)
├── ★ Macrophages CD163-lo ............ 20,343      ├── ★ Fibroblasts .................... 7,738
├── ★ Monocytes S100A8/9+ ............. 12,496      ├── Endothelial cells ................ 1,864
├── ★ Macrophages ITGA4+ .............. 12,298      └── Pericyte cells ................... 1,684
├── ★ Macrophages CD163-hi ............ 11,336
├── cDC1 (dendritic cells) ............. 5,742      Stem cell (3 types, 12,042 cells)
├── Mast cells ......................... 5,646      ├── Stem cells MKI67+ ................ 5,742
├── ★ Monocytes SOD2+ .................. 2,421      ├── Stem cells OLFM4+ LGR5+ .......... 5,742
├── ★ Macrophages CCL3/4+ CXCL9/10+ .... 2,373      └── Stem cells OLFM4+ .................. 558
└── pDCs/cDC2 (dendritic cells) .......... 201
```

| category | label | cells | What it is (short) |
|---|---|---|---|
| **Myeloid** | ★ Macrophages CD163-lo | 20,343 | Tissue macrophages, low CD163 |
| | ★ Monocytes S100A8/9+ | 12,496 | Inflammatory monocytes recruited from blood; expand strongly in inflamed tissue |
| | ★ Macrophages ITGA4+ | 12,298 | Macrophages expressing integrin α4 (ITGA4) |
| | ★ Macrophages CD163-hi | 11,336 | Resident, anti-inflammatory-leaning macrophages |
| | cDC1 | 5,742 | Conventional dendritic cells type 1 (antigen presentation) |
| | Mast cells | 5,646 | Release histamine and other mediators |
| | ★ Monocytes SOD2+ | 2,421 | Activated monocytes; mostly in inflamed tissue |
| | ★ Macrophages CCL3/4+ CXCL9/10+ | 2,373 | Inflammatory, interferon-responsive macrophages; mostly in inflamed tissue |
| | pDCs/cDC2 | 201 | Plasmacytoid and type 2 dendritic cells |
| **Mesenchymal** | ★ Fibroblasts | 7,738 | Structural cells making collagen and matrix; one label, no subtypes |
| | Endothelial cells | 1,864 | Blood vessel lining (express MADCAM1, OSMR) |
| | Pericyte cells | 1,684 | Cells wrapping small blood vessels |
| **T cell** | T cells CD4+ Treg | 5,743 | Regulatory T cells (suppress inflammation) |
| | T cells CD4+ PASK+ | 5,742 | CD4+ T-cell subset |
| | T cells CD4+ memory | 5,742 | Memory helper T cells |
| | T cells CD4+ memory CXCR6+ | 5,742 | Tissue memory helper T cells (main TNF and IL23R source in our data) |
| | T cells CD4+ naive | 5,742 | Naive helper T cells |
| | T cells CD4- CD8- | 5,742 | Double-negative T cells |
| | T cells CD4- CD8-lo | 5,742 | Double-negative / low-CD8 T cells |
| | T cells CD8+ TRGC2+ | 5,742 | CD8+ T cells with γδ-like features |
| | T cells CD8+ tissue-resident | 5,742 | Killer T cells resident in the gut |
| | T cells gd | 5,742 | γδ T cells |
| | T cells CD8+ GZMK+ | 4,475 | Killer T cells expressing granzyme K |
| | T cells CD4+ LEF1+ | 3,838 | Naive-like helper T cells |
| | ILCs | 2,499 | Innate lymphoid cells (high IL23R, IL1R1) |
| **B cell** | B cells | 5,742 | B cells |
| | B cells memory FCRL2+ | 5,742 | Memory B cells |
| | B cells naive | 5,742 | Naive B cells |
| | B cells germinal centre/plasmablasts | 5,492 | Activated B cells in lymphoid follicles |
| | B cells activated | 2,433 | Activated B cells |
| **Plasma B cell** | Plasma B cell XBP1/CD38+ … ++++ (4 labels) | 5,742 / 5,742 / 1,325 / 168 | Antibody-secreting plasma cells, by XBP1/CD38 level |
| **Enterocyte** | Enterocytes bottom villus IFI27-lo / IFI27-hi | 5,742 / 4,155 | Absorptive gut lining cells, by position on the villus |
| | Enterocytes mid villus ALDOB+ / IFI27-lo / IFI27-hi | 5,742 / 4,115 / 3,805 | (main TNFSF15 / TL1A source in our data) |
| | Enterocytes top villus | 4,826 | Mature cells at the villus tip |
| | Enterocytes precursor crypt KRT20+ / KRT20++ | 5,742 / 5,742 | Maturing cells leaving the crypt |
| | Enterocytes progenitor crypt OLFM4-hi / OLFM4-lo / GPX2+ | 5,742 / 5,742 / 5,177 | Early progenitors in the crypt |
| | Enterocytes BEST4+ | 3,018 | Specialised BEST4+ absorptive cells |
| **Secretory** | Goblet cells BCAS1+ / bottom / mid / top villus | 5,742 each | Mucus-producing cells |
| | Goblet cells crypt MKI67+ | 3,775 | Dividing goblet cells in the crypt |
| | Tuft cells | 5,003 | Chemosensory cells |
| | Enteroendocrine cells | 4,410 | Hormone-producing cells |
| | Enterochromaffin cells | 1,751 | Serotonin-producing cells |
| **Stem cell** | Stem cells MKI67+ | 5,742 | Dividing stem cells |
| | Stem cells OLFM4+ LGR5+ | 5,742 | Classic intestinal stem cells |
| | Stem cells OLFM4+ | 558 | Stem cells (OLFM4+) |

Descriptions are short summaries from the marker names; the atlas paper (*Nature Genetics* 2026) has the official definitions.

### 4.1 Focus cells (69,005, all kept)

| label | Healthy | CD_uninfl | CD_infl | Donors with ≥ 20 cells (H / U / I) |
|---|---|---|---|---|
| Fibroblasts | 3,698 | 2,060 | 1,980 | 59 / 22 / 33 |
| Macrophages CD163-lo | 8,871 | 4,294 | 7,178 | 129 / 40 / 55 |
| Macrophages CD163-hi | 5,411 | 2,768 | 3,157 | 88 / 36 / 46 |
| Macrophages ITGA4+ | 3,098 | 2,516 | 6,684 | 38 / 31 / 55 |
| Macrophages CCL3/4+ CXCL9/10+ (inflammatory) | 333 | 169 | **1,871** | 3 / 3 / 12 |
| Monocytes S100A8/9+ (inflammatory) | 561 | 1,499 | **10,436** | 5 / 8 / 38 |
| Monocytes SOD2+ | 162 | 208 | **2,051** | 3 / 4 / 11 |

### 4.2 Caveats

1. **The other 50 labels are capped** at 1,915 cells per label per condition.
   - So you **cannot** compare their abundance across conditions.
   - Abundance comparisons are only valid for the focus cells.
2. **Inflammatory monocytes and CXCL9/10+ macrophages barely exist in healthy tissue.**
   - Healthy-vs-inflamed DE within these labels has only 3–5 healthy donors and is unreliable.
   - Treat these cells as the disease state itself, and compare them against healthy macrophages.
3. **The unit of replication is the donor, not the cell.** One biopsy per person means 343 independent samples. Cells from the same donor are not independent.
4. **No labels need excluding.** There are no low-quality or doublet labels (a doublet is two cells in one droplet). Choosing the scope is our decision.

---

## 5. Foundation models: sentences, masked prediction, embeddings

### 5.1 Turning a cell into a "sentence" (tokenisation, Geneformer style)

```
① Cell counts             ② Normalise                           ③ Sort                     ④ Convert to token IDs
                            (divide by the cell's total,
                             then by the gene's "usual level")

MALAT1  72                MALAT1  0.3  (always high)           COL1A1                     [ 812,
RPS8    55     ───▶       RPS8    0.2  (always high)   ───▶    DCN            ───▶        3341,
COL1A1  12                COL1A1  9.1  (far above usual)       MMP3                        1207,
MMP3     3                MMP3    6.4                          OSMR                        5520,
OSMR     4                OSMR    4.0                          …                           … ]
                                                               (up to 2,048 or 4,096 genes)
```

- A **sentence** lists gene names in order of "how unusually high this gene is in this cell". Each gene is one word (token).
- Inside the model these are **numbers (token IDs)**, not strings. Each of the ~20,000 genes has its own ID; the full list is the vocabulary.
- The second division (by the gene's usual level) pushes always-high genes such as MALAT1 and ribosomal genes to the back, so the genes that make this cell distinctive come first.
- **scGPT works differently.** It takes `(gene ID, binned value)` pairs, not a ranked order.

### 5.2 Embedding: from sentence to a vector of numbers

```
token IDs ─▶ [look up a vector for each ID] ─▶ [6–20 transformer layers: genes attend to each other] ─▶ one vector per gene
                                                                                                  │ average
                                                                                                  ▼
                                                       cell embedding = [0.12, -0.83, 0.05, … ] (hundreds of numbers, e.g. 512)
```

- A **cell embedding** summarises one cell as a few hundred numbers. Cells of the same type and state get similar numbers.
- A **gene embedding** summarises one gene in the context of a cell.
- **This is not an "RNA sequence embedding".**
  - The right name is **cell embedding** (single-cell transcriptome embedding).
  - "RNA sequence embedding" refers to models that read A/C/G/U nucleotide sequences (such as Helix-mRNA).
  - Our data has no sequences, only counts per gene.

### 5.3 Masked prediction: how the model was pre-trained

**Training data**

| Model | Pre-training data |
|---|---|
| Geneformer v1 | About 30 million public human single-cell transcriptomes, many tissues |
| Geneformer v2 | About 100 million cells |
| scGPT | About 33 million human cells from CELLxGENE |

```
One training step

input sentence :  COL1A1   DCN   [MASK]   LUM   COL3A1   …      ← about 15% of tokens hidden
                           │
                  Transformer: the [MASK] position builds a vector by attending to the other genes
                           │
                  probability for each of the ~20,000 genes in the vocabulary (softmax)
                           │
         COL1A2 0.61 │ COL6A1 0.12 │ IL1B 0.0001 │ …
                           │
answer (ML target) : COL1A2  ← the gene that was really there
                           │
         compute the error (cross-entropy) → nudge the weights so the right answer gets more probability
                           │
         repeat over tens of millions of cells
```

- The **ML target** is not a column in a dataset. It is **the hidden gene itself**. No human labels are needed, which is why this is called self-supervised learning.
- What the model ends up knowing is **which genes appear together** (correlation, co-expression), e.g. "if COL1A1, DCN and LUM are present, COL1A2 is too".
- **Limitation:** it knows what goes together, not what causes what. IL1B and S100A8 are both high in inflammatory monocytes; the model cannot tell whether IL1B drives inflammation or just marks it.

### 5.4 What "cells cluster in space" means

Treat the few hundred numbers as coordinates, and each cell becomes a point in space. To make this visible, use just two real genes, COL1A1 and S100A8, as coordinates:

```
 S100A8
 (monocyte marker)
   5 │   ▲ ▲              ▲ inflammatory monocytes
   4 │  ▲   ▲
   3 │   ▲
   2 │
   1 │
   0 └──────────────■──■──■────■──────▶ COL1A1 (fibroblast marker)
     0        1        2        3       ■ fibroblasts
```

- Cells of the same type sit **close together (a cluster)**.
- Real embeddings have ~512 dimensions, so we project them to 2D with UMAP to look at them.
- If the model has learned well, healthy and inflamed fibroblasts also sit in slightly different places.

---

## 6. In silico perturbation: switching genes off and measuring the shift

**Perturbation** is deliberately changing a cell (here, switching a gene off). **The change in distance is how we measure its effect.** In short: switch off, run the model again, measure how far the cell moved toward healthy.

### 6.1 Switching a gene off: set one column to 0 in a copy

```
Original: inflamed fibroblasts             Copy: OSMR switched off
cell  COL1A1 MMP3 OSMR CHI3L1              cell        COL1A1 MMP3 OSMR CHI3L1
f1      12    3    4    2        copy       f1__OSMR      12    3    0    2
f2       9    1    2    0      ───────▶     f2__OSMR       9    1    0    0     ← only this column set to 0
f3      15    5    6    1                  f3__OSMR      15    5    0    1

sentence:  COL1A1 DCN MMP3 OSMR CHI3L1 …  ──▶  COL1A1 DCN MMP3 CHI3L1 …   (OSMR drops out of the sentence)
```

- Only the **copies** of the disease cells are edited. The originals stay unedited as the control.
- The edited cells then go **through the already-trained model again to get new embeddings.** This is inference, not training.
- A gene that is barely expressed changes nothing when switched off, so it gets no score. For example, TNF is detected in only 1–3% of focus cells.

### 6.2 One combined file, one embedding run per model

| Block | Cells | `perturbation` column |
|---|---|---|
| Reference | Healthy cells, unedited | `reference` |
| Control | Inflamed cells, unedited | `control` |
| One per gene | Copy of the controls with that gene set to 0 | `OSMR`, `IL1B`, … |
| Null | Copy of the controls with a **random, expression-matched gene** set to 0 | `null_1`, … |

- Upload this file to Helical and run `triggerEmbedding` once per model.
- Why the null: removing any gene moves a point a little. A real effect has to move it **more** than a random gene does.

### 6.3 The centroid and the distance

```
               embedding space (fibroblasts only, drawn in 2D)

        ○ ○  ○                                   ○ healthy fibroblasts (reference)
      ○   H   ○ ○      H = mean of the healthy cells' coordinates = "healthy centroid"
        ○  ○ ○
            ▲
            │ B (distance after knockout)
            │
            ◆ ←──── cell with OSMR switched off (f1__OSMR)
            ┊
            ┊ moved
            ┊                                     ● inflamed fibroblast (control)
            ● f1 ─────── A (original distance) ───▶ H

   shift = (A − B) / A      > 0 means it moved toward healthy
```

- The **centroid** is the average embedding of the healthy cells of one cell type, the group's "representative position". Compute it separately for each cell type.
- Distance is usually **cosine distance** (how different the directions of two vectors are).
- **Gene score** = mean shift for the gene − mean shift for the null genes.
- **Identity check:** a perturbed cell should still be closest to its own cell type. A fibroblast that "looks healthier" because it stopped looking like a fibroblast is a false hit.
- **Agreement across models:** prefer genes that beat the null in both Geneformer and scGPT.

### 6.4 Is there anything better than plain distance?

Yes. Plain distance rewards **sideways movement** that happens to bring a cell closer to the centroid.

```
          H (healthy centroid)
          ▲
          │  disease axis: direction from disease centroid D to healthy centroid H
          │
      ↗   │   ← both moved the same distance, but
   ◆      │      ◆ moved sideways, off the axis; ◇ moved along the axis toward healthy
          ◇
          │
          D (disease centroid)
```

| Method | Idea | Pros and cons |
|---|---|---|
| ① Distance (baseline) | Did the distance to the healthy centroid shrink? | Simple; also rewards sideways movement |
| ② **Disease-axis projection** | Measure only the part of the movement along D → H | Only counts disease-related change. **Recommended** |
| ③ **Classifier probability shift** | Train a disease-vs-healthy classifier (logistic regression) on embeddings; measure how much P(disease) drops after the knockout | Easy to explain ("P(disease) went from 0.9 to 0.6"). Split by donor to avoid overfitting. **Recommended** |
| ④ kNN neighbour fraction | Did the share of healthy cells among the perturbed cell's nearest neighbours go up? | Robust to cluster shape; heavier to compute |
| ⑤ Fine-tune first | Fine-tune the model on disease/healthy labels so it is sensitive to disease, then apply ①–③ | Close to Helical's "disease-tailored" approach; costs many credits |
| ⑥ Expression-predicting models | Predict the **expression change** itself (e.g. PerturbGen) and check whether it reverses the disease signature | Most direct to interpret. The MCP's PerturbGen is trained on LPS-stimulated macrophages and covers only 1,856 genes |

**Recommendation:** compute ①, ② and ③ from the same embeddings (no extra credits) and put genes where all three agree first.

### 6.5 Choosing the reference point (we decide it)

The model does not give us a "healthy" point; **we define it**, and the ranking depends on that choice. State it in the rationale. There are four decisions.

**1. Which cells count as "healthy"**

Rule: use **`Healthy` cells of the same cell type**. Mixing cell types would make "the cell turned into a different cell type" look like "the cell got healthier".

| Disease cells (control) | Reference | Why |
|---|---|---|
| Inflamed fibroblasts | Healthy fibroblasts (3,698 cells, 59 donors with ≥ 20 cells) | Direct match |
| Inflamed macrophages CD163-lo / CD163-hi / ITGA4+ | Healthy cells of the same label | Direct match |
| **Monocytes S100A8/9+, Macrophages CCL3/4+ CXCL9/10+** | ⚠️ **Healthy resident macrophages (CD163-hi/lo)** | These states barely exist in healthy tissue (3–5 healthy donors), so the target direction is "disease state → normal tissue macrophage" |

**2. How to summarise the healthy cells as one point**

```
healthy cell embeddings          how to summarise
   ○ ○  ○
 ○   ○   ○ ○        ①  plain mean (centroid)                 : simplest, the default
   ○  ○ ○           ②  mean of per-donor means               : one donor with many cells cannot dominate  ← recommended
       ○○○○○○       ③  the whole distribution (kNN, classifier): a "healthy region", not one point
   (one donor's cells bunched together)
```

Donor balance matters: one healthy donor may give 300 fibroblasts and another 5. A plain mean then mostly describes the first donor. Average within each donor first, then average the donor means.

**3. Define a disease point too**

Build the disease centroid D the same way from `CD_inflamed` cells. The **D → H axis** lets us measure movement along the disease direction only (method ② in 6.4), not sideways movement.

**4. Rules that keep it fair**

- **One reference per model.** Geneformer and scGPT spaces are different; never mix them.
- **Same run.** Put the reference cells in the same perturbation file so they are embedded in the same pass.
- **Match batches.** Sample reference and disease cells with a similar `chip_version` mix, so reagent differences are not mistaken for disease.
- **Check across cohorts.** Build the reference from Discovery donors and confirm the ranking holds with a reference built from Replication donors.
- **Check that the space separates disease from health first.** Before any knockout, train a disease-vs-healthy classifier with donor-level cross-validation. If accuracy is near 50%, the model does not see the disease, and distance scores mean nothing.

**Recipe (per cell type)**

```
reference = 300 Healthy cells, sampled evenly across donors
H = mean of per-donor means (Healthy);  D = same for CD_inflamed
check: logistic regression Healthy vs CD_inflamed, donor-level CV → continue only if accuracy ≥ 70%
score = ① distance drop, ② movement along D→H, ③ drop in P(disease) → margin over the null genes
```

### 6.6 What is the "target" of the perturbation step?

In machine learning, the **target column** is the column holding the answer a model is trained to predict (also called y or label); the other columns are inputs (features, X).

```
        inputs (features, X)                    answer (target column, y)
cell    COL1A1  MMP3  OSMR  IL1B  ...      │    condition
c1        12     3     4     0             │    CD_inflamed
c2         9     0     1     0             │    Healthy
```

The perturbation step **trains nothing**, so it has no target column. Here is what plays that role at each stage:

| Stage | What the model predicts / what we compare against | Who does it |
|---|---|---|
| ① Pre-training (Geneformer, scGPT) | The **masked gene** (fill in the blank) | Already done by the model authors |
| ② Running the perturbation | **No target.** Input: cells with a gene switched off; output: embeddings | Us (inference only) |
| ③ Scoring by distance | Not a target but a **reference point**: the healthy centroid (6.5) | Us |
| ③b Scoring with a classifier | Classifier target column = **`condition`** | Us (a small logistic regression) |
| P6 fine-tuning | Target column = **`condition`** (the `labels` argument of `triggerFinetuning`) | Us |
| P7 PerturbGen | Its training target was **future expression** (6 h and 10 h after LPS), so it outputs predicted expression, not coordinates | Model authors |

⚠️ **Target column ≠ drug target.** "Target column" is an ML term (e.g. `condition`). A "drug target" is the gene a drug acts on (e.g. OSMR), which is what we submit.

### 6.7 How DE and perturbation relate

- **DE in one line:** within one cell type, find the genes whose expression differs significantly between disease and healthy (e.g. MMP3 is 3× higher in inflamed fibroblasts, beyond chance).
- **Perturbation in one line:** switch a gene off in disease cells, run them through the foundation model again, and measure how far they move toward healthy cells (e.g. inflamed fibroblasts with OSMR = 0 move toward the healthy fibroblast cluster).
- **Relationship:** DE is **observation** ("what changed?"); perturbation is a **simulated intervention** ("what, if blocked, brings the cell back?").

**1. In order: DE feeds candidates to perturbation**

```
20,000 genes ──▶ DE: a few hundred genes changed in disease ──▶ Perturbation: which of them move cells toward healthy ──▶ ranking
                 (fast, free)                                    (slow, costs credits, so it needs a short list)
```

**2. In meaning: separating causes from consequences**

DE genes mix **causes** and **consequences** of disease. In a burning house, smoke is an observed change (DE), but removing smoke does not put out the fire. Perturbation asks what, if removed, puts out the fire.

**3. Four outcomes**

| | **Perturbation effect large** | **Perturbation effect small** |
|---|---|---|
| **DE high** | ✅ Strongest candidate (changed, and blocking it reverses the state) | ⚠️ Probably a consequence (e.g. stress-response genes) |
| **DE low** | 💡 Candidate DE missed (receptors and signalling hubs whose level barely changes) | ❌ Drop |

Perturbation is still a prediction from correlations the model learned, so it gives hypotheses, not proof of cause.

---

## 7. Cell–cell communication (ligand–receptor)

### 7.1 Terms

| Term | Meaning |
|---|---|
| macrophage | Immune cell that eats microbes and debris and releases signals |
| monocyte | Blood cell that enters tissue and becomes a macrophage |
| fibroblast | Structural (stromal) cell that builds the tissue scaffold |
| **ligand** | Signalling molecule a cell releases (a **cytokine** for immune signals, a **chemokine** for signals that recruit cells) |
| **receptor** | Protein on the receiving cell's surface that binds the ligand |
| ligand–receptor pair (L–R pair) | A ligand and its receptor, e.g. OSM–OSMR |
| cell–cell communication (CCC) | Signalling between cells (intercellular signalling) |
| sender / receiver cell | The cell that releases the ligand / the cell that has the receptor |
| paracrine signalling | Signalling to nearby cells |

### 7.2 How the two cell types interact: the Crohn's loop

- **Macrophages:** immune cells that clear microbes and dead cells and release cytokines when they sense danger. Blood **monocytes** enter the gut and become macrophages.
- **Fibroblasts:** build the gut wall scaffold; they make collagen and other extracellular matrix (ECM).

```
   blood monocyte ──(enters gut)──▶ inflammatory macrophage / monocyte
                                        │
                                        │  releases ligands: IL1B, OSM, TNF
                                        ▼
                         receptors on the fibroblast: IL1R1, OSMR, TNFRSF1A
                                        │
                                        │  becomes an "inflammatory fibroblast"
                                        ▼
                ┌──── releases chemokines (CXCL1, CXCL8 …) ──▶ recruits more monocytes ──┐
                │                                                                       │
                │     MMP3, IL11, collagen ──▶ tissue damage, fibrosis, strictures       │
                │                                                                       │
                └──────────────────────────── the loop keeps turning ◀──────────────────┘
```

### 7.3 Evidence in our data

"Detection" = share of cells in the group with at least one count of the gene.

| Sender (ligand) | Healthy → CD_inflamed | Receiver (receptor) | Healthy → CD_inflamed |
|---|---|---|---|
| OSM, Monocytes S100A8/9+ | 4% → **15%** | OSMR, Fibroblasts | 31% → **51%** |
| IL1B, Monocytes S100A8/9+ | 24% → **42%** | IL1R1, Fibroblasts | 67% (inflamed) |

**Why this supports the loop**

- More cells are **sending** the signal, and in the same tissue the **receivers** are ready (and increasing). So signalling between them becomes more likely.
- It is evidence of **potential**, not proof: this data cannot show that the proteins actually bind, or that the two cells sit next to each other.

**Why ligand–receptor genes get a bonus**

1. **They are close to the cause.** Cutting one link can calm both cell types.
2. **They are easy to drug.** Ligands and receptors sit outside the cell, so antibodies can block them.
3. **Many approved IBD drugs are exactly this kind of target.**
   - infliximab blocks TNF
   - ustekinumab blocks IL-12 and IL-23
   - vedolizumab blocks α4β7 integrin
   - anti-TL1A drugs are in clinical trials

   So the hidden list is probably rich in these genes (inferred).

### 7.4 Why DE alone misses them

```
DE (one cell type at a time)                    L–R analysis (pairs of cell types)

 macrophage DE list      fibroblast DE list         macrophage ──OSM──▶ OSMR── fibroblast
 1. S100A8               1. MMP3                    "sender up, receiver present"
 2. IL1B                 2. CHI3L1                  → score the pair as a whole
 3. OSM                  …
 …                       87. OSMR  ← small change, ranked low
```

- DE only says which genes changed in which cell type. **It does not know that OSM and OSMR are partners.**
- A receptor can be a good target even if its own expression barely changes: block it and the rising ligand has nowhere to land. DE pushes such receptors down the list.

### 7.5 How ligands appear in our data

- **They are not marked.** OSM is just another column of `X`.
- External **L–R databases** (CellPhoneDB, CellChatDB, OmniPath) tell us which genes are ligands and receptors.
- We then score each pair as "ligand expression in cell type A × receptor expression in cell type B", using tools such as LIANA or CellPhoneDB.

---

## 8. The hidden answer list and our blind spots

**Analogy:** the exam covers the whole textbook, but we read two chapters closely (fibroblasts and macrophages). The hidden list was built from whole-body evidence, so some well-known targets are hard to see in our focus cells.

Top three cell types by detection rate, in CD_inflamed cells, from our data:

| Gene (drug) | Where it is detected | In focus cells |
|---|---|---|
| TNF (infliximab) | CD4+ memory CXCR6+ T 42%, germinal-centre B 37%, ILCs 32% | 1–3% |
| IL23A (risankizumab etc.) | ≤ 6% anywhere | almost 0 |
| IL12B (ustekinumab) | CXCL9/10+ macrophages 1%, cDC1 1% | almost 0 |
| TNFSF15 (TL1A, in trials) | **gut epithelial cells** 26–32% | fibroblasts 16% |
| IL23R | ILCs 84%, CD4+ memory T 72% | almost 0 |
| ITGA4 (vedolizumab) | ITGA4+ macrophages 91%, CD8+ T 85% | high in some macrophages |
| MADCAM1 (the integrin's partner) | endothelial cells 38% | — |
| IL1B | CXCL9/10+ macrophages 83%, SOD2+ monocytes 74% | ✅ clearly visible |
| OSMR | endothelial cells 57%, fibroblasts 51% | ✅ clearly visible |

**What this means**

- If DE or perturbation is run on focus cells only, likely hits such as TNF, IL23A and IL23R will not rise to the top.

**What to do**

- In the L–R analysis, include **ligands from other cell types in the same file (T cells, epithelium …) whose receptors are on fibroblasts or macrophages**.
- Blend in external evidence (section 12), if the rules allow it.

---

## 9. Genes to exclude

These are general rules for the brief's "avoiding certain genes"; the exact list has not been published. Counts are out of the 33,538 genes in our data.

| Family | Count | Examples | Why exclude |
|---|---|---|---|
| Ribosomal RPL/RPS | ~100 | RPL11, RPS8 | Protein-making machinery in every cell; blocking kills all cells |
| Mitochondrial ribosomal MRPL/MRPS | 80 | MRPL20 | Same reason |
| Mitochondrial MT- | 13 | MT-ND1, MT-CO1 | Energy production; also a sign of damaged cells |
| Haemoglobin | 10 | HBB, HBA1 | Red-blood-cell contamination |
| Histones | 84 | HIST2H3D | DNA packaging; cell division |
| Immunoglobulin IG | 397 | IGKC, IGHG1 | Antibody genes; not targets |
| T-cell receptor TR | 234 | TRBC1, TRAC | Same reason |
| lncRNA and unannotated genes | ~12,700 | AL627309.1, LINC00861, MALAT1, NEAT1 | Do not make proteins, so no drug can bind them |
| Stress and dissociation response | ~70 | HSPA1A, FOS, JUN | Caused by tissue processing |
| Housekeeping | — | ACTB, GAPDH, B2M, EEF1A1 | Needed by every cell; unrelated to disease |
| Essential genes (DepMap common essentials) | ~2,000 | POLR2A, PSMA1 | Blocking them is toxic |
| Sex-linked genes | — | XIST, RPS4Y1, DDX3Y | Reflect sex, not disease |
| Cell cycle | — | MKI67, TOP2A | Not disease-specific |

⚠️ **Careful with name patterns:** removing everything that starts with `RPS` also removes **RPS6KA1**, a druggable kinase. Use an exact pattern (e.g. `^RP[LS]\d+[AXY]?\d*$`) and check the result by eye.

**Ready-made list from the atlas authors:** [`data/data-variable_gene_filter.tsv`](https://github.com/andersonlab/sc_ti_atlas/blob/main/data/data-variable_gene_filter.tsv) lists 619 genes they excluded (459 immunoglobulin, 147 ribosomal, 13 mitochondrial), with Ensembl IDs. Start from it, then add the other families above. In the rationale: "we used the atlas authors' gene filter, extended with …".

**No cell labels need excluding** (see 4.2).

---

## 10. Rank fusion: combining several rankings

**Why:** each method scores in different units (DE: log fold change; perturbation: shift in distance). Numbers in different units cannot be added, so we **convert each to a rank and combine the ranks**.

**Reciprocal Rank Fusion (RRF):** score = Σ 1 / (k + rank), usually with k = 60.

| Gene | DE rank | Perturbation rank | L–R rank | RRF score | **Final** |
|---|---|---|---|---|---|
| OSMR | 3 | 1 | 1 | 1/63 + 1/61 + 1/61 = **0.0487** | **1** |
| IL1B | 4 | 2 | 2 | 0.0479 | 2 |
| TNFSF15 | 5 | 3 | 3 | 0.0471 | 3 |
| MMP3 | **1** | 4 | none | 1/61 + 1/64 = 0.0320 | 4 |
| CHI3L1 | 2 | 5 | none | 0.0315 | 5 |

- MMP3 was first in DE but ends up fourth, because only one method ranked it high.
- OSMR is near the top in **all three** methods, so it ends up first.
- What you can tune:
  - Method weights: `w / (k + rank)`
  - k: a smaller k gives the very top ranks more influence.
- A gene missing from a method's ranking gets 0 for that term.

---

## 11. Models, Helical MCP and credits

### 11.1 Available models (from `listModels`, 2026-11-28; 23 models)

| Family | Model | Decision |
|---|---|---|
| Geneformer v2 | **`gf-12L-38M-i4096`** | **Main model.** Our raw counts and Ensembl IDs match its input. In the scFME benchmark the second-generation Geneformer did best at perturbation. 9e-6 credits per cell |
| scGPT | **`scgpt`** | **Cross-check.** Different input encoding (binned values). 8e-6 credits per cell |
| Other Geneformer | `gf-6L-10M`, `gf-12L-40M` (-CZI-CellxGene), `gf-12L-104M`, `gf-20L-151M`, `gf-18L-316M` | For size comparisons |
| Skip | 2 `-CLcancer` models | Tuned on cancer data |
| Skip | 3 TranscriptFormer models, `c2s_2b` | 20–40× the price per cell |
| Skip | `nicheformer` | No spatial data, so no advantage |
| Optional | `perturbgen` | Trained on an LPS time course in macrophages; covers only 1,856 genes. Use for macrophages only |
| Skip | 5 `bulkformer-*`, 2 `mouse-*` | Wrong data type |

The base model behind Helical's own pipeline is **not disclosed**; the website only says "pre-trained model B" and "CCI-adapted variant" ([helical.bio/discovery](https://www.helical.bio/discovery)).

### 11.2 MCP workflow

```
 Local (our laptop)                                     Helical platform (MCP)
 ──────────────────                                     ──────────────────────
 ① pick cells + make knockout copies → one .h5ad
                       │
                       └──────────▶ ② initiateDatasetUpload → completeDatasetUpload → registerDataset
                                                │
                                    ③ triggerEmbedding(model=…) ─▶ quote (credits)
                                                │
                                    ④ team agrees → resolveConfirmation(approve)
                                                │
                                    ⑤ getRunDetails (running → succeeded)
                                                │
 ⑥ download embeddings (.npy) ◀───────── downloadArtifact (link valid 1 hour)
 ⑦ compute shift / classifier / projection scores locally → ranking
```

| Group | Tools |
|---|---|
| Account | `whoami` (account, balance), `health` |
| Models | `listModels` |
| Data | `initiateDatasetUpload`, `completeDatasetUpload`, `abortDatasetUpload`, `registerDataset`, `listDatasets`, `getDataset`, `updateDataset`, `deleteDataset` |
| Runs | `triggerEmbedding`, `triggerFinetuning`, `triggerPerturbation` (PerturbGen only) |
| Approval | `listPendingConfirmations`, `resolveConfirmation`, `getConfirmationStatus` |
| Results | `listDagRuns`, `getRunDetails`, `getDagErrors`, `downloadArtifact` |

- The platform does not switch genes off for us. **We edit locally; the platform only computes embeddings.**
- On first login, **each teammate gets a private project** isolated from other users, so each of us uploads our own data.

### 11.3 Credits

- 1 credit = 1 US dollar.
- Embedding cost = per-job fee + number of cells × per-cell price.
- Current balance: 5 free credits. Redeem the hackathon coupon at [console.helical.bio](https://console.helical.bio/).
- **Example budget for a perturbation file**
  - Contents: 3 cell types × (300 healthy + 300 inflamed × (1 + 200 genes + 5 nulls)) ≈ 186,000 cells
  - Geneformer ≈ 2.0 credits + scGPT ≈ 1.9 credits = **≈ 3.9 credits**
- You are charged when a run is approved, and refunded in full if it fails or is cancelled.

---

## 12. External databases

| Use | Database | What it gives us |
|---|---|---|
| **Disease association** | [Open Targets Platform](https://platform.opentargets.org) | Gene–disease scores combining genetics, drugs, literature and animal models. Closest to how the hidden list was built, so check whether it is allowed |
| Genetics | GWAS Catalog, IIBDGC fine-mapping | NOD2, IL23R, ATG16L1 etc. |
| Clinical | ChEMBL, DrugBank, ClinicalTrials.gov | Targets of approved or trial IBD drugs |
| Druggability | Pharos/TCRD (Tclin/Tchem/Tbio/Tdark levels), DGIdb, Human Protein Atlas (subcellular location) | Whether a drug can reach the protein |
| Ligand–receptor | CellPhoneDB, CellChatDB, OmniPath, LIANA | L–R pair lists |
| Pathways | MSigDB Hallmark, Reactome, KEGG, GO | Check coverage for the functional score |
| Safety | DepMap common essentials, gnomAD (LOEUF) | Remove essential genes |
| Tissue distribution | GTEx, Human Protein Atlas | Side-effect risk from expression in other organs |
| Experimental evidence | MGI/IMPC mouse knockout phenotypes | Whether knockouts changed colitis in mouse models |
| Networks | STRING | Expand candidates through protein interactions |
| **Atlas authors' code** | [andersonlab/sc_ti_atlas](https://github.com/andersonlab/sc_ti_atlas) | DE settings (baseline replica), 619-gene filter, abundance test, GWAS heritability set-up (section 3.3a) |
| IBD GWAS summary statistics | de Lange et al. 2017 (GWAS Catalog GCST004131 IBD, GCST004132 CD, GCST004133 UC) | Genetic evidence used by the atlas authors; input for P11 |

---

## 13. Building the pipeline: all options and methods

This section lists **every pipeline we could build**, what each one answers, and which methods and tools to use. We will not build all of them; 13.5 picks a plan.

### 13.1 Overall architecture

Every option plugs into the same frame: prepare the data once, run several **evidence modules** that each produce a ranked gene list, filter, fuse, check, submit.

```
                    ┌──────────────────────────────────────────────────────────────┐
 Stage 0            │  DATA PREP  (local, 0 credits)                                │
                    │  load h5ad → QC check → normalise (log CP10k) → pseudobulk    │
                    │  per donor × cell type → define candidate gene universe       │
                    └──────────────────────────────┬───────────────────────────────┘
                                                   │
 Stage 1   ┌──────────────┬──────────────┬─────────┴────┬──────────────┬──────────────┐
 EVIDENCE  │ A. Expression │ B. Foundation │ C. Cell–cell │ D. Regulation │ E. Knowledge │
 MODULES   │    change     │    model      │ communication│   & networks  │    priors    │
           │  P1 P2 P3     │  P4 P5 P6 P7  │  P8          │  P9 P10       │  P11         │
           └──────┬───────┴──────┬───────┴──────┬───────┴──────┬───────┴──────┬───────┘
                  │ ranked list   │ ranked list   │ ranked list   │ ranked list   │ ranked list
                  └──────────────┴──────────────┼──────────────┴──────────────┘
                                                 ▼
 Stage 2            FILTERS: exclude gene families (section 9) → keep protein-coding →
                    druggability tier → safety (essential genes)
                                                 ▼
 Stage 3            FUSION: weighted rank fusion (section 10) → diversity pass (pathway coverage)
                                                 ▼
 Stage 4            CHECKS: Discovery vs Replication cohort (P12) → positive controls → DE baseline beaten?
                                                 ▼
 Stage 5            SUBMIT: top-100 CSV + half-page rationale (one worked example target)
```

### 13.2 Stage 0: data preparation (shared by every pipeline)

| Step | What | Method / tool |
|---|---|---|
| Load | Open in backed mode; load only the cells needed | `anndata.read_h5ad(..., backed="r")` |
| QC metrics | Compute genes per cell (`n_genes_by_counts`), UMIs and % mitochondrial. **Needed as covariates for the baseline (P1a)**; they are not in `obs`. Also flag suspicious cells: very high % mito, or epithelial genes (TFF3, CLCA1) in fibroblasts | `sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"])` |
| Normalise | For cell-level analyses: scale to 10,000 counts per cell, then log1p | `sc.pp.normalize_total`, `sc.pp.log1p` |
| Pseudobulk | Sum raw counts per donor × cell type; keep donor × cell type groups with ≥ 20 cells. (`sanger_sample_id` = `individual_id` here: one biopsy per donor) | `decoupler.get_pseudobulk` (decoupler-py) |
| Gene universe | Authors' rule: mean CP10k ≥ 1 in the cell type. Then drop the section 9 families (start from the authors' 619-gene filter) and keep protein-coding genes | pandas filter |
| Groupings | Fibroblasts; "macrophages" (4 labels); "inflammatory myeloid" (Monocytes S100A8/9+, SOD2+, CXCL9/10+ macrophages) | `obs["label"]` mapping |

**Contrasts to use everywhere:** `CD_inflamed vs Healthy` (main); `CD_uninflamed vs Healthy` (disease without active inflammation); trend `Healthy → uninflamed → inflamed`.

### 13.3 Stage 1: the evidence modules

#### A. Expression-change pipelines

**P1. Pseudobulk differential expression: our baseline**

P1 has two versions. **P1a** copies the atlas authors' DE (section 3.3a) and is our local stand-in for the leaderboard baseline. **P1b** is our improved DE and feeds the fusion.

```
                     ┌─▶ P1a  BASELINE REPLICA (authors' settings)  ──▶ "what plain DE ranks high"  ──▶ benchmark only
cells ─▶ pseudobulk ─┤
 per donor ×         └─▶ P1b  OUR DE (P1a + fixes below)            ──▶ ranking A                    ──▶ fusion
 cell type
```

**P1a. Baseline replica (authors' settings)**

| | |
|---|---|
| Question | What does "simple DE" put in the top 100? This is the bar to beat |
| Cells | Each focus `label` separately (as the authors ran per cell type) |
| Contrast | `CD_inflamed` vs `Healthy` (drop `CD_uninflamed` donors, as the authors did) |
| Pseudobulk | Sum counts per `sanger_sample_id` × label; ≥ 20 cells per group |
| Genes | Mean CP10k ≥ 1 in that cell type |
| Model | DESeq2 (PyDESeq2; the authors used R DESeq2 with glmGamPoi) with design `~ n_genes_mean + sex + age_binned_10 + condition`, where `n_genes_mean` = mean genes detected per cell in that sample (we compute it) |
| Ranking | Genes up in disease, by adjusted p-value then log2FC; cell types merged by best rank → top 100 |
| Output | `results/p1a_baseline_top100.csv`. **Never submit it as is**; use it to (1) see what plain DE picks, (2) check that our final list differs meaningfully, (3) compare ranks of the positive controls |

**P1b. Our DE (P1a + fixes)**

| Fix | Why |
|---|---|
| Remove section 9 genes (authors' 619 + other families) **before** ranking | Plain DE often ranks stress, ribosomal or mitochondrial genes high; these lose points |
| Compare **inflammatory myeloid states** (Monocytes S100A8/9+, SOD2+, Macrophages CXCL9/10+) **against healthy resident macrophages** (CD163-hi/lo) | These states have only 3–5 healthy donors, so within-label DE is weak (section 4.2) |
| Add batch covariate `chip_version` (fill `NA` as its own level) | Reagent differences; authors used `experiment_id`, which we do not have |
| Add the trend **Healthy → CD_uninflamed → CD_inflamed** | Genes linked to the disease, not only to active inflammation |
| Score = log2FC × −log10(adj p), **up-regulated genes first** | Most drugs inhibit, so "rising" genes are natural targets |
| Run on Discovery and Replication separately (P12) and keep genes that replicate | The authors did the same; replication makes the rationale stronger |
| Merge cell types with rank fusion (section 10), not just best rank | One cell type should not fill the whole list |

| | |
|---|---|
| Tools | `decoupler-py` (`get_pseudobulk`, `filter_by_expr`), `pydeseq2` (`DeseqDataSet`, `DeseqStats`) |
| Credits / time | 0 credits; about 1 hour for P1a, 1–2 hours for P1b |
| Value | P1a: the bar to beat. P1b: safety net and ranking A in the fusion. **Must have** |

**P2. Disease-expanded cell states (myeloid)**

| | |
|---|---|
| Question | What marks the inflammatory monocytes and CXCL9/10+ macrophages, which barely exist in healthy tissue? |
| Methods | (a) Differential abundance per donor: cell-type proportions by condition (focus cells only; the others are capped), following the authors' `scripts/differential_abundance.R` (edgeR on counts per sample × cell type, with variancePartition). (b) Pseudobulk DE of the disease-expanded states vs healthy resident macrophages (CD163-hi/lo); this overlaps with P1b. (c) Optional neighbourhood-level abundance with Milo (`pertpy.tl.Milo`) |
| Credits / time | 0 credits; 1–2 hours |
| Value | Finds genes such as IL1B, OSM and TREM1 that within-label DE misses |

**P3. Inflammatory fibroblast sub-state**

| | |
|---|---|
| Question | Is there an inflammatory fibroblast subset (IL11+, IL13RA2+, MMP3+, CHI3L1+), and what defines it? |
| Methods | Sub-cluster fibroblasts (`sc.pp.highly_variable_genes` → PCA → `sc.tl.leiden`); score an inflammatory-fibroblast signature (`sc.tl.score_genes`); pseudobulk DE of the inflamed subset vs healthy fibroblasts |
| Credits / time | 0 credits; 1–2 hours |
| Value | Links to known biology (anti-TNF-resistant inflammatory fibroblasts); gives the rationale a clear story |

#### B. Foundation-model pipelines

**P4. Zero-shot in silico knockout screen (main model pipeline)**

```
inflamed cells ─┬─▶ unedited copy (control)
                ├─▶ copy with gene g = 0   (for each candidate g)
                └─▶ copy with random matched gene = 0 (nulls)
healthy cells ──▶ reference
        │
        └─▶ one combined .h5ad ─▶ Helical triggerEmbedding (Geneformer, then scGPT)
                                         │
                                         ▼
           per cell type: distance shift, disease-axis projection, classifier P(disease) drop
                                         │
                                         ▼
           gene score = margin over null, agreement across models, identity check passed
```

| | |
|---|---|
| Question | Which gene knockouts move diseased cells toward the healthy state? (Helical's own approach) |
| Candidates | ~150–300 genes from P1–P3 and P8 (expressed in ≥ 10% of the target cells), plus 3–5 expression-matched nulls |
| Cells | ~300 inflamed + ~300 healthy per cell type, balanced across donors |
| Models | `gf-12L-38M-i4096` (main), `scgpt` (cross-check) |
| Scoring | Section 6.3–6.4: ① distance, ② disease-axis projection, ③ classifier probability shift; keep genes beating the null in both models |
| Credits / time | ≈ 2 credits per model for 3 cell types × 200 genes; 2–4 hours including upload |
| Value | The "model use" part of the rationale; finds genes DE ranks low. **Must have** |

**P5. Gene-embedding rewiring**

| | |
|---|---|
| Question | Which genes change their **context** most between healthy and inflamed cells (rewired genes)? |
| Methods | Get contextual gene embeddings for each gene in healthy and inflamed cells; score = cosine distance between the two mean gene embeddings, per cell type |
| Caveat | Check whether the platform returns gene embeddings. If not, run the open-source `helical` package on a Modal/Nebius GPU |
| Credits / time | One embedding run (reuse the P4 reference and control cells); 1–2 hours |
| Value | Catches genes whose level barely changes but whose partners do (often receptors and signalling hubs) |

**P6. Disease-tuned model, then P4**

| | |
|---|---|
| Question | Does a model fine-tuned to tell inflamed from healthy cells give a sharper perturbation signal? (Helical's "disease-tailored BioFM") |
| Methods | `triggerFinetuning` on focus cells, label `condition`; LoRA, 1 epoch, 1–2 trainable layers; **split donors** into train/validation; then rerun P4 with the fine-tuned model |
| Credits / time | Fine-tuning costs 6 passes per cell per epoch: ~20k cells × 6 × 9e-6 ≈ 1.1 credits, plus the P4 rerun; 3–5 hours |
| Value | Strong story for "model use"; risky on time and credits. **Only if credits allow** |

**P7. PerturbGen time-course knockout (myeloid only)**

| | |
|---|---|
| Question | If gene g is masked in inflammatory monocytes or macrophages, does the predicted later state look less inflammatory? |
| Methods | `triggerPerturbation` (estimator `perturbgen`), `group_obs_key="condition"`, `groups_to_perturb=["CD_inflamed"]`, subset to myeloid labels, `n_cells_perturbed` ≤ 2000; compare predicted expression with the inflamed-vs-healthy signature (signature reversal) |
| Limits | Trained on an LPS time course; only 1,856 genes can be masked; not for fibroblasts; priced per gene, so expensive |
| Credits / time | Get a quote first; 1–2 hours |
| Value | Directly predicts expression change (no distance proxy). **Optional** |

#### C. Cell–cell communication pipeline

**P8. Ligand–receptor and differential communication**

```
all 57 cell types (senders)  ──ligand──▶  fibroblasts / macrophages (receivers)
        │
        ├─▶ LIANA rank aggregate (CellPhoneDB, CellChat, NATMI, Connectome, SingleCellSignalR methods)
        │      run separately for Healthy and CD_inflamed
        ├─▶ differential communication: inflamed score − healthy score per (sender, ligand, receptor, receiver)
        └─▶ NicheNet-style ligand activity: which ligands best explain the fibroblast disease programme (from P3)
                │
                ▼
   gene score = best pair score for each ligand and each receptor
```

| | |
|---|---|
| Question | Which ligands and receptors carry the disease signal into fibroblasts and macrophages? |
| Methods | `liana-py` (`li.mt.rank_aggregate`) per condition, with `groupby="label"`; OmniPath consensus resource; differential scores; NicheNet (R `nichenetr`) or `liana`'s ligand-activity tools for downstream effects |
| Senders | **All** cell types, including T cells and epithelium, to recover TNF, TL1A (TNFSF15) and similar (section 8). Abundance is capped for non-focus types, but expression per cell is still valid |
| Credits / time | 0 credits; 2–3 hours |
| Value | Druggable, extracellular targets; fills the blind spot; matches Helical's "CCI-adapted" emphasis. **Must have** |

**Why P8, in one line:** find which signals (ligands) sent by any cell type land on receptors of fibroblasts and macrophages and drive the disease state, then rank the genes that would **cut those signal lines**.

Three reasons:

1. **It catches what DE and perturbation miss.** Both look inside one cell type; only P8 links two cells ("monocyte OSM binds fibroblast OSMR").
2. **It covers the blind spot in the hidden list.** TNF comes mainly from T cells and TL1A (TNFSF15) from epithelium in our data; opening the senders to all 57 types brings such targets in.
3. **It yields druggable genes.** Ligands and receptors are outside the cell, so antibodies can block them, as with anti-TNF, anti-IL23 and vedolizumab.

**What each step does**

```
① Score each pair            ② Disease-specific?             ③ Does it have an effect?
"does the sender make the    "is it stronger in inflamed     "does the ligand explain the
 ligand and the receiver      than in healthy tissue?"         disease gene changes in the
 have the receptor?"                                           receiving cell?"
```

- **① LIANA rank aggregate.** Each pair gets a score, basically "ligand expression in the sender × receptor expression in the receiver". Several scoring methods (CellPhoneDB, CellChat …) are combined into a consensus rank, so we do not depend on one.

  | condition | OSM (detected in monocytes) | OSMR (detected in fibroblasts) | pair score (concept) |
  |---|---|---|---|
  | Healthy | 4% | 31% | low |
  | CD_inflamed | 15% | 51% | high |

- **② Differential communication.** Inflamed score − healthy score. Signals that are always present in normal tissue drop out; signals that **grow in disease** remain.
- **③ NicheNet-style ligand activity.** A pair being present does not prove the signal does anything. Check whether the genes known to switch on downstream of the ligand (its target genes) are actually on in the receiving fibroblasts, e.g. whether OSM explains the P3 fibroblast programme (MMP3, CHI3L1, IL11 …).
- **Final gene score:** for each ligand and each receptor, the best score among the pairs it is in (e.g. OSMR's score = its strongest "OSM → OSMR" pair across all senders).

**Why it needs external resources**

The data **does not say which genes are ligands or receptors, or which pairs bind**; OSM and OSMR are just columns of `X`. That biochemical knowledge must come from outside.

| Step | External resource | How to get it |
|---|---|---|
| ①② | **Ligand–receptor pair list** (consensus of CellPhoneDB, CellChatDB, OmniPath; thousands of pairs) | **Ships with** `pip install liana`; nothing extra to download |
| ③ | **Ligand → downstream gene prior** (NicheNet prior model) | Download from Zenodo, or use the alternative resources in liana / decoupler |

**How this relates to the rules**

| Kind | Example | Nature | Verdict |
|---|---|---|---|
| L–R pair lists (P8) | CellPhoneDB, OmniPath | **General biochemistry**: which protein binds which | Unrelated to the disease answer key; standard for this analysis. Low risk; name the resource in the rationale |
| Disease association scores (P11) | Open Targets | **Close to the answer key**: "this gene is linked to IBD" | May overlap the hidden list. **Ask the organisers first** |

When asking on site, keep the two kinds separate.

#### D. Regulation and network pipelines

**P9. Transcription-factor and pathway activity**

| | |
|---|---|
| Question | Which upstream regulators and pathways drive the disease programme? |
| Methods | `decoupler-py`: TF activity with the CollecTRI network, pathway activity with PROGENy (TNFα, NFκB, JAK-STAT, TGFβ …), on pseudobulk; differential activity by condition. Optional: SCENIC/pySCENIC (slow) |
| Use | TFs are hard to drug, so translate an active pathway into its druggable nodes (e.g. JAK-STAT → JAK1, JAK2, TYK2; TNFα → TNF, TNFRSF1A) |
| Also | Pathway enrichment on the P1b statistics with fGSEA/`decoupler` on Reactome, as the atlas authors did; compare our pathways with theirs |
| Credits / time | 0 credits; 1–2 hours |
| Value | Mechanism for the rationale; adds kinases and pathway hubs; helps the functional score |

**P10. Network propagation**

| | |
|---|---|
| Question | Which genes sit at the centre of the disease signal in the protein-interaction network? |
| Methods | Build the STRING network (confidence ≥ 0.7); seed with top genes from P1–P8 weighted by score; random walk with restart (`networkx.pagerank` with a personalisation vector); rank by stationary probability minus a degree-matched random baseline |
| Credits / time | 0 credits; 1–2 hours |
| Value | Lifts hub genes with weak expression signals; reduces noise from single methods |

#### E. Knowledge pipeline

**P11. Prior-knowledge scores** (only if the rules allow external data)

| | |
|---|---|
| Question | How strong is the existing evidence linking each gene to Crohn's disease / IBD? |
| Methods | Open Targets association scores for Crohn's disease and IBD (GraphQL API or downloads); GWAS and IIBDGC genes; ChEMBL/ClinicalTrials.gov drug targets for IBD; druggability tier from Pharos (Tclin > Tchem > Tbio > Tdark). Genetics option the atlas authors used: de Lange 2017 IBD/CD GWAS with CELLEX + CELLECT (which cell types carry IBD genetic risk); a lighter version is to flag genes near GWAS loci |
| Use | (a) A small fusion weight, or (b) only as a druggability and safety filter, or (c) only as a sanity check. State which in the rationale |
| Credits / time | 0 credits; 1 hour |
| Value | Probably the biggest gain in hit recovery, but closest to the answer key; be transparent about it |

### 13.4 Stages 2–4: filters, fusion, checks

| Stage | Step | Method |
|---|---|---|
| Filter | Exclude gene families | Section 9 patterns, checked by eye |
| Filter | Protein-coding only | `var["gene_ids"]` mapped to Ensembl biotype (BioMart or `pyensembl`) |
| Filter | Druggability | Keep or boost receptors, secreted proteins, enzymes and kinases (HPA location, Pharos tier) |
| Filter | Safety | Drop DepMap common essentials |
| Fusion | Combine modules | Weighted RRF (section 10). Start equal; give P4 and P8 more weight if they pass their checks |
| Fusion | Diversity | Ensure pathway coverage for the functional score: cluster the top 300 by Reactome/Hallmark pathway and take the top genes from each cluster in turn (round-robin), or use maximal marginal relevance |
| Check | Replication (**P12**) | Rebuild the ranking on Discovery donors only; measure overlap and rank correlation with the Replication donors (the atlas authors also ran Discovery, Replication and Full separately). Bootstrap donors for rank stability |
| Check | Positive controls | Where do known Crohn's targets land (TNF, IL23A/IL12B, ITGA4/ITGB7, JAK1, TNFSF15, S1PR1, OSM/OSMR)? If they all sit below 500, a weight is wrong. Compare their ranks in P1a (baseline) vs our fused list: they should move **up** |
| Check | Beat the baseline | Compare our top 100 with **P1a**: overlap, and how many filtered-out genes P1a had. Our list should differ meaningfully, not just reorder P1a |

### 13.5 Choosing a plan

**Comparison of all options**

| Pipeline | Credits | Time | Hit recovery | Functional | Rationale | Priority |
|---|---|---|---|---|---|---|
| P1a Baseline replica (authors' DE) | 0 | 1 h | — (benchmark only) | — | ● | **Must (first)** |
| P1b Our pseudobulk DE | 0 | 1–2 h | ●● | ● | ●● | **Must** |
| P2 Disease-expanded myeloid states | 0 | 1–2 h | ●● | ●● | ●● | High |
| P3 Inflammatory fibroblasts | 0 | 1–2 h | ● | ●● | ●●● | High |
| P4 In silico knockout | ~4 | 2–4 h | ●● | ●● | ●●● | **Must** |
| P5 Gene-embedding rewiring | ~1 | 1–2 h | ● | ● | ●● | Medium |
| P6 Fine-tuned model | ~2+ | 3–5 h | ? | ? | ●●● | If credits allow |
| P7 PerturbGen | quote | 1–2 h | ● | ● | ●● | Optional |
| P8 Ligand–receptor | 0 | 2–3 h | ●●● | ●● | ●●● | **Must** |
| P9 TF and pathway activity | 0 | 1–2 h | ●● | ●●● | ●● | High |
| P10 Network propagation | 0 | 1–2 h | ●● | ●● | ● | Medium |
| P11 Prior knowledge | 0 | 1 h | ●●● | ●● | ● (if transparent) | Ask organisers |

● = small, ●●● = large expected contribution (our judgement, not measured).

**Recommended plan (two submissions)**

```
 Saturday afternoon              Saturday evening                    Sunday morning            12:00
 ──────────────────              ────────────────                    ──────────────            ─────
 Stage 0 prep + P1a baseline     P4 knockout (Geneformer + scGPT)    fusion v2 + P12 checks
 P1b + P2 + P3 + P8 + P9         P10 network propagation             ▶ SUBMISSION 2 (model-heavy)
 filters + fusion v1             (P6 / P7 if credits allow)
 ▶ SUBMISSION 1 (safe)           read leaderboard score of v1        write rationale
```

- **First step:** build P1a (baseline replica) and keep it as the benchmark for every later version.
- **Submission 1 (safe):** P1b + P2 + P3 + P8 + P9, filtered and fused. No credits needed, so it is ready early and gives a leaderboard score to learn from. Check that it differs from P1a before submitting.
- **Submission 2 (model-heavy):** submission 1 + P4 (+ P5/P10, + P6/P7 if credits allow), with weights adjusted using the positive controls and the cohort check.
- **Split the work across teammates:** one on P1–P3 (expression), one on P8–P9 (communication and pathways), one on P4 (model runs and upload), one on filters, fusion and the rationale.

---

## 14. Glossary

| Term | Meaning |
|---|---|
| **DE (differential expression)** | Finding genes whose expression differs significantly between two groups (e.g. inflamed vs healthy) |
| **Pseudobulk** | Sum the counts per donor × cell type so that one donor = one sample, then run DE. Avoids the inflated p-values of cell-level tests |
| Log fold change | Log of the ratio of mean expression between groups; 1 means 2× |
| UMI | Unique molecular identifier; stops the same molecule being counted twice |
| Detection | Count ≥ 1 |
| Dropout | A gene that is expressed but not captured, so it reads 0 |
| Batch effect | Technical differences from run dates or reagent lots |
| Token / vocabulary | One unit of model input (one gene) / the full list of genes the model knows |
| Embedding | A vector of numbers representing a cell (or gene) |
| Centroid | The mean embedding of a group |
| Cosine distance | How different the directions of two vectors are |
| In silico perturbation | A simulated experiment that switches genes off or on inside the computer |
| Zero-shot | Using a pre-trained model as is, with no extra training |
| Fine-tuning | Further training a model on our data and labels |
| Druggability | How readily a drug (antibody, small molecule) can act on a protein |
| Hit / hit recovery | A gene on the hidden answer list / how many of those we found |
| Atlas | A reference dataset cataloguing a tissue's cells from many people, with labels |
| Target column | ML term: the column with the answer a model learns to predict (y, label), e.g. `condition`. Not the same as a drug target |
| Drug target | The gene (and its protein) a drug acts on; what we submit |
| Reference point | The healthy centroid (or region) we measure perturbation shifts against; chosen by us (6.5) |
| Ligand–receptor (L–R) resource | A curated list of which ligand binds which receptor (CellPhoneDB, OmniPath); needed because the data does not mark ligands or receptors |

---

## 15. Open questions (ask on site)

- [ ] Exact CSV header names (is it `rank,gene`?)
- [ ] The exact rule behind "avoiding certain genes"
- [ ] Whether external data may be used, asked separately for (a) general L–R pair lists (CellPhoneDB/OmniPath) and (b) disease-association scores (Open Targets)
- [ ] How hackathon credits are given, and the coupon amount
- [ ] When leaderboard scores appear (matters with only two submissions)
- [ ] How the leaderboard's DE baseline was built: the atlas authors' DE (pseudobulk DESeq2, CD vs Healthy per cell type), or a simpler cell-level test? Which cell types and contrast?
- [ ] Where the leaderboard is (BuilderBase? a link from Helical?)
- [ ] What `perturbgen` is for exactly, and its cost

---

*Sources: `docs/hack.track.md`, `docs/data-pack.md`, Helical plugin docs (helical.bio/plugin/docs), analysis of the data file (`scripts/explore_data.py`, 2026-11-28).*

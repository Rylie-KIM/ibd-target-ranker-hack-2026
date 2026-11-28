# IBD Target Hackathon Plan

Nov 28, 2026 · Batuhan · live, editable version: [IBD Target Hackathon Plan](https://claude.ai/artifact/3nLzse3QoYF7uUjY4dQFRX)

We will rank 100 IBD drug targets by combining donor-level single-cell evidence in fibroblasts and macrophages, a Geneformer knockout screen and Open Targets genetics and trial history; submission 1 lands Saturday evening, the final one before noon on Nov 29, 2026.

## Goal and scoring

Half the points come from overlap with a hidden list of IBD targets built on genetic, clinical and experimental evidence, so known biology must sit near the top of our list. Beating the differential expression baseline is the floor; the top 3 teams on the leaderboard win.

| Component | Points | What it means for us |
| --- | --- | --- |
| Hit recovery | 35 | Top 100 must contain genetically and clinically supported targets |
| Ranking quality | 15 | Strongest targets first; filter out genes that should not be there |
| Functional coverage | 25 | Spread the 100 across the main IBD processes, not one pathway |
| Biological rationale | 25 | Half a page: data use, model use, ranking logic, genes avoided, one example target |

Deliverable: a CSV with rank and gene per row, plus the rationale. Two submissions; the best counts.

## Done so far

Data, environment, Open Targets evidence and a cleaned donor-level differential expression run are ready; the knockout screen and the ranking are not started.

| Asset | What it holds | Status |
| --- | --- | --- |
| IBDverse atlas | 300k cells, 343 donors, Crohn's terminal ileum; Healthy / CD uninflamed / CD inflamed; Discovery and Replication cohorts | Downloaded, checksum verified |
| Kong 2023 (Immunity) | Terminal ileum immune and stromal cells; use the `Type` column (Heal / NonI / Infl), not `disease` | Downloaded; for validation only |
| Open Targets (release 26.09) | 10,778 genes with IBD and Crohn's evidence scores and a trial flag: 18 boost, 36 lower, 2 remove, 22 broad-drug caution | Done |
| Differential expression | PyDESeq2 per donor and subtype, inflamed vs healthy; 114 fibroblast and 806 macrophage genes replicate in both cohorts; 246 junk or ambient genes flagged | Done |
| Helical plugin | Installed and signed in on one account; 5 free credits; hackathon coupon not yet redeemed | Needs a new session to load tools |

Early signals worth keeping: OSMR rises in fibroblasts and replicates, OSM rises in monocytes (the OSM–OSMR loop linked to anti-TNF failure); IL1B, CXCL9 and FCGR1A/FCGR3A rise in macrophages.

## Pipeline

```mermaid
flowchart TB
    K[Kong 2023<br/>validation data] --> KC[Kong check<br/>Data · top genes move?]
    A[IBDverse atlas<br/>343 donors] --> DE[Donor-level DE<br/>Data · PyDESeq2]
    H[Helical models<br/>20 team credits] --> KO[Knockout screen<br/>Models · Geneformer, scGPT]
    O[Open Targets<br/>genetics, trials] --> EV[Evidence flags<br/>Evidence · trials, druggable]
    DE --> KC
    DE --> KO
    KC --> T[Shared gene table<br/>one row per gene; each owner writes only their own columns]
    DE --> T
    KO --> T
    EV --> T
    T --> R[Ranking and filters<br/>weights, removals, coverage]
    R --> OUT[Top 100 + rationale<br/>Submission 1: Sat 20:00 · Submission 2: Sun 11:00]
```

Differential expression hands its top genes both to the Kong check and, as about 100 candidates, to the knockout screen; everything else runs in parallel and meets only in the shared table.

## Team split

Two pairs work in parallel and meet only in one shared gene table, so nobody waits on anyone. Names are to fill in.

| Role | Person | Owns | Writes columns |
| --- | --- | --- | --- |
| Data | TBD | Donor-level differential expression, Discovery vs Replication check, Kong 2023 validation | `de_score_*`, `replicates_*`, `replicates_kong` |
| Models | TBD | Helical upload, 1,000-cell pilot, Geneformer knockout screen, second model | `perturb_score_geneformer`, `perturb_score_scgpt` |
| Evidence | TBD | Open Targets genetics, trial flags, druggability, housekeeping filter | `ot_genetic`, `ot_overall`, `clinical_flag`, `druggable` |
| Ranking and write-up | TBD | Scoring formula, functional coverage check, rationale, submission CSV | `final_score`, `rank` |

Shared table: one row per gene, keyed on gene symbol plus Ensembl ID. Agree the column names in the first 15 minutes; each person writes only their own columns.

Each of us has a Helical account with 5 free credits, 20 in total. Projects are isolated per account, so any account that runs jobs needs its own data upload.

## Ranking

Genetics and clinical history carry the most weight because the hidden list is built on them; our single-cell and model evidence orders the rest and surfaces new candidates. The weights below are a starting proposal to tune against the leaderboard after submission 1.

| Component | Source | Proposed weight |
| --- | --- | --- |
| Genetic association | Open Targets `IBD_genetic_association` | 0.35 |
| Clinical history | `clinical_flag`: boost 1, neutral 0.5, lower 0.2, no trials 0.4 | 0.20 |
| Disease signal in focus cells | `de_score_fibro`, `de_score_macro` (monocytes at low weight), bonus if `replicates_*` | 0.25 |
| Knockout shifts sick cells toward healthy | Geneformer (and scGPT) screen, rank-averaged | 0.20 |

Filters, applied before ranking:

- **Remove** IL17A and IL17RA: blocking them made Crohn's worse.
- **Remove** genes with an `exclude_reason`: immunoglobulin, haemoglobin, mitochondrial and ribosomal genes, and RNA that leaked from other cell types.
- **Down-weight** `caution_broad` targets of supportive drugs (thalidomide machinery, allopurinol, tirzepatide, painkillers).
- **Down-weight** housekeeping genes active in every cell type.

Functional coverage check: before submitting, group the top 100 by process (cytokine signalling, immune cell trafficking, interferon response, barrier and microbe sensing, fibrosis) and cap any one process so the list spans the biology.

Example target for the rationale: OSMR. It rises in inflamed fibroblasts in both cohorts and its ligand OSM rises in monocytes, but vixarelimab stopped for futility in UC, which we must address.

## Models and credits

Use Geneformer `gf-12L-104M-i4096` for the knockout screen (or `gf-12L-38M-i4096` if credits are tight), add scGPT as a second model, and do not fine-tune. Geneformer's original paper used in-silico deletion to find targets, and it reads the Ensembl IDs our data already has. Pack every knockout into one job: each job pays a fixed fee.

| Step | Cells | Model | Approx. credits |
| --- | --- | --- | --- |
| Pilot to prove the pipeline | 1,000 | Geneformer 104M | 0.31 |
| Reference embedding, healthy and inflamed focus cells | 10,000 | Geneformer 104M | 0.44 |
| Knockout screen, 100 genes × 2,000 inflamed cells | 200,000 | Geneformer 104M | 3.1 |
| Same screen, second model | 200,000 | scGPT | 2.0 |
| Same screen, cheaper alternative | 200,000 | Geneformer 38M | 2.1 |

Costs come from Helical's price list (1 credit = 1 USD): a per-job fee plus a per-cell rate. Combine models by averaging each gene's rank, never raw scores, and report how many of the top 100 both models agree on.

Skip TranscriptFormer and Cell2Sentence (about 20× the per-cell cost), BulkFormer (bulk data), Mouse-Geneformer, Nicheformer (spatial) and the `CLcancer` variants. Ask the Helical team whether PerturbGen suits knockout screens; it is the cheapest per cell.

## Timeline

Submission 1 by about 20:00 Saturday puts us on the leaderboard and tests the ranking; everything after improves submission 2, due before 12:00 Sunday.

**Saturday 28 November**

- [x] Data, Open Targets and differential expression ready
- [ ] 12:00–12:30: agree shared table columns, assign roles, every member signs in to Helical
- [ ] 12:30: upload focus cells to Helical; run the 1,000-cell Geneformer pilot
- [ ] 14:00: Evidence pair has a first ranking from Open Targets plus differential expression
- [ ] 16:00: candidate list of about 100 genes handed to the Models person
- [ ] 18:00: functional coverage check and draft rationale
- [ ] 20:00: **Submission 1** (Open Targets + differential expression, no model yet)

**Overnight and Sunday 29 November**

- [ ] Geneformer knockout screen on the candidate list
- [ ] Second-model screen (scGPT) on another member's credits
- [ ] Kong 2023 check: do our top genes also move in inflamed vs non-inflamed tissue
- [ ] 09:00: merge model scores, retune weights against the submission 1 score
- [ ] 10:30: final rationale with OSMR (or a stronger) example target
- [ ] 11:00: **Submission 2**, an hour before close

## Risks and open questions

The biggest risk is leaning on differential expression alone: TNF and TL1A barely move in our data yet are proven targets, so genetics and trial evidence must stay in the formula.

| Risk | Fallback |
| --- | --- |
| Helical run fails or credits run out | Submission 1 needs no model; pool members' credits; drop to Geneformer 38M or fewer cells per gene |
| Monocytes thin: 5 healthy donors, no replicating gene | Keep at low weight; lean on fibroblasts and macrophages |
| `CCL3/4+ CXCL9/10+` macrophages have 3 healthy donors | Feeds the macrophage average only; no replication claim |
| Open Targets misses trials that finished without benefit | Hand-curated `NO_EFFICACY` list in the script; extend it when we spot one |
| 171 IBD drugs have no target mapping in Open Targets | Mostly antibiotics, vitamins, iron; check new antibodies by hand if they matter |

Open questions:

- [ ] How much does the hackathon coupon add, and where is it redeemed? (No coupon field in the console; ask Helical staff.)
- [ ] Does PerturbGen suit knockout screens better than Geneformer?
- [ ] Is external data such as Kong 2023 allowed? The brief says the method is up to us.

## Files and commands

Everything lives in `~/Documents/ibd-hackathon/` on Batuhan's laptop; share the `data/` outputs with the team.

| Path | Contents |
| --- | --- |
| `data/IBDverse_TI_atlas_300k_cells.h5ad` | Hackathon atlas plus its `README.md` |
| `data/kong2023/` | Kong 2023 terminal ileum immune and stromal files |
| `data/opentargets/ibd_gene_evidence.csv` | Per-gene Open Targets scores and `clinical_flag` |
| `data/de/de_summary.csv` | Per-gene differential expression scores, replication and `exclude_reason` |
| `scripts/pull_opentargets.py` | Rebuilds the Open Targets tables (about 2 minutes) |
| `scripts/pseudobulk_deseq2.py` | Reruns differential expression (15–20 minutes from scratch; reuses finished results) |
| `.venv/` | Python 3.9 with anndata, scanpy, PyDESeq2 |

Rerun commands, from that folder:

```bash
.venv/bin/python scripts/pull_opentargets.py
.venv/bin/python scripts/pseudobulk_deseq2.py
```

Sources: [Helical participant brief and data README](https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/README.md) · [Helical MCP docs](https://www.helical.bio/plugin/docs#connect) · [Kong et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9957882) · [Open Targets Platform](https://platform.opentargets.org)

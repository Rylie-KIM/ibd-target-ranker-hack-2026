# Learned ranking layer — plan

Nov 28, 2026 · Dae

This is not a competing pipeline. Batuhan's plan already covers the data,
differential expression, Open Targets, the knockout screen and the shared gene
table, and Seoyeon's covers the concepts behind them. This document proposes
**one addition to the ranking step** and records some **platform facts** that
answer two of the open questions in Batuhan's plan.

Nothing here is decided. Every number is marked as a choice for the team.

---

## 1. The proposal: learn the ranking weights instead of setting them

Batuhan's ranking is a weighted sum — genetics 0.35, clinical 0.20, disease
signal 0.25, knockout 0.20 — tuned against the leaderboard after submission 1.
That is a sound plan and should stay as submission 1.

The addition: we have a training signal sitting right there. Open Targets knows
which genes are already targeted by drugs tested in IBD, Crohn's or UC. The
hidden list is built from "genetic, clinical and experimental evidence", which
is the same kind of thing. So instead of guessing how to weigh evidence, we can
**train a classifier to separate known IBD drug targets from everything else**,
and rank every gene by its predicted probability.

This is the method from PATH (Baltušytė et al., *Commun Chem* 2026, Milner
Therapeutics Institute). Applied to kidney cancer it recovered the established
targets and predicted five new ones, of which ENO2 validated in vitro.

**What it needs that we do not already have:** nothing except the labels and a
feature table. The shared gene table *is* the feature table. One extra column of
labels and a short script turn it into a ranker.

```
shared gene table (one row per gene)
   de_score_fibro, de_score_macro, replicates_*
   ot_genetic, clinical_flag, ...
   perturb_score_geneformer, perturb_score_scgpt
   + network features (section 2)          ── features ──┐
   + is_known_ibd_target  (0/1)            ── label ─────┴─▶ classifier ─▶ probability ─▶ rank
```

**Why it may beat a weighted sum:** it finds interactions we would not write
down by hand, and it can rank a gene highly on a combination of weak evidence
rather than needing one strong column. **Why it may not:** with a few hundred
positives it can overfit, and it inherits whatever bias is in the label set.

**Suggestion:** run both. The weighted sum is submission 1 and the safe
fallback. If the learned ranker agrees with it on most of the top 100, that is
reassurance; where they disagree is where to look by hand.

### Two rules, or the result is meaningless

These are not optional, and they matter for the weighted sum too.

**1. Never use "is this gene druggable" as evidence.** DGIdb drug counts,
Open Targets `known_drug`, and `druggable` flags all say roughly "a drug exists
against this gene". The label says "a drug against this gene was tried in IBD".
Those are nearly the same statement. A model given them learns druggability and
we read it as IBD relevance — and a weighted sum given them ranks every
well-drugged gene highly regardless of whether it has anything to do with the
gut.

Note for the Evidence owner: **`ot_overall` in Batuhan's table has this
problem.** Open Targets' overall score is an aggregate that includes the
`known_drug` datatype, so it carries clinical history even after `clinical_flag`
counts it separately. Prefer the per-datatype scores — `genetic_association`,
`literature`, `animal_model`, `affected_pathway` — and leave `known_drug` out
of the formula, since `clinical_flag` is already doing that job.

Druggability still belongs in the pipeline, as a **filter on the output**: drop
or down-weight undruggable genes after ranking, never score with it.

**2. Score every gene out-of-fold.** A known target scored by a model that
trained on it gets a meaningless score, and every gene ranked below it is
therefore in the wrong place. Standard cross-validation inside the balanced
subsamples handles this; it just has to actually be done.

---

## 2. Network features — the gap in both plans

Neither plan uses the protein interaction network, and it is what PATH found
carried the most weight.

The idea: a gene's worth as a target is not only its own fold change but
**where it sits relative to the disease**. Put every gene on STRING, then for
each disease signature S (our fibroblast DE genes, our macrophage DE genes, the
Open Targets genetics genes, and so on) compute three numbers:

| Feature | Meaning |
|---|---|
| fraction of the gene's neighbours that are in S | local enrichment |
| mean shortest-path distance to the members of S | overall closeness |
| distance to the nearest member of S | best single link |

Plus degree, PageRank, eigenvector and betweenness centrality.

**Why this is worth the time:** it reaches genes differential expression misses.
TNF and TL1A barely move in our data — Batuhan flags this as the biggest risk —
but they sit in the middle of the neighbourhood that does move. Network
position is how a ranker finds them anyway. It also gives the rationale
something to say beyond "it went up".

**Cost:** STRING human v12.0 at confidence ≥ 400 is an 83 MB download, and the
distance computation is a few minutes with `scipy.sparse.csgraph` (run all of a
signature's genes as sources in one call rather than looping). It needs no
credits and no GPU, so it can run alongside the Helical jobs.

**Open:** which signatures to use, how many genes each contributes, and whether
to use the full STRING combined score or physical interactions only.

---

## 3. Platform facts worth knowing before Saturday afternoon

These are verified against the live APIs today, not from documentation.

### Helical: there is a perturbation tool, but it is narrow

Batuhan's open question — *does PerturbGen suit knockout screens better than
Geneformer?* — has an answer, and it is **no, not for us**.

`triggerPerturbation` exists on the MCP and runs PerturbGen only. Its limits:

- it masks genes from a **fixed 1,856-gene LPS vocabulary**; anything outside
  it is dropped, and the run fails if more than 20% of the listed genes are missing
- it predicts cells at **6 h and 10 h after LPS stimulation**, which is a
  macrophage stimulation model, not Crohn's tissue
- fibroblasts are outside what it was trained for

It may be worth a side experiment on inflammatory macrophage genes. It cannot
be the main screen.

**For the real screen there is no tool, and none is needed.** A knockout is an
edit to the count matrix: set the gene's counts to zero, upload, embed. This is
what Helical's own `in-silico-perturbation` skill says to do. Their protocol,
which I would follow:

- **one file** holding every condition — healthy reference, inflamed control,
  one block per knocked-out gene — so each model runs one job and nothing is
  compared across separate model passes
- **expression-matched null genes**, 3–5 random genes knocked out the same way.
  Any edit moves an embedding a little; without the nulls there is no way to
  say a candidate's shift is more than noise. Report each gene's margin over
  the null, not its raw shift
- **score within each cell type**, against that cell type's healthy centroid
- **identity check**: a knockout that "improves" cells by making them stop
  resembling their own cell type is a red flag, not a hit
- Geneformer reads gene *rank* within a cell, so partial knockdowns may not
  change its input at all — use full knockouts

Matches Batuhan's plan. The nulls and the identity check are the parts worth
adding to it.

### Open Targets has moved

The platform changed in ways that will break a script written from older
examples:

| Was | Now |
|---|---|
| `EFO_0003767` (IBD) | `MONDO_0005265` — the EFO ids return `null`, silently |
| `EFO_0000384` / `EFO_0000729` | `MONDO_0005011` (Crohn's) / `MONDO_0005101` (UC) |
| `disease.knownDrugs` | `disease.drugAndClinicalCandidates` |
| row carried the target | target now hangs off `drug.mechanismsOfAction.rows[].targets` |
| `Drug.isApproved` | gone; use `maximumClinicalStage` |

Walking mechanisms of action gives **298 distinct drug targets** across IBD,
Crohn's and UC — JAK1/2/3, TYK2, IL12B, IL23A, TNF, ITGB7, ITGA4, NR3C1 and so
on. That is the label set for section 1.

**Caution on those labels, and it matters.** The list includes targets of drugs
given for *symptoms* rather than for the disease — opioid receptors, GABA
receptors, sodium channels, from antispasmodics and analgesics tried in IBD
trials. If those stay in the positive set, a classifier learns to find more
neuronal drug targets. Two ways to deal with it, both needing a decision:

- restrict positives to genes **expressed in fibroblasts and macrophages**,
  which removes the neuronal ones for free, or
- curate by hand, which is more precise and costs someone 20 minutes

This is the same concern as Batuhan's `caution_broad` down-weighting, applied
to the labels rather than the ranking.

### "Percent detected" means different things in pseudobulk and single cells

A trap worth naming. In a pseudobulk table, the fraction of samples with a
non-zero count is the fraction of **donors**, which is close to 1 for nearly
every gene — it filters nothing. The fraction of **cells** with a non-zero
count is the useful number and has to be computed separately from the cell-level
matrix.

Anyone writing an "is this gene expressed in our cells" filter should check
which one they have. Of 33,538 genes in the atlas, roughly 13,500 are detected
in more than 5% of the cells of at least one focus type — so the filter removes
about 60% of the gene space when it is computed correctly, and nothing when it
is not.

---

## 4. What I would own

Fits the Ranking role in Batuhan's table, or sits beside it.

| Piece | Writes columns | Needs |
|---|---|---|
| STRING network features | `net_*` | nothing from anyone; can start immediately |
| Label set from Open Targets | `is_known_ibd_target` | nothing; 10 minutes |
| Learned ranker | `learned_score` | the shared table, once DE and evidence columns land |
| Comparison of learned vs weighted ranking | — | both; 30 minutes before each submission |

The first two are independent of everything else, so they cannot block anyone.

---

## 5. Decisions needed from the team

I have deliberately not picked these.

- [ ] Do we run the learned ranker at all, or keep the weighted sum only?
- [ ] Labels: restrict positives to genes expressed in the focus cells, curate
      by hand, or both?
- [ ] Does `ot_overall` come out of the weighted sum? (I think it should, see §1)
- [ ] Which signatures feed the network features, and how many genes each?
- [ ] How do we split the top 100 between known targets and novel candidates?
      A list of known targets maximises hit recovery and scores nothing for
      functional coverage. This is the single biggest call in the project and
      it should be made deliberately, not fall out of whatever the formula does.
- [ ] Whose credits run the screen, and do we pool them?

## 6. Risks specific to this layer

| Risk | Fallback |
|---|---|
| Too few positives, classifier overfits | Balanced subsampling with many draws, average the probabilities; fall back to the weighted sum |
| Labels biased toward immune mechanisms that were historically tractable | The network and knockout features are what let it propose anything else; check how many of the top 100 are novel |
| Learned ranking disagrees wildly with the weighted sum | Treat as a flag to inspect by hand, not as a winner; submission 1 does not depend on it |
| STRING adds hub genes rather than disease genes | Respiratory-chain and ribosomal subunits are highly connected and will float up on topology alone; they need to be in the exclusion list before ranking, not after |

---

Sources: [PATH — Baltušytė et al., *Commun Chem* 2026](https://doi.org/10.1038/s42004-026-02049-9) · [IBDverse — Krzak et al., *Nat Genet* 2026](https://doi.org/10.1038/s41588-026-02634-7) · [Open Targets Platform](https://platform.opentargets.org) · [STRING v12.0](https://string-db.org) · Helical `in-silico-perturbation` skill, `helicalAI/heli-plugin`

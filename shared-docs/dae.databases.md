# External databases for the ranking pipeline

Plan only: nothing is downloaded yet. Stage numbers refer to `dae.pipeline.pdf`; the methodology is in `dae.methodology.md`.

| Stage | Database | What we take | Role |
| --- | --- | --- | --- |
| 01 Identifiers | Ensembl BioMart, HGNC | Ensembl gene ID ↔ symbol, previous symbols | Map every source to one gene key |
| 04 Signalling | LIANA consensus resource (built on OmniPath); CellPhoneDB v5 as alternative | Ligand–receptor pairs | Score per-donor signalling, inflamed vs healthy → seed set S₃ |
| 05 Genetics | Open Targets genetic-association evidence; GWAS Catalog (de Lange 2017: GCST004131 IBD, GCST004132 CD, GCST004133 UC); IIBDGC fine-mapping | Gene-level genetic support with provenance | Seed set S₄. Genetic evidence only, never the combined Open Targets score |
| 07 Network | STRING v12 human (taxon 9606), `protein.links.detailed` + `aliases` | Confidence-weighted edges, protein → Ensembl gene | Network W and degree for the degree-matched null. Record the download date and checksum |
| Held out | ChEMBL drug mechanisms; Open Targets known drugs for Crohn's disease / IBD; ClinicalTrials.gov | Targets of approved or trialled IBD drugs | Evaluation only, and labels for the conditional learned ranker. Never seeds, edges or settings |
| 11 Review | DepMap common essentials; Pharos/TCRD target development level; DGIdb; gnomAD LOEUF; Human Protein Atlas | Essentiality, druggability, constraint, location | Review annotations, never ranking inputs |
| 11 Artefacts | Ribosomal and mitochondrial gene lists; dissociation-stress genes (van den Brink et al. 2017) | Curated exclusion lists | Remove technical artefacts before delivery |

## Open question

Check whether the hackathon rules allow Open Targets. Its known-drug evidence is probably close to how the hidden target list was built, so it stays held out in any case. If Open Targets is not allowed at all, seed set S₄ comes from the GWAS Catalog plus IIBDGC fine-mapping instead.

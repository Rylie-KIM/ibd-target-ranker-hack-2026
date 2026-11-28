"""Apply the team's rule to the 92 positive IBD targets, per mechanism group.

Rule (Batuhan, 28 Nov 2026):
  proven             an IBD drug against it is approved                      -> keep, boost
  promising          positive phase 2/3, or stopped for business reasons    -> keep
  one_off_failure    failed once, or only in a narrow/small/odd cohort       -> keep, low weight
  consensus_failure  failed repeatedly (several trials or drugs) and the
                     literature calls the mechanism ineffective             -> ignore
  unresolved         development stopped, outcome not published            -> keep, low weight
  not_checked        single small trial; literature not reviewed here       -> keep, low weight

Verdicts are hand-written from the sources cited; edit VERDICTS and rerun.
"""
import pathlib
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
LAB = ROOT / "results" / "labels"

V = {
    # ---- proven (approved IBD drug)
    "TNF": ("proven", "Anti-TNF (infliximab, adalimumab, golimumab, certolizumab) approved in CD/UC.", ""),
    "IL12A_group": ("proven", "Ustekinumab, risankizumab, mirikizumab, guselkumab approved (IL-12/23 p40, IL-23 p19).", ""),
    "ITGA4_group": ("proven", "Vedolizumab (a4b7) and natalizumab (a4) approved; etrolizumab (b7) phase 3 mixed and dropped.", ""),
    "JAK1_group": ("proven", "Tofacitinib, upadacitinib, filgotinib approved for UC/CD (filgotinib failed in CD).", ""),
    "S1PR1_group": ("proven", "Ozanimod and etrasimod approved for UC.", ""),
    "ALOX5_group": ("proven", "Aminosalicylates approved (broad mechanism; PPARG via mesalamine and rosiglitazone).", ""),
    # ---- promising
    "TNFSF15": ("promising", "Anti-TL1A: tulisokibart met phase 3 ATLAS-UC primary endpoint (Jun 2026); duvakitug positive phase 2b in UC and CD, phase 3 running. Afimkibart missed phase 2b endpoint.",
                "https://www.merck.com/news/mercks-tulisokibart-met-primary-and-key-secondary-endpoints-in-the-phase-3-atlas-uc-induction-only-study-in-patients-with-moderately-to-severely-active-ulcerative-colitis-uc/ ; https://www.hcplive.com/view/tl1a-antibody-duvakitug-boosts-clinical-remission-in-uc-response-in-cd"),
    "NCBP1_group": ("promising", "Obefazimod met primary endpoints in both phase 3 ABTECT UC induction trials and maintenance (2025-2026). Not yet approved.",
                    "https://www.hcplive.com/view/obefazimod-meets-primary-endpoint-phase-3-abect-program-ulcerative-colitis"),
    "MADCAM1": ("promising", "Ontamalimab phase 3 stopped in 2020 for business reasons, not safety/efficacy; UC maintenance positive (53.5% vs 8.2% remission), induction mixed.",
                "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11140626/"),
    "IL6": ("promising", "Anti-IL-6 PF-04236921 met primary endpoint in phase 2 ANDANTE in anti-TNF-refractory CD (49% vs 31%); GI abscess/perforation flagged as a safety concern.",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC6839832"),
    "IL1A_group": ("promising", "Lutikizumab (IL-1a/b) not better enough than adalimumab as UC monotherapy (numerically higher, active comparator, not a placebo failure); CD phase 2 incl. combination ongoing.",
                   "https://www.fiercebiotech.com/biotech/abbvies-il-1-asset-misses-mark-monotherapy-phase-2-ulcerative-colitis-study"),
    "PDE4A_group": ("promising", "Apremilast phase 2 UC: remission nominally better than placebo, phase 3 planned (no phase 3 result found). Tetomilast phase 2 UC missed primary endpoint. Mixed, no consensus failure.",
                    "https://cm.healio.com/news/gastroenterology/20180219/patients-with-ulcerative-colitis-achieve-remission-with-otezla ; https://pubmed.ncbi.nlm.nih.gov/17241861/"),
    "DHODH": ("promising", "Vidofludimus phase 2b CALDOSE-1 UC: induction missed primary endpoint, maintenance 30 mg superior to placebo at week 50. Mixed.",
              "https://www.clinicaltrialsarena.com/news/immunics-vidofludimus-reports-mixed-data-for-ulcerative-colitis"),
    # ---- one-off failures (keep, low weight)
    "SMAD7": ("one_off_failure", "Mongersen: positive phase 2, then single phase 3 (REVOLVE, CD) stopped for futility. Debated causes: endoscopic inclusion criteria and chemically different drug batches.",
              "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9864707/"),
    "OSMR": ("one_off_failure", "Vixarelimab: one phase 2 in UC (Moonglow, 79 pts) stopped for futility (2025). Never tested in Crohn's; OSM-OSMR biology supported in our CD data.",
             "https://ctv.veeva.com/study/a-study-to-evaluate-the-efficacy-safety-and-pharmacokinetics-of-vixarelimab-in-participants-with-m"),
    "TLR9_group": ("one_off_failure", "Cobitolimod (TLR9 agonist): positive phase 2b, then phase 3 CONCLUDE (UC) stopped for futility in 2023. One phase 3 failure.",
                   "https://clinicaltrials.gov/study/NCT04985968"),
    "IFNG": ("one_off_failure", "Fontolizumab: missed primary endpoint after one dose in phase 2 CD; response roughly doubled after two doses. Development stopped, reason not found.",
             "https://gut.bmj.com/content/55/8/1131"),
    "CXCL10": ("one_off_failure", "Eldelumab phase 2b UC missed primary endpoint, numerically better (and better in anti-TNF-naive); CD phase 2a efficacy not found.",
               "https://research.birmingham.ac.uk/en/publications/eldelumab-anti-ip-10-induction-therapy-for-ulcerative-colitis-a-r"),
    "MS4A1": ("one_off_failure", "Rituximab: one small UC pilot RCT (24 pts) with no significant effect; very low-quality evidence.",
              "https://www.pubmed.gov/21471566/"),
    "CSF2RA_group": ("one_off_failure", "Sargramostim (GM-CSF agonist) mixed: NEJM 2005 missed primary endpoint, later steroid-dependent CD trial positive (18.6% vs 4.9%), Cochrane: no clear benefit.",
                     "https://www.nature.com/articles/ncpgasthep0201 ; https://cochranelibrary.com/cdsr/doi/10.1002/14651858.CD008538.pub2/pdf/CDSR/CD008538/CD008538_abstract.pdf"),
    "MAPK14": ("one_off_failure", "Semapimod RCT in CD (152 pts) ineffective at tested doses, possible signal at higher cumulative dose. Doramapimod not checked.",
               "https://www.pubmed.gov/20551461/"),
    # ---- consensus failures (ignore)
    "CCR9": ("consensus_failure", "Vercirnon: SHIELD-1 phase 3 (608 pts) failed, programme suspended; peer review: efficacy as CD induction not demonstrated.",
             "https://gsk.com/en-gb/media/press-releases/gsk-announces-phase-iii-study-of-vercirnon-in-patients-with-moderate-to-severe-crohn-s-disease-did-not-meet-its-primary-endpoint"),
    "ICAM1": ("consensus_failure", "Alicaforsen IV not better than placebo in CD phase 2 and phase 3 trials (pouchitis enema is a separate, local use).",
              "https://pubmed.ncbi.nlm.nih.gov/28670932/"),
    "MMP9": ("consensus_failure", "Andecaliximab: UC phase 2/3 stopped at futility analysis and CD phase 2 negative; no signal in either disease.",
             "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6113706/"),
    "CD80_group": ("consensus_failure", "Abatacept: four placebo-controlled trials (CD and UC induction and maintenance), not efficacious (Sandborn 2012).",
                   "https://www.pubmed.gov/22504093/"),
    "CD3E_group": ("consensus_failure", "Visilizumab phase 2/3 UC terminated for no efficacy with more adverse events; authors: T-cell depletion strategies may not work in UC. Foralumab not checked.",
                   "https://gut.bmj.com/content/gutjnl/59/11/1485.full.pdf"),
    "IL13": ("consensus_failure", "Anrukinzumab and tralokinumab both failed in UC; Gut editorial 'Failure of interleukin 13 blockade in ulcerative colitis'. CD (QAX576) outcome not confirmed.",
             "https://gut.bmj.com/content/64/6/894.abstract"),
    "IL2RA_group": ("consensus_failure", "Daclizumab (Gut 2006) and basiliximab (Gastroenterology 2012) RCTs both failed in UC.",
                    "https://pmc.ncbi.nlm.nih.gov/articles/PMC1860086"),
    "IFNAR1_group": ("consensus_failure", "Interferon beta-1a: several placebo-controlled UC trials, no significant benefit.",
                     "https://pmc.ncbi.nlm.nih.gov/articles/PMC1773804"),
    # ---- unresolved
    "IL1RAP_group": ("unresolved", "Spesolimab (IL-36R): phase 2 UC trials completed, sponsor stopped UC development; efficacy numbers not found.",
                     "https://classic.clinicaltrials.gov/ct2/show/NCT03482635"),

    # ==== Added from Amass (TrialCore posted results + BiomedCore linked papers), 28 Nov 2026
    "CD40LG": ("promising", "Ravagalimab phase 2 UC (NCT03695185, n=42): authors conclude efficacious and safe in this proof-of-concept study (2026).",
               "https://clinicaltrials.gov/study/NCT03695185 ; PMID 41920263"),
    "MAP3K8": ("promising", "Tilpisertib phase 2 UC (n=19) endoscopic response 14-17% vs 0% placebo; stopped because a successor molecule (tilpisertib fosmecarbil) replaced it, now in first-in-human studies.",
               "https://clinicaltrials.gov/study/NCT04130919 ; PMID 42634341"),
    "PIKFYVE": ("one_off_failure", "Apilimod RCT in active CD (n=220): response 25-26% vs 29% placebo (P=0.71), enrolment closed; earlier studies small.",
                "PMID 19918967"),
    "RIPK1": ("one_off_failure", "GSK2982772 RCT in active UC (n=36): no efficacy difference vs placebo; authors: not promising as monotherapy.",
              "https://clinicaltrials.gov/study/NCT02903966 ; PMID 34389633"),
    "SIRT1": ("one_off_failure", "SRT2104 open-label UC study (n=17): no significant clinical activity; authors: further evaluation not warranted.",
              "PMID 26595549"),
    "CX3CL1": ("one_off_failure", "Quetmolimab (E6011): open-label CD signal (40% response), then small randomised phase 2 (n=25) with PRO2 change similar to placebo (-29% vs -26%).",
               "https://clinicaltrials.gov/study/NCT03733314 ; PMID 33599356"),
    "CCL11": ("one_off_failure", "Bertilimumab phase 2 UC (n=32) terminated by sponsor; posted Mayo change similar to placebo (2.7 vs 2.5).",
              "https://clinicaltrials.gov/study/NCT01671956"),
    "F13A1": ("one_off_failure", "Catridecacog phase 2 UC (n=20) terminated: screening data did not support the hypothesis.",
              "https://clinicaltrials.gov/study/NCT01706159"),
    "REN": ("one_off_failure", "Sitokiren: one UC phase 2 terminated for recruitment (n=3), one completed (n=53) without posted results; Open Targets lists an efficacy stop.",
            "https://clinicaltrials.gov/study/NCT05770609"),
    "CNR2": ("not_disease_modifying", "Olorinab (CB2 agonist) was tested for abdominal pain in CD (n=14, pain endpoints), not to treat the disease.",
             "https://clinicaltrials.gov/study/NCT03155945 ; PMID 36740814"),
    "GUCY2C": ("not_disease_modifying", "Plecanatide/dolcanatide are constipation/IBS drugs; no IBD disease-modifying trial found.",
               "PMID 32660770"),
    "IL4R": ("unresolved", "Dupilumab phase 2 in eosinophilic UC (LIBERTY-UC SUCCEED, n=68) still running.",
             "https://clinicaltrials.gov/study/NCT05731128"),
    "SELPLG": ("unresolved", "Neihulizumab phase 2 UC (n=24) terminated for operational reasons; single-arm, 64% response at week 16 in main cohort, no placebo.",
               "https://clinicaltrials.gov/study/NCT03298022"),
    "TNFRSF4": ("unresolved", "Rocatinlimab phase 2 UC (n=66) completed with open-label cohort responses only, no placebo comparison.",
                "https://clinicaltrials.gov/study/NCT02647866"),
    "ITGA2": ("unresolved", "Vatelizumab phase 2 UC trials terminated for slow recruitment, not efficacy.",
              "https://clinicaltrials.gov/study/NCT01659138"),
    "CXCR1_group": ("unresolved", "Elubrixin phase 2 UC terminated at n=3; drug no longer developed for UC.", "https://clinicaltrials.gov/study/NCT00748410"),
    "CCR5": ("unresolved", "HGS-1025 phase 1 withdrawn for business reasons before enrolling.", "https://clinicaltrials.gov/study/NCT01434576"),
    "TNFSF14": ("unresolved", "Quisovalimab phase 1 CD terminated for strategic reasons (n=8).", "https://clinicaltrials.gov/study/NCT03169894"),
    "ITGA2_dummy": ("unresolved", "", ""),
}
# Groups whose only trials are completed without posted results or papers in Amass (GPR84, FFAR2, IL21, CD14/TLR2,
# tamibarotene, oprelvekin, ESR2, IL18, CD52, CSF3R, FGFR2, HDAC, PTGER4, ELANE, NTSR1): checked in Amass, outcome not found.
AMASS_NO_RESULT = {"GPR84", "FFAR2", "IL21", "CD14_group", "RARA_group", "IL11RA", "ESR2", "IL18", "CD52", "CSF3R",
                   "FGFR2", "HDAC1_group", "PTGER4", "ELANE", "NTSR1"}
for g in AMASS_NO_RESULT:
    V.setdefault(g, ("unresolved", "Checked in Amass: trial(s) completed, terminated or ongoing with no posted results or linked publication.", "Amass TrialCore"))
V.pop("ITGA2_dummy")


if __name__ == "__main__":
    lab = pd.read_csv(LAB / "ibd_target_labels.csv")
    pos = lab[lab["label_positive"]].copy()
    v = pos["mechanism_group"].map(lambda g: V.get(g, ("not_checked", "Single small trial(s); literature not reviewed.", "")))
    pos["verdict"] = [x[0] for x in v]
    pos["evidence"] = [x[1] for x in v]
    pos["sources"] = [x[2] for x in v]
    # "ignore" means ignore the DRUG evidence, not the gene: genetics and our own data can still rank it
    # (e.g. IL2RA: IBD genetics 0.84, up in inflamed macrophages in both cohorts, drugs failed in UC).
    act = {"proven": "keep_boost", "promising": "keep", "one_off_failure": "keep_low",
           "unresolved": "keep_low", "not_checked": "keep_low",
           "consensus_failure": "ignore_drug_evidence", "not_disease_modifying": "ignore_drug_evidence"}
    # S6 clinical-precedence score (PLAN §4 S6), replacing clin_score from build_target_labels.py
    s6 = {"proven": 1.0, "promising": 0.7, "one_off_failure": 0.3, "unresolved": 0.3, "not_checked": 0.3,
          "consensus_failure": 0.0, "not_disease_modifying": 0.0}
    # Sample weight for the learned ranker's positive class (PLAN §6.3); 0 = not a positive
    w = {"proven": 1.0, "promising": 0.8, "one_off_failure": 0.5, "unresolved": 0.3, "not_checked": 0.3,
         "consensus_failure": 0.0, "not_disease_modifying": 0.0}
    pos["action"] = pos["verdict"].map(act)
    pos["s6_clin_score"] = pos["verdict"].map(s6)
    pos["train_weight"] = pos["verdict"].map(w)
    pos["train_positive"] = pos["train_weight"] > 0
    order = {"proven": 0, "promising": 1, "one_off_failure": 2, "unresolved": 3, "not_checked": 4, "consensus_failure": 5, "not_disease_modifying": 6}
    cols = ["symbol", "verdict", "action", "s6_clin_score", "train_positive", "train_weight", "best_stage", "best_drug",
            "mechanism_group", "expressed_in_focus", "evidence", "sources", "diseases", "drugs"]
    pos = pos.sort_values(["verdict", "mechanism_group", "symbol"], key=lambda s: s.map(order) if s.name == "verdict" else s)
    pos[cols].to_csv(LAB / "target_verdicts.csv", index=False)

    # Learned-ranker positives: one row per gene, weighted, with the grouping column for CV folds
    tr = pos[pos["train_positive"]][["symbol", "mechanism_group", "verdict", "train_weight", "expressed_in_focus"]]
    tr.to_csv(LAB / "training_positives.csv", index=False)

    g = pos.drop_duplicates("mechanism_group")
    print("genes:", pos["verdict"].value_counts().reindex(order).to_dict())
    print("groups:", g["verdict"].value_counts().reindex(order).to_dict())
    print("drug evidence ignored:", ", ".join(pos.loc[pos.action == "ignore_drug_evidence", "symbol"]))
    f = tr[tr["expressed_in_focus"]]
    print(f"training positives: {len(tr)} genes / {tr.mechanism_group.nunique()} groups; "
          f"in focus cells {len(f)} genes / {f.mechanism_group.nunique()} groups")

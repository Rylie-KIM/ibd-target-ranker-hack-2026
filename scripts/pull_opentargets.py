"""Pull Open Targets IBD evidence + clinical trial outcomes into per-gene tables.

Outputs (data/opentargets/):
  associations.csv   - every gene associated with IBD / Crohn's, overall + per-evidence-type scores
  trials_by_drug.csv - one row per drug x target x disease, with trial statuses and stop reasons
  gene_clinical.csv  - one row per gene: best stage, stop-reason counts, clinical_flag
"""
import json, time, urllib.request, collections, pathlib
import pandas as pd

API = "https://api.platform.opentargets.org/api/v4/graphql"
OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "opentargets"
OUT.mkdir(parents=True, exist_ok=True)

DISEASES = {"MONDO_0005265": "IBD", "MONDO_0005011": "Crohn", "MONDO_0005101": "UC"}

# Drugs Open Targets lists without a mechanism; mapped by hand (anti-TL1A antibodies).
MANUAL_MOA = {"DUVAKITUG": ("TNFSF15", "INHIBITOR"),
              "TULISOKIBART": ("TNFSF15", "INHIBITOR"),
              "AFIMKIBART": ("TNFSF15", "INHIBITOR")}

# Targets where blocking them made Crohn's disease worse in trials (secukinumab, brodalumab).
KNOWN_HARM = {"IL17A": "Secukinumab worsened Crohn's disease (Hueber et al., Gut 2012)",
              "IL17RA": "Brodalumab trial in Crohn's stopped for disease worsening"}

# Trials that ran to completion without benefit. Open Targets only records why trials *stopped early*,
# so these look clean in its data. Hand-curated; only well-documented cases.
NO_EFFICACY = {"CCR9": "vercirnon phase 3 in Crohn's failed",
               "IL13": "tralokinumab and anrukinzumab showed no clear benefit in UC",
               "IFNG": "fontolizumab showed no clear benefit in Crohn's",
               "ICAM1": "alicaforsen phase 3 in Crohn's failed",
               "MMP9": "andecaliximab showed no benefit in UC",
               "CD80": "abatacept showed no benefit in Crohn's or UC",
               "CD86": "abatacept showed no benefit in Crohn's or UC",
               "CSF2RA": "sargramostim missed its primary endpoint in Crohn's",
               "CSF2RB": "sargramostim missed its primary endpoint in Crohn's"}

# Targets of broad or supportive drugs (given to IBD patients, but not for IBD-specific biology).
BROAD = {"CRBN", "CUL4A", "DDB1", "RBX1",          # thalidomide / lenalidomide machinery
         "XDH", "FDPS", "GLP1R", "GIPR", "MC2R",   # allopurinol, bone, weight, ACTH
         "PTGS1", "PTGS2", "VDR", "DHFR", "PPAT", "IMPDH1", "IMPDH2", "FKBP1A",
         "NCBP1", "NCBP2", "ALOX5", "PPARG", "GUCY2C"}

STAGE_RANK = {"APPROVAL": 5, "PHASE_4": 5, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2,
              "PHASE_1_2": 1.5, "PHASE_1": 1, "EARLY_PHASE_1": 0.5, "PRECLINICAL": 0, "UNKNOWN": 0}
FAIL_CATS = {"Negative", "Safety_Sideeffects"}  # lack of efficacy or safety


def q(query, variables=None, tries=4):
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    for i in range(tries):
        try:
            req = urllib.request.Request(API, data=body, headers={"Content-Type": "application/json"})
            r = json.load(urllib.request.urlopen(req, timeout=120))
            if "errors" in r:
                raise RuntimeError(r["errors"])
            return r["data"]
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(2 ** i)


def pull_associations():
    query = """query($id:String!,$i:Int!){ disease(efoId:$id){ associatedTargets(page:{index:$i,size:500}){
      count rows{ score target{ id approvedSymbol } datatypeScores{ id score } } } } }"""
    frames = []
    for did, dname in [("MONDO_0005265", "IBD"), ("MONDO_0005011", "Crohn")]:
        i, rows = 0, []
        while True:
            at = q(query, {"id": did, "i": i})["disease"]["associatedTargets"]
            for r in at["rows"]:
                d = {"ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                     f"{dname}_overall": r["score"]}
                for s in r["datatypeScores"]:
                    d[f"{dname}_{s['id']}"] = s["score"]
                rows.append(d)
            i += 1
            if i * 500 >= at["count"]:
                break
        print(f"{dname}: {len(rows)} associated genes")
        frames.append(pd.DataFrame(rows).set_index(["ensembl_id", "symbol"]))
    df = frames[0].join(frames[1], how="outer").reset_index()
    return df.sort_values("IBD_overall", ascending=False)


def pull_trials():
    query = """query($id:String!){ disease(efoId:$id){ drugAndClinicalCandidates{ rows{
      maxClinicalStage drug{ name mechanismsOfAction{ rows{ actionType targets{ id approvedSymbol } } } }
      clinicalReports{ id trialOverallStatus trialWhyStopped trialStopReasonCategories clinicalStage } } } } }"""
    out, unmapped = [], set()
    for did, dname in DISEASES.items():
        for row in q(query, {"id": did})["disease"]["drugAndClinicalCandidates"]["rows"]:
            drug = (row["drug"] or {}).get("name") or "?"
            moa = (row["drug"] or {}).get("mechanismsOfAction") or {}
            pairs = [(t["approvedSymbol"], m["actionType"]) for m in moa.get("rows", []) for t in m["targets"]]
            if not pairs and drug in MANUAL_MOA:
                pairs = [MANUAL_MOA[drug]]
            if not pairs:
                unmapped.add(drug)
                continue
            reps = row["clinicalReports"]
            cats = collections.Counter(c for r in reps for c in r["trialStopReasonCategories"])
            why = sorted({r["trialWhyStopped"] for r in reps if r["trialWhyStopped"]})
            statuses = collections.Counter(r["trialOverallStatus"] or "NA" for r in reps)
            for sym, act in set(pairs):
                out.append({"symbol": sym, "drug": drug, "action": act, "disease": dname,
                            "max_stage": row["maxClinicalStage"], "n_reports": len(reps),
                            "n_failed_efficacy_or_safety": sum(cats[c] for c in FAIL_CATS),
                            "stop_categories": "; ".join(f"{k}:{v}" for k, v in cats.items()),
                            "statuses": "; ".join(f"{k}:{v}" for k, v in statuses.items()),
                            "why_stopped": " | ".join(why)[:600]})
    print(f"drugs without a mapped target (left out): {len(unmapped)}")
    (OUT / "unmapped_drugs.txt").write_text("\n".join(sorted(unmapped)))
    return pd.DataFrame(out)


def per_gene(trials):
    rows = []
    for sym, g in trials.groupby("symbol"):
        best = max(g["max_stage"], key=lambda s: STAGE_RANK.get(s, 0))
        approved = STAGE_RANK.get(best, 0) >= 5
        drugs_failed = g.loc[g["n_failed_efficacy_or_safety"] > 0, "drug"].unique()
        if sym in KNOWN_HARM:
            flag, note = "remove", KNOWN_HARM[sym]
        elif sym in BROAD:
            flag, note = "caution_broad", "target of a broad or supportive drug, not IBD-specific biology"
        elif approved:
            flag, note = "boost", "approved IBD drug"
        elif sym in NO_EFFICACY:
            flag, note = "lower", NO_EFFICACY[sym]
        elif STAGE_RANK.get(best, 0) >= 3 and not len(drugs_failed):
            flag, note = "boost", "phase 3, no efficacy/safety stops recorded"
        elif len(drugs_failed):
            flag, note = "lower", "trial(s) stopped for efficacy or safety: " + ", ".join(sorted(drugs_failed))
        else:
            flag, note = "neutral", "early-stage or stopped for other reasons"
        rows.append({"symbol": sym, "clinical_flag": flag, "best_stage": best,
                     "diseases": ",".join(sorted(g["disease"].unique())),
                     "drugs": ", ".join(sorted(g["drug"].unique()))[:400],
                     "actions": ",".join(sorted(g["action"].dropna().unique())),
                     "drugs_failed_eff_or_safety": ", ".join(sorted(drugs_failed)), "note": note})
    for sym, why in KNOWN_HARM.items():
        if sym not in trials["symbol"].values:
            rows.append({"symbol": sym, "clinical_flag": "remove", "note": why})
    order = {"boost": 0, "neutral": 1, "caution_broad": 2, "lower": 3, "remove": 4}
    df = pd.DataFrame(rows)
    return df.sort_values(["clinical_flag", "symbol"], key=lambda s: s.map(order) if s.name == "clinical_flag" else s)


if __name__ == "__main__":
    assoc = pull_associations()
    assoc.to_csv(OUT / "associations.csv", index=False)
    trials = pull_trials()
    trials.to_csv(OUT / "trials_by_drug.csv", index=False)
    genes = per_gene(trials)
    genes.to_csv(OUT / "gene_clinical.csv", index=False)
    # One combined per-gene table: evidence scores + clinical flag
    merged = assoc.merge(genes, on="symbol", how="outer")
    merged["clinical_flag"] = merged["clinical_flag"].fillna("no_trials")
    merged.sort_values("IBD_overall", ascending=False).to_csv(OUT / "ibd_gene_evidence.csv", index=False)
    print(genes["clinical_flag"].value_counts().to_string())
    print(f"written to {OUT}")

"""Trial-level records (one row per trial x drug x target) for IBD/CD/UC from Open Targets."""
import json, time, urllib.request, pathlib, pandas as pd
API="https://api.platform.opentargets.org/api/v4/graphql"
ROOT=pathlib.Path(__file__).resolve().parent.parent
def q(s, v):
    for i in range(4):
        try:
            r=urllib.request.Request(API,data=json.dumps({"query":s,"variables":v}).encode(),headers={"Content-Type":"application/json"})
            d=json.load(urllib.request.urlopen(r,timeout=120))
            if "errors" in d: raise RuntimeError(d["errors"])
            return d["data"]
        except Exception:
            if i==3: raise
            time.sleep(2**i)
Q="""query($id:String!){ disease(efoId:$id){ drugAndClinicalCandidates{ rows{ drug{ name mechanismsOfAction{ rows{ targets{ approvedSymbol } } } }
  clinicalReports{ id url source title trialPhase clinicalStage trialOverallStatus trialWhyStopped trialStopReasonCategories year trialStartDate countries trialLiterature{ id } trialSponsor{ name agencyClass } trialPrimaryPurpose } } } } }"""
manual={"DUVAKITUG":"TNFSF15","TULISOKIBART":"TNFSF15","AFIMKIBART":"TNFSF15"}
rows=[]
for did,dn in {"MONDO_0005265":"IBD","MONDO_0005011":"Crohn","MONDO_0005101":"UC"}.items():
    for r in q(Q,{"id":did})["disease"]["drugAndClinicalCandidates"]["rows"]:
        drug=(r["drug"] or {}).get("name") or "?"
        moa=((r["drug"] or {}).get("mechanismsOfAction") or {}).get("rows",[])
        tg=sorted({t["approvedSymbol"] for m in moa for t in m["targets"]}) or ([manual[drug]] if drug in manual else [])
        for c in r["clinicalReports"]:
            rows.append({"disease":dn,"drug":drug,"targets":",".join(tg),"trial_id":c["id"],"source":c["source"],"url":c["url"],
              "phase":c["trialPhase"] or c["clinicalStage"],"status":c["trialOverallStatus"],"why_stopped":c["trialWhyStopped"],
              "stop_categories":";".join(c["trialStopReasonCategories"]),"year":c["year"],"start":c["trialStartDate"],
              "countries":";".join(c["countries"] or []),"n_papers":len(c["trialLiterature"] or []),
              "pmids":";".join(str(x["id"]) for x in (c["trialLiterature"] or [])[:5]),"sponsor":(c.get("trialSponsor") or {}).get("name"),"purpose":c["trialPrimaryPurpose"],"title":(c["title"] or "")[:200]})
df=pd.DataFrame(rows).drop_duplicates()
df.to_csv(ROOT/"results/labels/trial_records.csv",index=False)
print(len(df),"trial rows;",df.trial_id.nunique(),"distinct trials;",df.drug.nunique(),"drugs")
print(df.source.value_counts().to_dict())

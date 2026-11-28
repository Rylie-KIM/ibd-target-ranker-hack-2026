"""Pull trial outcomes and linked papers from Amass for the 'not_checked' target groups.

Reads the API key from ~/.config/amass/key (never stored in the repo).
Writes results/labels/amass_evidence.json  (one entry per mechanism group).
Cost: 1 lookup + 1 get per trial + 1 small paper search per drug (~$1-2 total).
"""
import json, pathlib, time, urllib.parse, urllib.request
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
LAB = ROOT / "results" / "labels"
API = "https://api.amass.tech/api/v1"
KEY = (pathlib.Path.home() / ".config" / "amass" / "key").read_text().strip()
spent = 0


def call(path, body=None):
    global spent
    req = urllib.request.Request(API + path, data=json.dumps(body).encode() if body else None,
                                 headers={"Authorization": f"Bearer {KEY}", "Content-Type": "application/json"},
                                 method="POST" if body else "GET")
    for i in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                spent += int(r.headers.get("X-Amass-Credit-Cost", 0) or 0)
                if int(r.headers.get("X-RateLimit-Remaining", 10) or 10) < 3:
                    time.sleep(20)
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(int(e.headers.get("Retry-After", 15)))
                continue
            raise
    raise RuntimeError("rate limited")


def short_outcomes(outcomes):
    """Keep primary-outcome results: title, groups and any p-values."""
    out = []
    for o in outcomes or []:
        if str(o.get("type", "")).upper() not in ("PRIMARY", ""):
            continue
        out.append({"title": o.get("title"), "analyses": [
            {k: a.get(k) for k in ("pValue", "statisticalMethod", "paramType", "paramValue") if a.get(k) is not None}
            for a in (o.get("analyses") or [])][:4],
            "groups": [g.get("title") for g in (o.get("groups") or [])][:5]})
    return out[:3]


if __name__ == "__main__":
    v = pd.read_csv(LAB / "target_verdicts.csv")
    groups = v[v["verdict"] == "not_checked"].groupby("mechanism_group")["symbol"].apply(list).to_dict()
    tr = pd.read_csv(LAB / "trial_records.csv")
    tr = tr[tr["source"] == "ClinicalTrials.gov"].assign(target=tr["targets"].str.split(",")).explode("target")
    sym2grp = {s: g for g, ss in groups.items() for s in ss}
    tr = tr[tr["target"].isin(sym2grp)].assign(group=lambda d: d["target"].map(sym2grp))
    tr = tr.assign(trial_id=tr["trial_id"].str.upper())
    ncts = sorted(set(tr["trial_id"]))
    print(f"{len(groups)} groups, {len(ncts)} trials")

    lk = call("/cores/trialcore/records/lookup", {"items": [{"nctId": n} for n in ncts]})
    nct2id = {e["input"]["nctId"]: e["amassIds"][0] for e in lk["data"] if e.get("amassIds")}

    trials = {}
    for n, aid in nct2id.items():
        r = call(f"/cores/trialcore/records/{aid}?include=outcomes&include=referencesBiomedCore")["data"]
        trials[n] = {"phase": r.get("phase"), "status": r.get("overallStatus"), "whyStopped": r.get("whyStopped"),
                     "enrollment": r.get("enrollment"), "conditions": r.get("conditions"), "hasResults": r.get("hasResults"),
                     "primaryOutcome": (r.get("primaryOutcomeMeasures") or [])[:2],
                     "results": short_outcomes(r.get("outcomes")),
                     "papers": [p if isinstance(p, str) else p.get("amassId") for p in (r.get("referencesBiomedCore") or [])][:5]}

    paper_ids = sorted({p for t in trials.values() for p in t["papers"] if p})
    papers = {}
    for pid in paper_ids[:60]:
        r = call(f"/cores/biomedcore/records/{pid}")["data"]
        papers[pid] = {"pmid": r.get("pmid"), "title": r.get("title"), "date": r.get("publicationDate"),
                       "abstract": (r.get("abstract") or "")[-900:]}

    out = {}
    for g, syms in groups.items():
        t = tr[tr["group"] == g]
        drugs = sorted(set(t["drug"])) or sorted(set(v.loc[v["mechanism_group"] == g, "best_drug"]))
        searched = []
        for d in drugs[:2]:
            q = urllib.parse.quote(f"{d.split()[0].title()} colitis")
            res = call(f"/cores/biomedcore/records?query={q}&publicationTypes=Clinical%20Trial&limit=3")
            searched += [{"pmid": r.get("pmid"), "title": r.get("title"), "date": r.get("publicationDate")}
                         for r in res.get("data", [])]
        out[g] = {"genes": syms, "drugs": drugs,
                  "trials": {n: trials.get(n) for n in sorted(set(t["trial_id"]))},
                  "linked_papers": [papers[p] for n in set(t["trial_id"]) for p in (trials.get(n) or {}).get("papers", []) if p in papers],
                  "searched_papers": searched}
    (LAB / "amass_evidence.json").write_text(json.dumps(out, indent=1, default=str))
    print(f"done; spent {spent} credits (${spent/100:.2f})")

"""Cleaned IBD drug-target labels for S6 and the learned ranker (PLAN §4 S6, §6.3).

Reads  results/opentargets/trials_by_drug.csv  (drug x target x disease rows from Open Targets 26.09)
       results/de/de_summary.csv, results/de/lineage_cpm.csv  (to mark genes active in focus cells)
Writes results/labels/drug_categories.csv   one row per drug: category, number of targets, best stage
       results/labels/ibd_target_labels.csv one row per gene: stage, drugs, selectivity, clin_score,
                                            label_positive, mechanism_group, expressed_in_focus

Each drug is put in one category by hand (lists below). Default = disease_modifying.
  disease_modifying   tested to change IBD itself                        -> can be a positive label
  broad_immunosuppressant  works in IBD but via generic machinery
                      (steroids, thiopurines, methotrexate, calcineurin, aminosalicylates)
                                                                         -> flagged, not positive by default
  symptom_or_comorbidity   pain, mood, nausea, bone, weight, metabolism, infection, transplant conditioning,
                      cancer drugs given to IBD patients                 -> dropped
  harmful             made Crohn's worse                                 -> gene removed
"""
import pathlib
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
OT, DE, OUT = ROOT / "results" / "opentargets", ROOT / "results" / "de", ROOT / "results" / "labels"
OUT.mkdir(parents=True, exist_ok=True)

MAX_SELECTIVE_TARGETS = 4   # PLAN prefers <= 3; 4 keeps the JAK and PDE4 inhibitors, which hit one family

SYMPTOM_OR_COMORBIDITY = {
    # pain, anaesthesia, cannabinoids
    "ACETAMINOPHEN", "CELECOXIB", "ROPIVACAINE", "CANNABIDIOL", "DRONABINOL", "NABILONE",
    # mood, sleep, addiction, appetite
    "NALTREXONE", "MIRTAZAPINE", "BUPROPION", "DULOXETINE", "PHENTERMINE", "MODAFINIL", "MELATONIN",
    "TOPIRAMATE",
    # allergy, acid
    "DESLORATADINE", "DIPHENHYDRAMINE", "RUPATADINE", "OMEPRAZOLE",
    # metabolism, weight, lipids, diabetes, bone, gout, growth
    "METFORMIN", "TIRZEPATIDE", "ATORVASTATIN", "PRAVASTATIN", "ROSUVASTATIN", "FENOFIBRATE",
    "DAPAGLIFLOZIN", "EMPAGLIFLOZIN", "ZOLEDRONIC ACID", "DENOSUMAB", "ALLOPURINOL", "FEBUXOSTAT",
    "SOMATROPIN", "CALCITRIOL", "CHOLECALCIFEROL", "ERGOCALCIFEROL",
    # short bowel, carcinoid diarrhoea, liver/bile comorbidity (PSC)
    "TEDUGLUTIDE", "TELOTRISTAT", "URSODIOL",
    # antibiotic (MMP hits are off-target), transplant conditioning, cancer immunotherapy
    "DOXYCYCLINE", "FLUDARABINE PHOSPHATE", "CLOFARABINE", "NIVOLUMAB", "CETRELIMAB", "TREMELIMUMAB",
    "ADECATUMUMAB",
    # thalidomide machinery (PLAN §4 S6)
    "THALIDOMIDE", "LENALIDOMIDE",
}
BROAD_IMMUNOSUPPRESSANT = {
    "MESALAMINE", "BALSALAZIDE", "BALSALAZIDE DISODIUM", "OLSALAZINE", "OLSALAZINE SODIUM", "SULFASALAZINE",
    "AZATHIOPRINE", "MERCAPTOPURINE", "THIOGUANINE", "METHOTREXATE",
    "MYCOPHENOLATE MOFETIL", "MYCOPHENOLIC ACID", "TACROLIMUS", "TACROLIMUS ANHYDROUS", "SIROLIMUS",
    "CYCLOSPORINE", "CORTICOTROPIN ZINC HYDROXIDE", "VAMOROLONE",
    "BECLOMETHASONE DIPROPIONATE", "BETAMETHASONE", "BETAMETHASONE ACETATE", "BETAMETHASONE DIPROPIONATE",
    "BETAMETHASONE SODIUM PHOSPHATE", "BUDESONIDE", "DEXAMETHASONE", "DEXAMETHASONE SODIUM PHOSPHATE",
    "HYDROCORTISONE", "HYDROCORTISONE ACETATE", "METHYLPREDNISOLONE", "METHYLPREDNISOLONE ACETATE",
    "METHYLPREDNISOLONE SODIUM SUCCINATE", "PREDNISOLONE", "PREDNISONE", "TRIAMCINOLONE",
    "TRIAMCINOLONE ACETONIDE", "TRIAMCINOLONE HEXACETONIDE",
}
HARMFUL = {"SECUKINUMAB", "BRODALUMAB"}   # worsened Crohn's -> IL17A, IL17RA removed

# Completed without benefit (Open Targets only records early stops). Same list as pull_opentargets.py.
NO_EFFICACY_GENES = {"CCR9", "IL13", "IFNG", "ICAM1", "MMP9", "CD80", "CD86", "CSF2RA", "CSF2RB"}

STAGE = {"APPROVAL": 4, "PHASE_4": 4, "PHASE_3": 3, "PHASE_2_3": 2.5, "PHASE_2": 2,
         "PHASE_1_2": 1.5, "PHASE_1": 1, "EARLY_PHASE_1": 0.5, "UNKNOWN": 0, "PRECLINICAL": 0}
STAGE_NAME = {4: "approved", 3: "phase_3", 2.5: "phase_2_3", 2: "phase_2", 1.5: "phase_1_2",
              1: "phase_1", 0.5: "phase_1", 0: "unknown"}


def category(drug):
    if drug in HARMFUL: return "harmful"
    if drug in SYMPTOM_OR_COMORBIDITY: return "symptom_or_comorbidity"
    if drug in BROAD_IMMUNOSUPPRESSANT: return "broad_immunosuppressant"
    return "disease_modifying"


def clin_score(stage, failed):
    """PLAN §4 S6: approved 1.0, phase 3 0.8, phase 2 0.6, phase 1 0.4, failed for efficacy 0.1."""
    if failed: return 0.1
    return 1.0 if stage >= 4 else 0.8 if stage >= 3 else 0.6 if stage >= 2 else 0.4 if stage >= 1 else 0.2


if __name__ == "__main__":
    t = pd.read_csv(OT / "trials_by_drug.csv")
    t["stage"] = t["max_stage"].map(STAGE).fillna(0)
    t["failed_row"] = t["n_failed_efficacy_or_safety"].fillna(0) > 0

    # ---- drugs
    d = t.groupby("drug").agg(n_targets=("symbol", "nunique"), best_stage=("stage", "max"),
                              targets=("symbol", lambda s: ",".join(sorted(set(s)))),
                              any_failed=("failed_row", "any")).reset_index()
    d["category"] = d["drug"].map(category)
    d["selective"] = d["n_targets"] <= MAX_SELECTIVE_TARGETS
    d["best_stage"] = d["best_stage"].map(STAGE_NAME)
    d.sort_values(["category", "drug"]).to_csv(OUT / "drug_categories.csv", index=False)
    t = t.merge(d[["drug", "category", "n_targets", "selective"]], on="drug")

    # ---- mechanism groups: genes linked through a shared *selective* kept drug (connected components).
    # Promiscuous drugs (> MAX_SELECTIVE_TARGETS) do not link genes, or e.g. pentoxifylline would merge
    # the PDE4 family with 20 other genes. Genes reached only by promiscuous drugs are grouped per drug.
    kept = t[t["category"].isin(["disease_modifying", "broad_immunosuppressant"])]
    parent = {}
    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for g in kept["symbol"].unique():
        find(g)
    for _, genes in kept[kept["selective"]].groupby("drug")["symbol"]:
        genes = sorted(set(genes))
        for g in genes[1:]:
            parent[find(g)] = find(genes[0])
    sel_genes = set(kept.loc[kept["selective"], "symbol"])
    for drug, genes in kept[~kept["selective"]].groupby("drug")["symbol"]:
        only_promiscuous = sorted(set(genes) - sel_genes)
        for g in only_promiscuous[1:]:
            parent[find(g)] = find(only_promiscuous[0])
    best_stage_gene = kept.groupby("symbol")["stage"].max()
    members = {}
    for g in kept["symbol"].unique():
        members.setdefault(find(g), []).append(g)
    group_name = {}
    for root, gs in members.items():
        lead = sorted(gs, key=lambda x: (-best_stage_gene[x], x))[0]
        group_name[root] = lead if len(gs) == 1 else f"{lead}_group"

    # ---- genes in focus cells (passed the DE count filter in >= 1 focus subtype)
    de_genes = set(pd.read_csv(DE / "de_summary.csv", usecols=["gene"])["gene"])
    cpm = pd.read_csv(DE / "lineage_cpm.csv", index_col=0)
    focus_cols = [c for c in cpm.columns if not c.startswith("cat:")]

    rows = []
    for sym, g in t.groupby("symbol"):
        dm = g[g["category"] == "disease_modifying"]
        br = g[g["category"] == "broad_immunosuppressant"]
        dm_sel = dm[dm["selective"]]
        if (g["category"] == "harmful").any():
            status = "harmful"
        elif len(dm):
            status = "disease_modifying"
        elif len(br):
            status = "broad_immunosuppressant"
        else:
            status = "symptom_or_comorbidity"
        use = dm_sel if len(dm_sel) else dm if len(dm) else br
        best = use["stage"].max() if len(use) else g["stage"].max()
        failed = sym in NO_EFFICACY_GENES or (len(use) > 0 and use["failed_row"].all() and best < 4)
        rows.append({
            "symbol": sym,
            "status": status,
            "label_positive": status == "disease_modifying" and len(dm_sel) > 0,
            "best_stage": STAGE_NAME[best],
            "clin_score": 0.0 if status == "harmful" else
                          clin_score(best, failed) if status in ("disease_modifying", "broad_immunosuppressant") else 0.0,
            "failed_efficacy": bool(failed),
            "selective_drug_available": len(dm_sel) > 0,
            "best_drug": use.sort_values(["stage", "n_targets"], ascending=[False, True])["drug"].iloc[0] if len(use) else "",
            "min_drug_targets": int(use["n_targets"].min()) if len(use) else int(g["n_targets"].min()),
            "n_drugs": g["drug"].nunique(),
            "drugs": ", ".join(sorted(set(g["drug"])))[:300],
            "diseases": ",".join(sorted(set(g["disease"]))),
            "mechanism_group": group_name.get(find(sym), "") if sym in parent else "",
            "expressed_in_focus": sym in de_genes,
            "max_focus_cpm": round(float(cpm.loc[sym, focus_cols].max()), 2) if sym in cpm.index else None,
        })
    lab = pd.DataFrame(rows)
    order = {"disease_modifying": 0, "broad_immunosuppressant": 1, "harmful": 2, "symptom_or_comorbidity": 3}
    lab = lab.sort_values(["status", "clin_score", "symbol"], ascending=[True, False, True],
                          key=lambda s: s.map(order) if s.name == "status" else s)
    lab.to_csv(OUT / "ibd_target_labels.csv", index=False)

    pos = lab[lab["label_positive"]]
    print("drugs by category:", d["category"].value_counts().to_dict())
    print("genes by status:", lab["status"].value_counts().to_dict())
    print(f"positive labels: {len(pos)} genes, {pos['mechanism_group'].nunique()} mechanism groups, "
          f"{pos['expressed_in_focus'].sum()} expressed in focus cells")
    print("positives by stage:", pos["best_stage"].value_counts().to_dict())

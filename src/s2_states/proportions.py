"""S2 step 1: per-donor share of each myeloid state, inflamed vs healthy (PLAN §4 S2).

Every macrophage and monocyte of the full atlas is in the 300k sample, so these shares are valid
(the other 50 labels are capped per condition and their abundance is not).

Settings:
  * denominator = all macrophages + monocytes of a donor (every MYELOID label, ITGA4+ included)
  * donors need >= MIN_MYELOID myeloid cells
  * test: Wilcoxon rank-sum (Mann-Whitney U, two-sided, tie-corrected normal approximation),
    CD_inflamed vs Healthy (used for the score) and CD_uninflamed vs Healthy (reported only)
  * effect = log2((mean share in arm + PSEUDO) / (mean share in Healthy + PSEUDO))
  * a state is expanding if the inflamed-vs-healthy effect > 0 and p < ALPHA
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

MYELOID = [
    "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+",
]
STATES = {  # short name (file names) -> atlas label
    "mono_S100A8": "Monocytes S100A8/9+",
    "mono_SOD2": "Monocytes SOD2+",
    "macro_CXCL9": "Macrophages CCL3/4+ CXCL9/10+",
}
MIN_MYELOID = 20
PSEUDO = 1e-3
ALPHA = 0.05
HEALTHY = "Healthy"
ARMS = ["CD_inflamed", "CD_uninflamed"]
DONOR_COLS = ["condition", "cohort", "sex", "age_binned_10", "chip_version"]


def donor_shares(obs: pd.DataFrame) -> pd.DataFrame:
    """One row per donor with >= MIN_MYELOID myeloid cells: metadata, cell counts, shares."""
    lab = obs["label"].astype(str)
    o = obs.loc[lab.isin(MYELOID).values]
    counts = pd.crosstab(o["individual_id"].astype(str), o["label"].astype(str))
    counts = counts.reindex(columns=MYELOID, fill_value=0)
    meta = (obs[["individual_id"] + DONOR_COLS].astype(str)
            .drop_duplicates("individual_id").set_index("individual_id"))
    n = counts.sum(1)
    shares = counts.div(n, axis=0)
    df = meta.loc[counts.index].copy()
    df["n_myeloid"] = n
    for lab_ in MYELOID:
        df[f"n_{lab_}"] = counts[lab_]
    for lab_ in MYELOID:
        df[f"share_{lab_}"] = shares[lab_]
    df["kept"] = (n >= MIN_MYELOID).astype(int)
    df.index.name = "individual_id"
    return df.reset_index()


def test_states(per_donor: pd.DataFrame) -> pd.DataFrame:
    """Rank-sum test and expansion effect for every myeloid label, each arm vs Healthy."""
    d = per_donor[per_donor["kept"] == 1]
    rows = []
    h_all = d[d["condition"] == HEALTHY]
    for lab_ in MYELOID:
        h = h_all[f"share_{lab_}"].to_numpy()
        for arm in ARMS:
            x = d.loc[d["condition"] == arm, f"share_{lab_}"].to_numpy()
            p = mannwhitneyu(x, h, alternative="two-sided").pvalue
            eff = np.log2((x.mean() + PSEUDO) / (h.mean() + PSEUDO))
            rows.append({
                "label": lab_, "contrast": f"{arm}_vs_{HEALTHY}", "n_arm": len(x), "n_healthy": len(h),
                "mean_share_arm": x.mean(), "mean_share_healthy": h.mean(),
                "median_share_arm": np.median(x), "median_share_healthy": np.median(h),
                "effect_log2": eff, "p_ranksum": p,
                "is_s2_state": int(lab_ in STATES.values()),
            })
    t = pd.DataFrame(rows)
    infl = t["contrast"] == f"CD_inflamed_vs_{HEALTHY}"
    t["expanding"] = ((t["is_s2_state"] == 1) & infl & (t["effect_log2"] > 0) & (t["p_ranksum"] < ALPHA)).astype(int)
    return t

"""S1 design check: fibroblast DE under five covariate designs (review, 28 Nov, Seoyeon).

Why: chip-b donors are (almost) all inflamed and chip-NA donors all healthy, so `chip_version` is
confounded with condition. Question: does the chip term only cost power, or does it remove a real
technical difference? Design E (chip-b / NA donors dropped, no chip term) is the clean comparison.

Reuses src/s1_de/pseudobulk.py unchanged except COVARS and the donor set; no shrinkage.
Writes results/s1_de/chip_experiment.csv. Needs PyDESeq2 0.7.0 (Python >= 3.12), ~2 min:
    python -m src.s1_de.chip_experiment
"""
import time
import warnings

import numpy as np
import pandas as pd

from src import common
from src.s1_de import pseudobulk as s1pb

warnings.filterwarnings("ignore")

DESIGNS = {
    "A current (n_genes+sex+age+chip)": (["n_genes_mean", "sex", "age_binned_10", "chip_version"], False),
    "B no chip": (["n_genes_mean", "sex", "age_binned_10"], False),
    "C no n_genes": (["sex", "age_binned_10", "chip_version"], False),
    "D sex+age only": (["sex", "age_binned_10"], False),
    "E drop chip-b/NA donors, no chip": (["n_genes_mean", "sex", "age_binned_10"], True),
}
MARKERS = {"OSMR": "ENSG00000145623", "CCL2": "ENSG00000108691"}


def main() -> None:
    t0 = time.time()
    amb = s1pb.ambient_ids()
    X, obs, genes = s1pb.load_focus()
    counts, meta = s1pb.pseudobulk(X, obs, "Fibroblasts")
    rows = []
    for name, (cov, drop) in DESIGNS.items():
        s1pb.COVARS = cov
        keep = ~meta["chip_version"].isin(["chip-b", "NA"]).to_numpy() if drop else np.ones(len(meta), bool)
        res = {c: s1pb.run_one(counts[keep], meta[keep], genes, c, shrink=False)[0]
               for c in ["all", "Discovery", "Replication"]}
        d, r, a = res["Discovery"], res["Replication"], res["all"]
        j = d[["log2FoldChange", "padj"]].join(r[["log2FoldChange", "padj"]], lsuffix="_d", rsuffix="_r")
        rep = (j.padj_d < 0.05) & (j.padj_r < 0.05) & (np.sign(j.log2FoldChange_d) == np.sign(j.log2FoldChange_r))
        rep = rep[~rep.index.isin(amb)]
        m = meta[keep]
        rows.append({"design": name,
                     "donors infl/healthy (all)": f"{(m.condition == 'CD_inflamed').sum()}/{(m.condition == 'Healthy').sum()}",
                     "all padj<0.05": int((a.padj < 0.05).sum()), "Disc padj<0.05": int((d.padj < 0.05).sum()),
                     "Repl padj<0.05": int((r.padj < 0.05).sum()), "replicating (no ambient)": int(rep.sum()),
                     **{f"{g} rep": bool(rep.get(e, False)) for g, e in MARKERS.items()}})
        print(rows[-1], f"({time.time() - t0:.0f}s)", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(common.results_dir("s1_de") / "chip_experiment.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()

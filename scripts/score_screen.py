"""Score one person's third of the Geneformer screen -> results_<tag>.csv (PLAN §4 S3, §10 columns).

Usage (repo root):  .venv/bin/python scripts/score_screen.py <embeddings.npy> <tag>
Then copy data/screen/results_<tag>.csv to results/s3_geneformer/split/ and push.

Per knockout gene g (30 edited inflamed cells, each paired with its unedited copy):
  shift_i  = (d(control_i, H) - d(knockout_i, H)) / d(control_i, H)   H = healthy reference centroid, d = cosine distance
  delta    = mean shift_i                (> 0 = moved toward healthy)
  z        = (delta - mean null delta) / sd null delta   (50 shared null genes)
  ci_low   = 2.5th percentile of delta over 2,000 donor bootstraps (control cells are one per donor)
  passed   = z >= 2 and ci_low > 0
Untested genes (detected in < 10% of inflamed fibroblasts) come from untested_<tag>.csv with tested = 0.
Also re-checks the gates: row count, duplicate = control, donor-grouped AUROC >= 0.65.
"""
import sys, pathlib, warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score

ROOT = pathlib.Path(__file__).resolve().parent.parent
D = ROOT / "data" / "screen"
RNG = np.random.default_rng(1)


def unit(A): return A / np.linalg.norm(A, axis=-1, keepdims=True)


if __name__ == "__main__":
    emb, tag = sys.argv[1], sys.argv[2]
    E = np.load(emb).astype(np.float64)
    man = pd.read_csv(D / f"screen_manifest_{tag}.csv", keep_default_na=False)
    assert E.shape[0] == len(man), f"rows: embeddings {E.shape[0]} vs manifest {len(man)}"
    print(f"1. rows {E.shape[0]:,} = manifest -> PASS")
    role, pert = man["role"].to_numpy(), man["perturbation"].to_numpy()
    U = unit(E)
    ctrl = U[pert == "control"]; n = len(ctrl)
    dup = U[pert == "duplicate"]
    print(f"2. duplicate vs control cosine distance {np.mean(1 - np.sum(ctrl * dup, 1)):.1e}")

    sel = np.isin(role, ["reference", "auroc", "control"])
    y = (role[sel] != "reference").astype(int); Xs = E[sel]; grp = man.loc[sel, "donor"].to_numpy()
    pred = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(Xs, y, grp):
        pred[te] = LogisticRegression(max_iter=2000, C=0.1).fit(Xs[tr], y[tr]).predict_proba(Xs[te])[:, 1]
    auc = roc_auc_score(y, pred)
    print(f"3. AUROC {auc:.3f} ->", "PASS" if auc >= 0.65 else "FAIL: S3 must be dropped as a source")

    H = unit(E[role == "reference"].mean(0))
    d0 = 1 - ctrl @ H
    # blocks are contiguous runs of n rows, in control-cell order
    starts = {p: i for i, p in reversed(list(enumerate(pert)))}
    def shifts(p):
        s = starts[p]; K = U[s:s + n]
        return (d0 - (1 - K @ H)) / d0
    boot = RNG.integers(0, n, size=(2000, n))

    rows = []
    for r in ["null", "knockout"]:
        for p in pd.unique(pert[role == r]):
            s = shifts(p); i = starts[p]
            rows.append({"ensembl_id": man.at[i, "ensembl_id"], "symbol": p, "role": r, "delta": s.mean(),
                         "ci_low": np.percentile(s[boot].mean(1), 2.5), "frac_toward_healthy": (s > 0).mean()})
    R = pd.DataFrame(rows)
    nul = R[R.role == "null"]["delta"]; mu, sd = nul.mean(), nul.std(ddof=1)
    R["z"] = (R["delta"] - mu) / sd
    nulls = R[R.role == "null"]
    K = R[R.role == "knockout"].drop(columns="role").copy()
    K["tested"] = 1
    K["passed"] = ((K["z"] >= 2) & (K["ci_low"] > 0)).astype(int)

    unt = pd.read_csv(D / f"untested_{tag}.csv")[["ensembl_id", "symbol"]].assign(tested=0, passed=0)
    out = pd.concat([K, unt], ignore_index=True)[["ensembl_id", "symbol", "tested", "delta", "z", "ci_low", "passed", "frac_toward_healthy"]]
    out = out.sort_values(["tested", "z"], ascending=[False, False])
    p = D / f"results_{tag}.csv"; out.to_csv(p, index=False)
    nulls.to_csv(D / f"null_scores_{tag}.csv", index=False)
    print(f"4. nulls: mean delta {mu:.2e}, sd {sd:.2e}; null genes with z >= 2: {(nulls.z >= 2).sum()}/{len(nulls)}")
    print(f"   tested {int(out.tested.sum())}, untested {int((out.tested == 0).sum())}, passed {int(out.passed.sum())}")
    print(K.sort_values("z", ascending=False).head(25)[["symbol", "delta", "z", "ci_low", "passed"]].round(4).to_string(index=False))
    print(f"written {p}")

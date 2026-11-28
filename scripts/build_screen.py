"""Build one person's third of the full Geneformer knockout screen (PLAN §4 S3).

Usage (repo root):  .venv/bin/python scripts/build_screen.py --tag <pat|dae|batuhan> [--n-null 50]
  --block defaults to results/s3_geneformer/split/genes_<tag>.csv. Needs the atlas in data/.

Testable rule (same for Pat, Dae, Batuhan): gene detected (count > 0) in >= 10% of ALL inflamed
fibroblasts in the atlas. Every other gene in the block goes in the results as tested = 0.

Shared parts, identical for everyone because they use the same seed and no block-specific input:
  reference  100 healthy fibroblasts      auroc  70 extra inflamed fibroblasts
  control    30 inflamed fibroblasts      duplicate  the 30 controls again (run-noise check)
  null_<G>   30 controls with a random gene zeroed. Null pool: clean, not DE in fibroblasts
             (padj > 0.5), testable genome-wide; drawn genome-wide so all three thirds share them.
  (The cell picks reproduce build_pilot.py exactly: same seed, same draw order.)
Block part: <GENE> = the 30 controls with that gene's counts set to 0.

Outputs in data/screen/: screen_<tag>.h5ad, screen_manifest_<tag>.csv, untested_<tag>.csv
"""
import pathlib, argparse
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "screen"; OUT.mkdir(parents=True, exist_ok=True)
RNG = np.random.default_rng(20261128)
N_REF, N_AUROC, N_CTRL, MIN_DET = 100, 70, 30, 0.10


def donor_balanced(obs, n, per_donor):  # identical to build_pilot.py so the same cells are drawn
    picks = []
    for _, g in obs.groupby("individual_id", observed=True):
        picks += list(RNG.choice(g.index, size=min(per_donor, len(g)), replace=False))
    picks = list(RNG.permutation(picks))
    return picks[:n] if len(picks) >= n else picks + list(RNG.choice(obs.index.difference(picks), n - len(picks), replace=False))


def zero_col(m, j):
    m = m.copy(); m.data[m.indices == j] = 0; m.eliminate_zeros(); return m


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--block"); ap.add_argument("--tag", required=True)
    ap.add_argument("--n-null", type=int, default=50)
    args = ap.parse_args()
    args.block = args.block or ROOT / "results" / "s3_geneformer" / "split" / f"genes_{args.tag}.csv"

    a = ad.read_h5ad(ROOT / "data" / "IBDverse_TI_atlas_300k_cells.h5ad", backed="r")
    fib = a[a.obs["label"] == "Fibroblasts"].to_memory()
    X = fib.X.tocsr() if sp.issparse(fib.X) else sp.csr_matrix(fib.X)
    obs = fib.obs
    healthy = obs[obs["condition"] == "Healthy"]; infl = obs[obs["condition"] == "CD_inflamed"]
    ref = donor_balanced(healthy, N_REF, 4)
    ctrl = donor_balanced(infl, N_CTRL, 1)
    auroc = donor_balanced(infl.drop(index=ctrl), N_AUROC, 3)

    infl_idx = np.where(obs.index.isin(infl.index))[0]
    det = np.asarray((X[infl_idx] > 0).mean(0)).ravel()
    ens = fib.var["gene_ids"].astype(str).to_numpy(); sym = fib.var_names.to_numpy()

    block = pd.read_csv(args.block)
    jb = block["atlas_position"].to_numpy() - 1
    assert (ens[jb] == block["ensembl_id"].to_numpy()).all(), "block positions do not match atlas order"
    test = det[jb] >= MIN_DET
    genes_j = jb[test]

    # shared null pool (genome-wide, independent of the block)
    de_path = next(p for p in [ROOT / "results" / "de" / "de_summary.csv", ROOT / "data" / "de" / "de_summary.csv"] if p.exists())
    de = pd.read_csv(de_path, index_col=0)
    de["exclude_reason"] = de["exclude_reason"].fillna("")
    ok = set(de.index[(de["exclude_reason"] == "") & (de["de_padj_fibro"] > 0.5)])
    pool = np.array([j for j in range(len(sym)) if det[j] >= MIN_DET and sym[j] in ok])
    null_j = np.sort(RNG.choice(pool, size=args.n_null, replace=False))

    pos = {c: i for i, c in enumerate(obs.index)}
    C = X[[pos[c] for c in ctrl]]
    blocks, meta = [], []
    def add(m, cells, role, pert, gene_id=""):
        blocks.append(m)
        meta.extend({"source_cell": c, "donor": obs.at[c, "individual_id"], "role": role,
                     "perturbation": pert, "ensembl_id": gene_id} for c in cells)
    add(X[[pos[c] for c in ref]], ref, "reference", "reference")
    add(X[[pos[c] for c in auroc]], auroc, "auroc", "auroc")
    add(C, ctrl, "control", "control")
    add(C, ctrl, "duplicate", "duplicate")
    for j in null_j:
        add(zero_col(C, j), ctrl, "null", f"null_{sym[j]}", ens[j])
    for j in genes_j:
        add(zero_col(C, j), ctrl, "knockout", sym[j], ens[j])

    M = sp.vstack(blocks).tocsr().astype(np.float32)
    meta = pd.DataFrame(meta); meta["row_index"] = np.arange(len(meta))
    meta["cell_id"] = meta["source_cell"] + "__" + meta["perturbation"] + "__" + meta["row_index"].astype(str)
    new_obs = obs.loc[meta["source_cell"]].reset_index(drop=True)
    for c in ["row_index", "role", "perturbation"]: new_obs[c] = meta[c].values
    new_obs.index = meta["cell_id"].values
    scr = ad.AnnData(X=M, obs=new_obs, var=fib.var.copy())
    scr.write_h5ad(OUT / f"screen_{args.tag}.h5ad", compression="gzip")
    meta[["row_index", "cell_id", "donor", "role", "perturbation", "ensembl_id"]].to_csv(OUT / f"screen_manifest_{args.tag}.csv", index=False)
    unt = block[~test].assign(detection=det[jb[~test]], tested=0)
    unt.to_csv(OUT / f"untested_{args.tag}.csv", index=False)

    # checks
    j0 = genes_j[0]
    kb = (new_obs["perturbation"] == sym[j0]).to_numpy()
    assert M[kb][:, j0].sum() == 0 and C[:, j0].sum() > 0, "knockout did not zero the gene"
    cost = 0.3 + scr.n_obs * 9e-6
    print(f"block {len(block)} genes: testable {test.sum()}, untested {(~test).sum()}")
    print(f"nulls {len(null_j)} (shared, genome-wide); cells {scr.n_obs:,}; est. cost {cost:.2f} credits")
    print(f"written {OUT / f'screen_{args.tag}.h5ad'}")

"""Stage `s4_signalling` (PLAN §4 S4). Owner: Seoyeon. Method notes: src/s4_signalling/README.md.

Question: which ligand-receptor signals between cell types change in inflamed Crohn's tissue
compared with healthy tissue? Each gene gets the evidence of its best (most significant) signal.

Reads   data/IBDverse_TI_atlas_300k_cells.h5ad          (raw counts, obs: donor, condition, label, cohort)
        external/s4_signalling/lr_pairs.csv             (3,779 ligand-receptor pairs; see SOURCE.md)
Writes  results/s4_signalling/s4_signalling.csv          main file (common.write_result contract)
        results/s4_signalling/pair_tests_sig.csv         every test with BH < SEED_FDR
        results/s4_signalling/README.md                  run summary (date, settings, counts)
        data/cache/s4_donor_label.npz                    per donor x label means (git-ignored cache)
        data/cache/s4_pair_tests[_<cohort>].csv.gz       every test (git-ignored, large)

Steps
  1. Per donor x cell type (pseudobulk): sum the raw counts of every gene in the pair list and the
     total counts of all genes; expression = log1p(CP10k of the sums). Also the number of cells and
     the number of cells where each gene is detected. Pseudobulk, not the mean of per-cell log values:
     inflamed cells capture more RNA (median 1.12x, fibroblasts 1.45x), which inflates per-cell means
     of almost every gene (first run: 90% of significant changes were "up").
  2. Cell-type pairs: sender = any of 57 labels -> receiver = a focus label, and the reverse.
  3. Expression filter: ligand detected in >= MIN_DETECT of sender cells and receptor in
     >= MIN_DETECT of receiver cells, in Healthy or in CD_inflamed. Complexes: every subunit.
     Ambient rule: the 66 genes flagged `ambient` in results/de/de_summary.csv are >= 20x higher in
     another lineage than in the focus cells, so their signal INSIDE a focus label is contamination.
     A complex containing one of them cannot pass the filter in a focus label; in every other label
     (where these genes are really expressed) it is tested as usual.
  4. Donors: >= MIN_CELLS cells of both the sender and receiver type; >= MIN_DONORS per arm.
  5. Signal per donor = sqrt(ligand x receptor) on the pseudobulk log-CP10k scale; a complex takes
     its lowest subunit.
  6. CD_inflamed vs Healthy donors: Mann-Whitney U (Wilcoxon rank-sum), then BH over all tests.
  7. Per gene: best test (lowest p). score = -log10 p, direction = sign of the mean change,
     context = pair | sender -> receiver | role. Seeds: top N_SEEDS genes among tests with BH < SEED_FDR.

Run from the repo root:
    .venv/bin/python -m src.s4_signalling.run                       # all donors -> main file
    .venv/bin/python -m src.s4_signalling.run --cohort Discovery    # PLAN §9 cohort check (side file)
    .venv/bin/python -m src.s4_signalling.run --rebuild-cache       # recompute donor means
"""
from __future__ import annotations

import argparse
import datetime as dt
import time

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import false_discovery_control, mannwhitneyu

from src import common

STAGE = "s4_signalling"

# Settings (README "Open decision" / "Expression filter"; agree with Dae before changing)
MIN_CELLS = 5        # cells per donor x cell type for the donor to count
MIN_DONORS = 10      # donors per arm (PLAN §4 S4)
MIN_DETECT = 0.05    # detection fraction for the expression filter (same 5% as universe U)
SEED_FDR = 0.10      # PLAN §4 S4: seeds come from pairs with BH < 0.1
N_SEEDS = 100        # PLAN §4 S4: top 100

ARMS = ("Healthy", "CD_inflamed")
FOCUS = (
    "Fibroblasts", "Macrophages CD163-lo", "Macrophages CD163-hi", "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+", "Monocytes S100A8/9+", "Monocytes SOD2+",
)
CHUNK = 20_000
CACHE = common.DATA / "cache" / "s4_donor_label.npz"
CACHE_VERSION = 2   # 2 = pseudobulk raw sums + totals


# ------------------------------------------------------------------ 1. donor x label aggregates
def load_pairs() -> pd.DataFrame:
    f = common.external_dir(STAGE) / "lr_pairs.csv"
    return pd.read_csv(f, usecols=["ligand", "receptor"]).drop_duplicates()


def pair_genes(pairs: pd.DataFrame) -> list[str]:
    return sorted(set("_".join(pd.concat([pairs.ligand, pairs.receptor])).split("_")))


def aggregate(genes: list[str], rebuild: bool = False) -> dict:
    """Per donor x label: n cells, raw count sums, total counts, n cells detected, for `genes`."""
    if CACHE.exists() and not rebuild:
        z = np.load(CACHE, allow_pickle=True)
        if list(z["genes"]) == genes and int(z.get("version", 0)) == CACHE_VERSION:
            print(f"using cache {CACHE.relative_to(common.ROOT)}")
            return {k: z[k] for k in z.files}

    import anndata as ad

    t0 = time.time()
    a = ad.read_h5ad(common.ATLAS, backed="r")
    obs = a.obs[["individual_id", "label", "condition", "cohort"]].astype(str).reset_index(drop=True)
    a.file.close()

    var = common.atlas_genes()
    col_of = {v: i for i, v in enumerate(var["var_name"])}     # plain symbols map to the first copy
    present = [g for g in genes if g in col_of]
    colmap = np.full(len(var), -1, dtype=np.int64)
    colmap[[col_of[g] for g in present]] = np.arange(len(present))

    key = obs.individual_id + "|" + obs.label
    codes, groups = pd.factorize(key)
    n_grp, n_gene = len(groups), len(present)
    sums = np.zeros((n_grp, n_gene))      # raw counts summed per donor x label
    dets = np.zeros((n_grp, n_gene))
    totals = np.zeros(n_grp)              # all genes' counts per donor x label
    ncell = np.bincount(codes, minlength=n_grp)

    with h5py.File(common.ATLAS, "r") as f:
        X = f["X"]
        indptr = X["indptr"][:]
        n = len(indptr) - 1
        for start in range(0, n, CHUNK):
            end = min(start + CHUNK, n)
            lo, hi = indptr[start], indptr[end]
            data = X["data"][lo:hi].astype(np.float64)
            ind = X["indices"][lo:hi]
            rows = np.repeat(np.arange(end - start), np.diff(indptr[start:end + 1]))
            total = np.bincount(rows, weights=data, minlength=end - start)
            keep = colmap[ind] >= 0
            r, c, v = rows[keep], colmap[ind[keep]], data[keep]
            g = codes[start:end][r]
            totals += np.bincount(codes[start:end], weights=total, minlength=n_grp)
            sums += sp.coo_matrix((v, (g, c)), shape=(n_grp, n_gene)).toarray()
            dets += sp.coo_matrix((np.ones_like(v), (g, c)), shape=(n_grp, n_gene)).toarray()
            print(f"  cells {end:,}/{n:,}  ({time.time() - t0:.0f}s)", end="\r")
    print()

    meta = obs.groupby(codes).first()
    out = dict(version=CACHE_VERSION, totals=totals,
               genes=np.array(genes, dtype=object), present=np.array(present, dtype=object),
               groups=np.array(groups, dtype=object), sums=sums,
               dets=dets.astype(np.float32), ncell=ncell,
               donor=meta.individual_id.values.astype(object), label=meta.label.values.astype(object),
               condition=meta.condition.values.astype(object), cohort=meta.cohort.values.astype(object))
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CACHE, **out)
    print(f"aggregated {n:,} cells into {n_grp:,} donor x label groups, {n_gene:,} genes "
          f"({time.time() - t0:.0f}s); cached")
    return out


# ------------------------------------------------------------------ 2-6. tests
def _subunit_index(strings: np.ndarray, gidx: dict[str, int]) -> np.ndarray:
    """(n_strings x 5) gene-column indices of each complex's subunits; -1 = padding or not in atlas."""
    out = np.full((len(strings), 5), -1, dtype=np.int64)
    for i, s in enumerate(strings):
        for j, g in enumerate(s.split("_")[:5]):
            out[i, j] = gidx.get(g, -2)       # -2: subunit missing from the atlas -> pair unusable
    return out


def _complex_min(mat: np.ndarray, sub: np.ndarray) -> np.ndarray:
    """Lowest subunit per complex: mat (rows x genes) -> (rows x complexes). Missing subunit -> NaN."""
    padded = np.concatenate([mat, np.full((mat.shape[0], 1), np.inf)], axis=1)
    idx = np.where(sub == -1, mat.shape[1], sub)
    vals = padded[:, np.where(idx == -2, mat.shape[1], idx)]
    vals = vals.min(axis=2)
    vals[:, (sub == -2).any(axis=1)] = np.nan
    return vals


def ambient_genes() -> set[str]:
    """Symbols flagged `ambient` by the first-pass DE (contamination when measured in focus cells)."""
    de = pd.read_csv(common.DE_FIRST_PASS / "de_summary.csv", usecols=["gene", "exclude_reason"])
    return set(de.loc[de.exclude_reason.fillna("").str.contains("ambient"), "gene"])


def run_tests(agg: dict, pairs: pd.DataFrame, cohort: str | None) -> tuple[pd.DataFrame, dict]:
    present = list(agg["present"])
    gidx = {g: i for i, g in enumerate(present)}
    amb_idx = [gidx[g] for g in ambient_genes() if g in gidx]
    meta = pd.DataFrame({k: agg[k] for k in ("donor", "label", "condition", "cohort")})
    meta["ncell"] = agg["ncell"]
    use = meta.condition.isin(ARMS) & ((meta.cohort == cohort) if cohort else True)
    meta = meta[use]
    means = np.log1p(agg["sums"][meta.index] / agg["totals"][meta.index][:, None] * 1e4)  # pseudobulk
    dets = agg["dets"][meta.index]

    lig_s, lig_i = np.unique(pairs.ligand.values.astype(str), return_inverse=True)
    rec_s, rec_i = np.unique(pairs.receptor.values.astype(str), return_inverse=True)
    lig_sub, rec_sub = _subunit_index(lig_s, gidx), _subunit_index(rec_s, gidx)
    lig_amb, rec_amb = np.isin(lig_sub, amb_idx).any(axis=1), np.isin(rec_sub, amb_idx).any(axis=1)

    labels = sorted(meta.label.unique())
    per = {}
    for lab in labels:
        m = (meta.label == lab).values
        sub = meta[m]
        # detection fraction per arm over all cells of this label (any donor), best arm
        frac = np.vstack([dets[m][(sub.condition == a).values].sum(0) /
                          max(sub.ncell[(sub.condition == a).values].sum(), 1) for a in ARMS]).max(0)
        ok = (sub.ncell >= MIN_CELLS).values
        focus = lab in FOCUS
        per[lab] = dict(
            donors=sub.donor.values[ok], arm=sub.condition.values[ok],
            lig=_complex_min(means[m][ok], lig_sub), rec=_complex_min(means[m][ok], rec_sub),
            lig_pass=(np.nan_to_num(_complex_min(frac[None, :], lig_sub)[0]) >= MIN_DETECT) & ~(focus & lig_amb),
            rec_pass=(np.nan_to_num(_complex_min(frac[None, :], rec_sub)[0]) >= MIN_DETECT) & ~(focus & rec_amb),
        )

    cell_pairs = sorted({(s, r) for s in labels for r in FOCUS if r in per} |
                        {(s, r) for s in FOCUS if s in per for r in labels})
    stats = dict(cell_pairs=len(cell_pairs), skipped_donors=0, tested_cell_pairs=0)
    out = []
    for s, r in cell_pairs:
        S, R = per[s], per[r]
        common_d, si, ri = np.intersect1d(S["donors"], R["donors"], return_indices=True)
        arm = S["arm"][si]
        inf, hea = arm == "CD_inflamed", arm == "Healthy"
        if inf.sum() < MIN_DONORS or hea.sum() < MIN_DONORS:
            stats["skipped_donors"] += 1
            continue
        P = np.where(S["lig_pass"][lig_i] & R["rec_pass"][rec_i])[0]
        if len(P) == 0:
            continue
        stats["tested_cell_pairs"] += 1
        sig = np.sqrt(S["lig"][si][:, lig_i[P]] * R["rec"][ri][:, rec_i[P]])
        a, b = sig[inf], sig[hea]
        with np.errstate(all="ignore"):
            p = mannwhitneyu(a, b, axis=0, method="asymptotic").pvalue
        p = np.where(np.isnan(p), 1.0, p)
        out.append(pd.DataFrame({
            "ligand": lig_s[lig_i[P]], "receptor": rec_s[rec_i[P]], "sender": s, "receiver": r,
            "n_inflamed": int(inf.sum()), "n_healthy": int(hea.sum()),
            "mean_inflamed": a.mean(0), "mean_healthy": b.mean(0),
            "diff": a.mean(0) - b.mean(0), "p": p,
        }))
    tests = pd.concat(out, ignore_index=True)
    tests["padj"] = false_discovery_control(tests.p.values, method="bh")
    stats["tests"] = len(tests)
    return tests, stats


# ------------------------------------------------------------------ 7. gene scores
def gene_scores(tests: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for role, col in (("ligand", "ligand"), ("receptor", "receptor")):
        t = tests.assign(gene=tests[col].str.split("_"), role=role).explode("gene")
        rows.append(t)
    t = pd.concat(rows, ignore_index=True)
    t["absdiff"] = t["diff"].abs()
    best = t.sort_values(["p", "absdiff"], ascending=[True, False]).drop_duplicates("gene")
    best = best.assign(
        score=-np.log10(best.p.clip(lower=1e-300)),
        direction=np.select([best["diff"] > 0, best["diff"] < 0], ["up", "down"], "none"),
        context=best.ligand + "->" + best.receptor + " | " + best.sender + " -> " + best.receiver
        + " | " + best.role,
    )
    sig_genes = set(t.loc[t.padj < SEED_FDR, "gene"])
    cand = best[best.gene.isin(sig_genes)].nlargest(N_SEEDS, "score").gene
    best["seed"] = best.gene.isin(set(cand)).astype(int)
    best["ensembl_id"] = common.symbol_to_ensembl(best.gene).values
    best = best.rename(columns={"gene": "symbol"})
    missing = best.ensembl_id.isna().sum()
    if missing:
        print(f"note: {missing} genes without an atlas Ensembl ID dropped")
    best = best.dropna(subset=["ensembl_id"]).drop_duplicates("ensembl_id")
    return best[["ensembl_id", "symbol", "score", "direction", "context", "seed",
                 "p", "padj", "diff", "n_inflamed", "n_healthy"]].sort_values("score", ascending=False)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cohort", choices=["Discovery", "Replication"], help="PLAN §9 cohort check")
    ap.add_argument("--rebuild-cache", action="store_true")
    args = ap.parse_args()
    t0 = time.time()

    pairs = load_pairs()
    agg = aggregate(pair_genes(pairs), rebuild=args.rebuild_cache)
    tests, stats = run_tests(agg, pairs, args.cohort)
    genes = gene_scores(tests)

    tag = f"_{args.cohort}" if args.cohort else ""
    cache_tests = common.DATA / "cache" / f"s4_pair_tests{tag}.csv.gz"
    tests.to_csv(cache_tests, index=False)
    rd = common.results_dir(STAGE)
    if args.cohort:
        path = rd / f"s4_signalling{tag}.csv"
        genes.to_csv(path, index=False)
        print(f"[{STAGE}] wrote {path.relative_to(common.ROOT)} (cohort check, not the main file)")
    else:
        common.write_result(genes, STAGE)
        sig = tests[tests.padj < SEED_FDR].sort_values("p")
        sig.to_csv(rd / "pair_tests_sig.csv", index=False)
        top = genes.head(15)[["symbol", "score", "direction", "context"]]
        (rd / "README.md").write_text(
            f"# results/s4_signalling\n\nWritten by `python -m src.s4_signalling.run` on "
            f"{dt.datetime.now():%Y-%m-%d %H:%M} ({time.time() - t0:.0f}s).\n\n"
            f"Settings: MIN_CELLS={MIN_CELLS}, MIN_DONORS={MIN_DONORS}, MIN_DETECT={MIN_DETECT}, "
            f"SEED_FDR={SEED_FDR}, N_SEEDS={N_SEEDS}; arms {ARMS}; all cohorts.\n\n"
            f"- Pair list: {len(pairs):,} pairs, {len(agg['present']):,} genes found in the atlas\n"
            f"- Cell-type pairs: {stats['cell_pairs']:,}; skipped for < {MIN_DONORS} donors per arm: "
            f"{stats['skipped_donors']:,}; tested: {stats['tested_cell_pairs']:,}\n"
            f"- Tests (pair x sender x receiver after the expression filter): {stats['tests']:,}; "
            f"BH < {SEED_FDR}: {len(sig):,}\n"
            f"- Genes scored: {len(genes):,}; seeds: {int(genes.seed.sum())}\n\n"
            f"Files: `s4_signalling.csv` (main file), `pair_tests_sig.csv` (tests with BH < {SEED_FDR}), "
            f"`donor_cell_counts.csv`, `key_gene_detection.csv`. All tests: "
            f"`data/cache/s4_pair_tests.csv.gz` (git-ignored).\n\n"
            f"Top 15 genes:\n\n```\n{top.to_string(index=False)}\n```\n"
        )
    print(f"tests {stats['tests']:,}  BH<{SEED_FDR}: {(tests.padj < SEED_FDR).sum():,}  "
          f"genes {len(genes):,}  seeds {int(genes.seed.sum())}  ({time.time() - t0:.0f}s)")
    print(genes.head(20)[["symbol", "score", "direction", "seed", "context"]].to_string(index=False))


if __name__ == "__main__":
    main()

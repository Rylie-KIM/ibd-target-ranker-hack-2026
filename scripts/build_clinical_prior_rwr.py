"""Build a transparent 40-target clinical-prior + S5 RWR hybrid submission."""
import pandas as pd

from src import common


def main() -> None:
    rwr_path = common.results_dir("network") / "evidence_rwr_s5" / "no_gf" / "evidence_rwr.csv"
    rwr = pd.read_csv(rwr_path, dtype={"ensembl_id": str})
    symbol_to_id = rwr.drop_duplicates("symbol").set_index("symbol").ensembl_id
    labels = pd.read_csv(common.LABELS / "ibd_target_labels.csv")
    labels = labels[labels.label_positive].copy()
    labels["ensembl_id"] = labels.symbol.map(symbol_to_id)
    excluded = common.read_result("filters")
    removed = set(excluded.loc[excluded.action == "remove", "ensembl_id"])
    labels = labels[labels.ensembl_id.notna() & ~labels.ensembl_id.isin(removed)]

    table = common.read_result("ranking")
    clinical = (labels[["ensembl_id", "symbol", "clin_score"]]
                .merge(table[["ensembl_id", "n_support", "rrf"]], on="ensembl_id", how="left")
                .fillna({"n_support": 0, "rrf": 0})
                .sort_values(["clin_score", "n_support", "rrf"], ascending=False).head(40))

    rwr = rwr[rwr.in_rwr_graph == 1].sort_values(["rwr_z_restart_03", "ensembl_id"], ascending=[False, True])
    genes = clinical.symbol.tolist() + [g for g in rwr.symbol if g not in set(clinical.symbol)]
    common.write_submission(genes[:100], 6)


if __name__ == "__main__":
    main()

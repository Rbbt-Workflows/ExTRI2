"""Evaluate the KnockTF predictions and write output/results/.

Experiments: KnockTF experiments with logFC <= -1 of the perturbed TF whose TF is a dbTF in the ExTRI2 TF table
(data/postprocessing/tables/all_TFs.tsv, 'updated TF type' == dbTF, by human symbol) -> experiments.tsv (292).
Per regulome (regulome_performance.tsv): Missing (TF not scored, or p > 0.1), Mismatches (p <= 0.1, score > 0),
Matches (p <= 0.1, score < 0), Accuracy % = 100 x Matches / (Matches + Mismatches), Average rank over the experiments
where the TF was scored (n_ranked; lower is better), rounded half up as in the rbbt code; the unrounded mean is kept.
Paired comparisons (regulome_comparisons.tsv), each regulome against CollecTRI2 and against ExTRI2 (17 in all):
- exact two-sided McNemar test: binomial test on the experiments that are a Match for only one of the two regulomes
  (b_ref_only, c_db_only);
- two-sided Wilcoxon signed-rank test (scipy defaults) on the differences in Rank (database - reference) over the
  experiments ranked by both (n_rank_pairs); mean_rank_diff > 0 means the reference ranks the TF better;
- Holm correction over the 17 P-values of each test.
Usage: python evaluate.py [--repo-root DIR] [--out-dir DIR]   (after run_ulm.py)
"""
import pandas as pd
from scipy.stats import binomtest, wilcoxon

import benchlib as bl

INPUTS = ["all_tfs"]


def experiments(pred, dbtfs):
    """Index of the evaluated experiments; the same for every regulome."""
    sel = pred["CollecTRI2"].index[pred["CollecTRI2"]["TF"].isin(dbtfs)]
    for p in pred.values():
        assert list(p.index[p["TF"].isin(dbtfs)]) == list(sel)
    return sel


def performance(pred, dbtfs, sel):
    rows = []
    for name in bl.REGULOMES:
        r = bl.evaluate(pred[name], dbtfs)
        assert r["Missing"] + r["Mismatches"] + r["Matches"] == len(sel), name
        rows.append({"Regulome": name, **r})
    return pd.DataFrame(rows).set_index("Regulome")


def compare(a, b):
    """Paired statistics of regulome a (database) against regulome b (reference) on the same experiments."""
    ma, mb = bl.outcome(a) == "Match", bl.outcome(b) == "Match"
    nb, nc = int((mb & ~ma).sum()), int((ma & ~mb).sum())
    both = a["Rank"].notna() & b["Rank"].notna()
    d = a.loc[both, "Rank"].astype(float) - b.loc[both, "Rank"].astype(float)
    return {"matches_database": int(ma.sum()), "matches_reference": int(mb.sum()), "b_ref_only": nb, "c_db_only": nc,
            "mcnemar_p": binomtest(min(nb, nc), nb + nc, 0.5).pvalue if nb + nc else 1.0,
            "n_rank_pairs": int(both.sum()), "mean_rank_diff": float(d.mean()), "wilcoxon_p": float(wilcoxon(d).pvalue)}


def comparisons(pred, sel):
    rows = []
    for ref in bl.REFERENCES:
        for db in bl.REGULOMES:
            if db == ref or (ref == "ExTRI2" and db == "CollecTRI2"):
                continue
            rows.append({"database": db, "reference": ref, **compare(pred[db].loc[sel], pred[ref].loc[sel])})
    cmp = pd.DataFrame(rows)
    cmp["mcnemar_p_holm"] = bl.holm(cmp["mcnemar_p"].values)
    cmp["wilcoxon_p_holm"] = bl.holm(cmp["wilcoxon_p"].values)
    return cmp


def main(paths):
    bl.check_inputs(paths, *INPUTS)
    paths.results.mkdir(parents=True, exist_ok=True)
    dbtfs = bl.dbtf_set(paths)
    pred = {name: pd.read_csv(paths.prediction_file(name), sep="\t", index_col=0) for name in bl.REGULOMES}
    sel = experiments(pred, dbtfs)
    pred["CollecTRI2"].loc[sel, "TF"].to_csv(paths.results / "experiments.tsv", sep="\t")
    tab = performance(pred, dbtfs, sel)
    tab.to_csv(paths.results / "regulome_performance.tsv", sep="\t")
    cmp = comparisons(pred, sel)
    cmp.to_csv(paths.results / "regulome_comparisons.tsv", sep="\t", index=False)

    pd.set_option("display.width", 250)
    print(f"Experiments: {len(sel)}\n")
    print(tab[["Missing", "Mismatches", "Matches", "Accuracy %", "Average rank", "n_ranked"]].to_string(), "\n")
    print(cmp[["database", "reference", "matches_database", "matches_reference", "b_ref_only", "c_db_only",
               "mcnemar_p_holm", "n_rank_pairs", "mean_rank_diff", "wilcoxon_p_holm"]]
          .to_string(float_format=lambda x: f"{x:.2g}"))


if __name__ == "__main__":
    main(bl.parse_args(__doc__.splitlines()[0]))

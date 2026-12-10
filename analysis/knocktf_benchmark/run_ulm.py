"""Score each regulome on KnockTF with decoupler-py 1.8.0 ULM and write output/predictions/<name>.tsv.

ULM (dc.run_ulm, min_n=5) runs on the full logFC matrix (all 907 experiments; the gene universe is every gene with a
non-zero value in some experiment). For each experiment with logFC <= -1 of the perturbed TF (389), the prediction
file holds that TF's score (Value), its rank among all TFs scored in the experiment (Rank) and its p-value; all three
are empty when the TF is not scored (not in the regulome, or fewer than 5 targets in the matrix).
Usage: python run_ulm.py [--data-dir DIR] [--out-dir DIR]   (after build_regulomes.py)
"""
import decoupler as dc
import pandas as pd

import benchlib as bl

INPUTS = ["knocktf_meta", "knocktf_expr"]


def main(paths):
    bl.check_inputs(paths, *INPUTS)
    paths.predictions.mkdir(parents=True, exist_ok=True)
    gt = bl.ground_truth(bl.load_meta(paths))
    mat = bl.load_matrix(paths)
    print(f"decoupler {dc.__version__}; KnockTF matrix {mat.shape[0]} experiments x {mat.shape[1]:,} genes; "
          f"{len(gt)} experiments with logFC <= -1", flush=True)
    for name in bl.REGULOMES:
        net = pd.read_csv(paths.regulome_file(name), sep="\t", dtype={"source": str, "target": str})
        est, pv = dc.run_ulm(mat.copy(), net, min_n=5)          # a fresh copy of the matrix for each regulome
        pred = bl.predictions(est, pv, gt)
        pred.to_csv(paths.prediction_file(name), sep="\t")
        print(f"{name}: {len(net):,} TRIs; {est.shape[1]:,} TFs scored; "
              f"perturbed TF scored in {pred['Value'].notna().sum()} of {len(pred)} experiments", flush=True)


if __name__ == "__main__":
    main(bl.parse_args(__doc__.splitlines()[0]))

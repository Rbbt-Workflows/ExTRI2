"""KnockTF benchmark of TF regulomes: configuration and shared functions.

Python port of the KnockTF benchmark of the rbbt SaezLab workflow (github.com/Rbbt-Workflows/SaezLab,
lib/SaezLab/tasks/decoupler/):
- count_signs + regulome (regulome.rb) turn a CollecTRI2-style pairs table into a regulome with weights +1/-1;
- predictions + outcome follow decoupler_predictions_knocktf + evaluate_knocktf (knocktf.rb).

All file locations are set in the configuration block below. The defaults assume that this folder sits at
<repo>/analysis/knocktf_benchmark/ of the ExTRI2 repository. Each folder can be overridden by an environment variable
or by the command-line options that every script of the package accepts (see parse_args).
"""
import argparse
import gzip
import itertools
import os
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np
import pandas as pd

# ---------------------------------------------------------------- configuration
PACKAGE_DIR = Path(os.path.abspath(__file__)).parent
INPUTS_DIR = PACKAGE_DIR / "inputs"                       # saved third-party inputs, see inputs/PROVENANCE.md
DEFAULT_REPO_ROOT = PACKAGE_DIR.parent.parent             # <repo>/analysis/knocktf_benchmark -> <repo>
DEFAULT_DATA_DIR = PACKAGE_DIR / "data"                   # KnockTF files written by download_inputs.py
DEFAULT_OUT_DIR = PACKAGE_DIR / "output"                  # regulomes/, predictions/, results/
ENV = {"repo_root": "KNOCKTF_REPO_ROOT", "data_dir": "KNOCKTF_DATA_DIR", "out_dir": "KNOCKTF_OUT_DIR"}

# Regulomes in the order of the output tables (benchmark row name; file stem = name with spaces as underscores)
REGULOMES = ["DoRothEA_ABC", "CollecTRI2", "ExTRI2", "NTNU curated", "DoRothEA_A", "CollecTRI", "Curated", "ExTRI1",
             "TRRUST", "GEREDB"]
# Paired comparisons: every regulome against each reference (ExTRI2 is not compared again with CollecTRI2)
REFERENCES = ["CollecTRI2", "ExTRI2"]


class Paths:
    """All input and output locations. Precedence: explicit argument > environment variable > default."""

    def __init__(self, repo_root=None, data_dir=None, out_dir=None, collectri=None, dorothea=None):
        def pick(value, key, default):
            return Path(value or os.environ.get(ENV[key]) or default)

        self.repo_root = pick(repo_root, "repo_root", DEFAULT_REPO_ROOT)
        self.data_dir = pick(data_dir, "data_dir", DEFAULT_DATA_DIR)
        self.out_dir = pick(out_dir, "out_dir", DEFAULT_OUT_DIR)
        # ExTRI2 repository files
        self.collectri2 = self.repo_root / "data" / "paper_tables" / "CollecTRI2.tsv.gz"
        self.extri1 = self.repo_root / "data" / "external" / "extri1.xlsx"
        self.all_tfs = self.repo_root / "data" / "postprocessing" / "tables" / "all_TFs.tsv"
        # Saved third-party inputs
        self.collectri = Path(collectri) if collectri else INPUTS_DIR / "collectri_human_split_complexes_false.tsv"
        self.dorothea = Path(dorothea) if dorothea else INPUTS_DIR / "dorothea_hs_1.23.0.rda"
        self.ntnu_invalid = INPUTS_DIR / "NTNU_invalid"
        self.gene_renames = INPUTS_DIR / "update_gene_names_v2.tsv"
        # KnockTF (Zenodo 7035528)
        self.knocktf_meta = self.data_dir / "knockTF_meta.csv"
        self.knocktf_expr = self.data_dir / "knockTF_expr.csv"
        # Outputs
        self.regulomes = self.out_dir / "regulomes"
        self.predictions = self.out_dir / "predictions"
        self.results = self.out_dir / "results"

    def regulome_file(self, name):
        return self.regulomes / f"{file_stem(name)}.tsv"

    def prediction_file(self, name):
        return self.predictions / f"{file_stem(name)}.tsv"


def file_stem(name):
    return name.replace(" ", "_")


INPUT_HINTS = {"collectri2": "download CollecTRI2.tsv.gz from the CollecTRI2 Zenodo record into <repo>/data/paper_tables/",
               "extri1": "file of the ExTRI2 repository", "all_tfs": "file of the ExTRI2 repository",
               "knocktf_meta": "run python download_inputs.py", "knocktf_expr": "run python download_inputs.py"}


def check_inputs(paths, *names):
    """Stop with a clear message when an input file (a Paths attribute) is missing."""
    missing = [f"{getattr(paths, n)}  ({INPUT_HINTS.get(n, 'see inputs/PROVENANCE.md')})"
               for n in names if not getattr(paths, n).exists()]
    if missing:
        raise SystemExit("Missing input files:\n  " + "\n  ".join(missing))


def parse_args(description=None, argv=None):
    """Command-line options shared by all scripts; returns a Paths object."""
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--repo-root", help=f"ExTRI2 repository root (env {ENV['repo_root']}; default {DEFAULT_REPO_ROOT})")
    p.add_argument("--data-dir", help=f"folder with the KnockTF files (env {ENV['data_dir']}; default {DEFAULT_DATA_DIR})")
    p.add_argument("--out-dir", help=f"output folder (env {ENV['out_dir']}; default {DEFAULT_OUT_DIR})")
    p.add_argument("--collectri", help="published CollecTRI TSV (default: the saved copy in inputs/)")
    p.add_argument("--dorothea", help="dorothea_hs .rda file (default: the saved copy in inputs/)")
    a = p.parse_args(argv)
    return Paths(a.repo_root, a.data_dir, a.out_dir, a.collectri, a.dorothea)


# ---------------------------------------------------------------- pairs table and count_signs
POS = {"activate", "up", "activation", "positive", "go:2000144", "+", "stimulate"}
NEG = {"deactivate", "repress", "repression", "down", "negative", "go:0033234", "-", "inhibit"}
BOTH = {"+_-", "-_+"}
UNK = {"unknown", "", "not_applicable", "?", "undefined"}


def map_sign(s):
    """Source sign vocabulary (case-insensitive) -> '+', '-', '+_-' or '~' (unknown)."""
    s = s.lower()
    if s in POS: return "+"
    if s in NEG: return "-"
    if s in BOTH: return "+_-"
    if s in UNK: return "~"
    raise ValueError(f"Unknown sign: '{s}'")


def read_pairs(path):
    """rbbt :double TSV (CollecTRI2.tsv.gz): first line is a comment, second the header; key TF:TG in column 1."""
    with gzip.open(path, "rt") as f:
        f.readline()
        header = f.readline().rstrip("\n").lstrip("#").split("\t")
        rows = [l.rstrip("\n").split("\t") for l in f]
    return header, rows


def source_fields(header):
    """Per source: column index of 'present', 'PMID' and 'Sign'.
    Any column named regulation, sign, effect or activation/repression is the Sign column; when a source has two
    (SIGNOR: Effect, Sign), the later one is used."""
    flds = defaultdict(dict)
    for i, h in enumerate(header):
        if not h.startswith("["):
            continue
        db, field = h[1:h.index("]")], h[h.index("]") + 2:]
        if field.lower() in ("regulation", "sign", "effect", "activation/repression"):
            field = "Sign"
        flds[db][field] = i
    return flds


def split_list(v):
    return v.split("|") if v != "" else []


_no_pmid = itertools.count()


def db_entries(signs, pmids):
    """Evidence of one source for one pair -> list of (sign, [PMIDs]).
    One entry per element of the sign list (PMIDs beyond it are dropped); an entry without PMID gets a unique
    placeholder, so it counts as one publication of its own."""
    if not pmids and not signs:
        pmids, signs = [""], ["unknown"]
    if not pmids:
        pmids = [""] * len(signs)
    if not signs:
        signs = ["unknown"] * len(pmids)
    out = []
    for i, s in enumerate(signs):
        e = pmids[i] if i < len(pmids) else ""
        if e == "":
            e = f"no-pmid-{next(_no_pmid)}"
        out.append((map_sign(s), list(dict.fromkeys(e.split(";")))))
    return out


def count_signs(header, rows, databases=None):
    """{pair 'TF:TG': {sign: set of PMIDs}} pooled over the selected sources (all when databases is None).
    Only pairs where at least one selected source is present are kept."""
    flds = source_fields(header)
    dbs = [d for d in flds if (not databases or d in databases)]
    ev = {}
    for r in rows:
        e = None
        for db in dbs:
            f = flds[db]
            if "present" not in f or r[f["present"]] == "":
                continue
            if e is None:
                e = defaultdict(set)
            signs = split_list(r[f["Sign"]]) if "Sign" in f else []
            pmids = split_list(r[f["PMID"]]) if "PMID" in f else []
            for s, es in db_entries(signs, pmids):
                e[s].update(es)
        if e is not None:
            ev[r[0]] = e
    return ev


def regulome(ev):
    """Sign rule of regulome.rb with the benchmark settings -> DataFrame (source, target, weight).
    Weight -1 when the pair has negative evidence and at least as many negative as positive PMIDs, else +1
    (unsigned pairs are +1). Auto-regulatory pairs (source == target) are removed."""
    out = []
    for p, e in ev.items():
        s, t = p.split(":")[:2]
        if s == t:
            continue
        pos, neg = len(e["+"]), len(e["-"])
        negative = neg > 0 and neg / (pos + neg) >= 0.5
        out.append((s, t, -1 if negative else 1))
    return pd.DataFrame(out, columns=["source", "target", "weight"])


# ---------------------------------------------------------------- KnockTF data
def load_meta(paths):
    return pd.read_csv(paths.knocktf_meta, index_col=0)


def ground_truth(meta):
    """Experiments with logFC <= -1 of the perturbed TF -> Series experiment -> TF (PHB renamed PHB1)."""
    return meta.loc[meta["logFC"].astype(float) <= -1, "TF"].replace({"PHB": "PHB1"})


def load_matrix(paths):
    """logFC matrix, experiments x genes (all 907 experiments; missing values set to 0)."""
    return pd.read_csv(paths.knocktf_expr, index_col=0, float_precision="round_trip").fillna(0).astype(float)


def dbtf_set(paths):
    """TFs classified as dbTF in the ExTRI2 TF table (all_TFs.tsv, 'updated TF type' == dbTF), by human symbol."""
    a = pd.read_csv(paths.all_tfs, sep="\t", dtype=str).fillna("")
    return set(a.loc[a["updated TF type"] == "dbTF", "human_symbol"])


# ---------------------------------------------------------------- evaluation
def predictions(est, pv, gt):
    """Per experiment: perturbed TF, its ULM score (Value), Rank and p-value; empty when the TF has no score.
    Rank = 0-based position of the score among all scores of the experiment sorted ascending (first of tied scores),
    divided by the number of scored TFs; 0 is the most negative score, the best rank for a knockdown."""
    rows = []
    cols = set(est.columns)
    for ds, tf in gt.items():
        if ds in est.index and tf in cols:
            v = float(est.at[ds, tf])
            p = float(pv.at[ds, tf])
            allv = np.sort(est.loc[ds].values.astype(np.float64))
            if np.isnan(allv).any():           # no rank when a score is NaN, as in the rbbt code
                rows.append((ds, tf, None, None, p)); continue
            rank = np.searchsorted(allv, v, side="left") / len(allv)
            rows.append((ds, tf, v, rank, p))
        else:
            rows.append((ds, tf, None, None, None))
    return pd.DataFrame(rows, columns=["Dataset", "TF", "Value", "Rank", "pvalue"]).set_index("Dataset")


def outcome(pred):
    """Per experiment: 'Missing' (no score, or p > 0.1), 'Match' (score < 0), 'Mismatch' (score > 0) or 'None' (0)."""
    out = {}
    for ds, r in pred.iterrows():
        v, p = r["Value"], r["pvalue"]
        if v is None or pd.isna(v) or (p is not None and not pd.isna(p) and p > 0.1):
            out[ds] = "Missing"
        elif v > 0:
            out[ds] = "Mismatch"
        elif v < 0:
            out[ds] = "Match"
        else:
            out[ds] = "None"
    return pd.Series(out)


def half_up(x, nd):
    """Round half away from zero on the decimal representation (Ruby Float#round)."""
    return float(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-nd), ROUND_HALF_UP))


def evaluate(pred, dbtfs):
    """Counts, accuracy and average rank of one regulome over the experiments whose TF is a dbTF.
    Accuracy % = 100 x Matches / (Matches + Mismatches); Average rank = mean Rank of the experiments where the TF was
    scored, whatever its p-value (lower is better)."""
    sel = pred[pred["TF"].isin(dbtfs)]
    oc = outcome(sel)
    ranks = sel["Rank"].dropna().astype(float)
    m, mm, mi = (oc == "Match").sum(), (oc == "Mismatch").sum(), (oc == "Missing").sum()
    return {"n": len(sel), "Missing": int(mi), "Mismatches": int(mm), "Matches": int(m),
            "Accuracy %": half_up(100.0 * m / (m + mm), 2), "Average rank": half_up(ranks.mean(), 4),
            "n_ranked": len(ranks), "Average rank (unrounded)": ranks.mean()}


def holm(ps):
    """Holm-adjusted P-values."""
    m = len(ps); order = np.argsort(ps); adj = np.empty(m); run = 0.0
    for k, i in enumerate(order):
        run = max(run, (m - k) * ps[i]); adj[i] = min(1.0, run)
    return adj

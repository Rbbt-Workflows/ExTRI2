"""Build the 10 regulomes of the KnockTF benchmark and write output/regulomes/<name>.tsv (source, target, weight).

From the ExTRI2 pairs table data/paper_tables/CollecTRI2.tsv.gz (sign rule of benchlib.regulome, auto-regulatory
TRIs removed):
- CollecTRI2: all 12 sources;
- ExTRI2, NTNU curated, GEREDB, TRRUST, DoRothEA_A: the columns of that source only;
- Curated: the 11 sources other than ExTRI2.
From other inputs:
- ExTRI1: data/external/extri1.xlsx sentences minus inputs/NTNU_invalid, gene symbols updated with
  inputs/update_gene_names_v2.tsv, AP1/NFKB expanded to their members; all weights +1; auto-regulatory TRIs removed;
- CollecTRI: the published CollecTRI network (inputs/collectri_human_split_complexes_false.tsv) with its weights;
  auto-regulatory TRIs removed;
- DoRothEA_ABC: dorothea_hs (inputs/dorothea_hs_1.23.0.rda), confidence A-C, weight = mor; auto-regulatory TRIs kept.
Usage: python build_regulomes.py [--repo-root DIR] [--out-dir DIR] [--collectri FILE] [--dorothea FILE]
"""
import hashlib
from collections import defaultdict

import pandas as pd
import pyreadr

import benchlib as bl

# AP1 and NFKB members, as in the ExTRI workflow (lib/rbbt/tasks/ExTRI/database_coverage.rb)
AP1_SYN = ["FOS", "FOSB", "JUN", "JUNB", "JUND", "FOSL1", "FOSL2"]
NFKB_SYN = ["NFKB1", "NFKB2", "RELA", "RELB"]
# Single sources of CollecTRI2.tsv.gz: benchmark name -> source name in the file
SINGLE_SOURCES = {"ExTRI2": "ExTRI2", "NTNU curated": "NTNU Curated", "GEREDB": "GEREDB", "TRRUST": "TRRUST",
                  "DoRothEA_A": "DoRothEA_A"}
INPUTS = ["collectri2", "extri1", "ntnu_invalid", "gene_renames", "collectri", "dorothea"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def from_collectri2(paths):
    """CollecTRI2, the five single sources and Curated from the CollecTRI2 pairs table."""
    print(f"CollecTRI2 pairs table: {paths.collectri2} (md5 {md5(paths.collectri2)})")
    header, rows = bl.read_pairs(paths.collectri2)
    sources = sorted(bl.source_fields(header))
    print("Sources:", sources)
    defs = {"CollecTRI2": None, "Curated": [s for s in sources if s != "ExTRI2"]}
    defs.update({name: [db] for name, db in SINGLE_SOURCES.items()})
    return {name: bl.regulome(bl.count_signs(header, rows, dbs)) for name, dbs in defs.items()}


def extri1(paths):
    """ExTRI1: unsigned evidence of the ExTRI1 sentences (ExTRI#ExTRI_final: all sentences minus NTNU_invalid)."""
    x = pd.read_excel(paths.extri1, sheet_name="sentence_coverage", dtype=str)
    invalid = {l.strip() for l in open(paths.ntnu_invalid) if l.strip()}
    x = x[~x["PMID:Sentence ID:TF:TG"].isin(invalid)]
    # Old -> current gene symbol
    ren = {}
    for l in open(paths.gene_renames):
        if l.startswith("#"):
            continue
        a = l.rstrip("\n").split("\t")
        if len(a) >= 2 and a[1]:
            ren[a[0]] = a[1]
    # Pair -> PMIDs
    pairs = defaultdict(set)
    for k in x["PMID:Sentence ID:TF:TG"]:
        pmid, _, tf, tg = k.split(":")
        pairs[(ren.get(tf, tf), ren.get(tg, tg))].add(pmid)

    # AP1/NFKB pairs are kept and also added for each member, as ExTRI#pairs does
    def expand(g):
        return {"AP1": AP1_SYN + ["AP1"], "NFKB": NFKB_SYN + ["NFKB"]}.get(g, [g])

    ev = {}
    for (tf, tg), pm in pairs.items():
        for a in expand(tf):
            for b in expand(tg):
                ev.setdefault(f"{a}:{b}", defaultdict(set))["~"].update(pm)
    print(f"ExTRI1: {len(x):,} sentences after NTNU_invalid; {len(pairs):,} pairs; "
          f"{len(ev):,} after AP1/NFKB expansion")
    return bl.regulome(ev)


def collectri(paths):
    """CollecTRI: published network (source, target, weight, PMID) without auto-regulatory TRIs."""
    c = pd.read_csv(paths.collectri, sep="\t", dtype={"source": str, "target": str})
    return c.loc[c.source != c.target, ["source", "target", "weight"]]


def dorothea_abc(paths):
    """DoRothEA_ABC: dorothea_hs rows with confidence A, B or C; weight = mor (columns as in the rbbt dorothea task)."""
    df = pyreadr.read_r(str(paths.dorothea))["dorothea_hs"]
    df = df[df["confidence"].astype(str) <= "C"]
    return pd.DataFrame({"source": df["tf"].astype(str), "confidence": df["confidence"].astype(str),
                         "target": df["target"].astype(str), "weight": df["mor"].astype(float)})


def main(paths):
    bl.check_inputs(paths, *INPUTS)
    paths.regulomes.mkdir(parents=True, exist_ok=True)
    nets = from_collectri2(paths)
    nets["ExTRI1"] = extri1(paths)
    nets["CollecTRI"] = collectri(paths)
    nets["DoRothEA_ABC"] = dorothea_abc(paths)
    for name in bl.REGULOMES:
        net = nets[name]
        net.to_csv(paths.regulome_file(name), sep="\t", index=False)
        print(f"{name}: {len(net):,} TRIs (+1 {(net.weight == 1).sum():,}, -1 {(net.weight == -1).sum():,}), "
              f"{net.source.nunique():,} TFs, {(net.source == net.target).sum()} auto-regulatory", flush=True)


if __name__ == "__main__":
    main(bl.parse_args(__doc__.splitlines()[0]))

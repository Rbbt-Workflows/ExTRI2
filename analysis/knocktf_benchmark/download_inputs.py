"""Download the KnockTF files (Zenodo record 7035528) into the data folder.

Default: knockTF_meta.csv and knockTF_expr.csv (146 MB), checked against the MD5 sums published on Zenodo; files
already present with the right MD5 are not downloaded again.
Optional, into the same data folder (the saved copies in inputs/ stay the default inputs of build_regulomes.py; pass
the new file with --collectri / --dorothea to use it):
- --refetch-collectri: the published CollecTRI network from OmniPath, decoupler.get_collectri(organism='human',
  split_complexes=False). OmniPath may have changed since the saved copy was made (16 Nov 2026);
- --refetch-dorothea: data/dorothea_hs.rda of the Bioconductor dorothea 1.23.0 source package (35 MB download).
Usage: python download_inputs.py [--data-dir DIR] [--refetch-collectri] [--refetch-dorothea]
"""
import argparse
import hashlib
import io
import shutil
import tarfile
import urllib.request

import benchlib as bl

ZENODO_URL = "https://zenodo.org/records/7035528/files/{name}?download=1"     # DOI 10.5281/zenodo.7035528
KNOCKTF_MD5 = {"knockTF_meta.csv": "2b93506dd196c8eeed2a46aadc02ac74",
               "knockTF_expr.csv": "3fd4045f2e9f79a50b19ae312339b13c"}
DOROTHEA_URL = "https://bioconductor.org/packages/3.23/data/experiment/src/contrib/dorothea_1.23.0.tar.gz"
DOROTHEA_MEMBER = "dorothea/data/dorothea_hs.rda"
USER_AGENT = "ExTRI2-knocktf-benchmark"       # bioconductor.org refuses Python's default User-Agent (HTTP 403)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def open_url(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}))


def download(url, dest):
    """Stream url to dest (through a .part file)."""
    part = dest.with_name(dest.name + ".part")
    with open_url(url) as r, open(part, "wb") as f:
        shutil.copyfileobj(r, f, 1 << 20)
    part.replace(dest)


def knocktf(paths):
    for name, expected in KNOCKTF_MD5.items():
        dest = paths.data_dir / name
        if dest.exists() and md5(dest) == expected:
            print(f"{dest}: present, MD5 OK")
            continue
        print(f"Downloading {name} ...", flush=True)
        download(ZENODO_URL.format(name=name), dest)
        got = md5(dest)
        if got != expected:
            raise RuntimeError(f"{dest}: MD5 {got}, expected {expected}")
        print(f"{dest}: MD5 OK")


def refetch_collectri(paths):
    import decoupler as dc
    dest = paths.data_dir / "collectri_human_split_complexes_false.tsv"
    ct = dc.get_collectri(organism="human", split_complexes=False)
    ct.to_csv(dest, sep="\t", index=False)
    print(f"{dest}: {len(ct):,} rows (decoupler {dc.__version__}); MD5 {md5(dest)}, "
          f"saved copy {md5(bl.INPUTS_DIR / dest.name)}")


def refetch_dorothea(paths):
    dest = paths.data_dir / "dorothea_hs_1.23.0.rda"
    with open_url(DOROTHEA_URL) as r:
        tar = tarfile.open(fileobj=io.BytesIO(r.read()), mode="r:gz")
    with tar.extractfile(DOROTHEA_MEMBER) as src, open(dest, "wb") as f:
        shutil.copyfileobj(src, f)
    print(f"{dest}: MD5 {md5(dest)}, saved copy {md5(bl.INPUTS_DIR / dest.name)}")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--data-dir", help=f"download folder (env {bl.ENV['data_dir']}; default {bl.DEFAULT_DATA_DIR})")
    p.add_argument("--refetch-collectri", action="store_true", help="also download the published CollecTRI")
    p.add_argument("--refetch-dorothea", action="store_true", help="also download dorothea_hs from Bioconductor")
    a = p.parse_args(argv)
    paths = bl.Paths(data_dir=a.data_dir)
    paths.data_dir.mkdir(parents=True, exist_ok=True)
    knocktf(paths)
    if a.refetch_collectri:
        refetch_collectri(paths)
    if a.refetch_dorothea:
        refetch_dorothea(paths)


if __name__ == "__main__":
    main()

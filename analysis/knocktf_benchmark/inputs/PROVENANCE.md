# Provenance of the saved inputs

These four files are third-party inputs of `build_regulomes.py`, saved here so that the benchmark gives the results of Table 4 without depending on external services that change. Each section says what the file is, where it came from, when and how it was obtained, and its MD5 sum.

## collectri_human_split_complexes_false.tsv

The published CollecTRI network (Müller-Dott et al., *Nucleic Acids Research* 2023, [doi:10.1093/nar/gkad841](https://doi.org/10.1093/nar/gkad841)), used for the CollecTRI regulome.

- Source: OmniPath, via decoupler-py 1.8.0 with omnipath 1.0.12.
- Obtained on 16 Nov 2026 with:

  ```python
  import decoupler as dc
  dc.get_collectri(organism="human", split_complexes=False).to_csv(
      "collectri_human_split_complexes_false.tsv", sep="\t", index=False)
  ```

- Content: 43,159 TF–target rows (37,312 with weight +1, 5,847 with weight −1); columns `source`, `target`, `weight`, `PMID`. Complexes such as AP1 and NFKB are kept as single sources.
- MD5: `2582a2f9fa652450bca1882db4093f9b`.
- `python download_inputs.py --refetch-collectri` repeats the download into the data folder

## dorothea_hs_1.23.0.rda

The human DoRothEA regulons (Garcia-Alonso et al., *Genome Research* 2019, [doi:10.1101/gr.240663.118](https://doi.org/10.1101/gr.240663.118)), used for the DoRothEA_ABC regulome.

- Source: the file `dorothea/data/dorothea_hs.rda` of the Bioconductor source package dorothea 1.23.0 (Bioconductor 3.23; package published 4 Nov 2025): <https://bioconductor.org/packages/3.23/data/experiment/src/contrib/dorothea_1.23.0.tar.gz>.
- Obtained on 16 Nov 2026 by downloading that archive and extracting the file, renamed with the package version.
- Content: R data frame `dorothea_hs` with 454,504 rows; columns `tf`, `confidence` (A–E), `target`, `mor` (mode of regulation, ±1). The benchmark uses the 13,223 rows with confidence A, B or C.
- MD5: `a9a97e72cf884a52ade6b0dd05e81afb`.
- `python download_inputs.py --refetch-dorothea` repeats the download into the data folder; on 16 Nov 2026 it gave the same MD5.

## NTNU_invalid and update_gene_names_v2.tsv

Two files of the ExTRI workflow repository (<https://github.com/Rbbt-Workflows/ExTRI>, folder `data/`), used for the ExTRI1 regulome. They were copied on 16 Nov 2026 from a clone at commit [`348051a`](https://github.com/Rbbt-Workflows/ExTRI/tree/348051abd32775938c2ef9d6574c80357c98485f) (10 Dec 2025), and they match the files at that commit on GitHub.

- `NTNU_invalid`: 16,507 ExTRI1 sentence keys (`PMID:Sentence ID:TF:TG`) marked invalid in the NTNU curation. The ExTRI workflow (`ExTRI#ExTRI_final`) removes these sentences from ExTRI1, and so does `build_regulomes.py`. Last changed in commit `ebb964c` (1 Feb 2022). MD5: `264847aa9a3dcee9e64aacc14ea31fc3`.
- `update_gene_names_v2.tsv`: 178 outdated gene symbols with their current symbol (columns `original`, `AL_good`), which the ExTRI workflow uses to update symbols. Last changed in commit `da26b3e` (27 Feb 2023). MD5: `60608b242db5d0b1d097b84a3dc6b0f2`.

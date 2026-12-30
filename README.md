# Soviet laboratories and the thermodynamics of water, 1953–1984: data and analysis

Data and scripts accompanying

> J. M. Brown, *Soviet laboratories and the thermodynamics of water, 1953–1984: a laboratory-by-laboratory review of the
> printed record*, submitted to J. Phys. Chem. Ref. Data (2026); preprint
> [arXiv:2612.19462](https://arxiv.org/abs/2612.19462) [physics.chem-ph], https://doi.org/10.48550/arXiv.2612.19462.

The repository holds the 72 data sets (8,604 values) assessed in the review: water data measured in Soviet laboratories
(VTI, MEI, the Dagestan branch of the Academy of Sciences, Baku, the Ural Polytechnic Institute, Grozny, Taganrog, VNIIFTRI and
others), each value traced to its printed source, with the corrections, assessments and compiler comparisons given in the paper.

It is an export of the water database `h2o_db` maintained by the author. **Do not edit files here by hand**: corrections are made in
`h2o_db` and the subset is exported again. `MANIFEST.json` records the source commit and the checksum of every file.

## Contents

| path | contents |
|---|---|
| `data/measurements.csv` | layer 1: every value as printed, with its locator in the source (`doc_id`, `doc_file`, `doc_row`, `doc_col`), the exact unit conversion applied, and temperatures on ITS-90 |
| `data/corrections.csv` | layer 2: documented corrections (authors' errata and re-reductions; re-reductions and misprint corrections by the present work), each with origin, reference and evidence |
| `data/nuisances.csv` | the recommended nuisances and priors (paper Table of nuisances): form, data sets and points sharing each parameter, Gaussian prior (centre 0, width from the authors' stated systematic error) |
| `data/misprints.csv` | the misprint register: printed and corrected token, evidence, and the correction that implements it |
| `data/datasets.csv`, `data/methods.csv`, `data/author_uncertainty.csv` | the data sets, the method record of each (technique, reduction, scales, sample, stated uncertainties) |
| `data/review_assessments.csv`, `data/review_categories.csv` | the assessment categories of the paper (A reference-level, C comparison only, D not independent, S special state, W withdrawn): counts per data set, and the category of every row (select category A for reference-level evaluation) |
| `data/copies.csv`, `data/discrepancies.csv`, `data/compiler_assessments.csv` | every known copy of each value in the compilations (Wagner & Pruß; Sato), how each copy differs from the print, and the compilers' own assessments |
| `data/papers.csv`, `data/paper_refs.csv`, `data/documents.csv`, `data/doc_files.csv` | citations; `doc_files.sha256` identifies the copy of each document that was read |
| `data/row_flags.csv` | individual cells flagged in the paper |
| `code/soviet_data.py` | loading, and application of the layer-2 corrections |
| `code/review_assessments.py` | recomputes the assessment counts and the totals printed in the paper |
| `code/review_comparisons.py`, `code/sirota_peak.py` | recompute every comparison with IAPWS-95 quoted in the paper (`outputs/review_claims.txt` lists each figure beside the recomputed value) |
| `code/iapws95.py` | IAPWS-95 (Wagner & Pruß 2002; IAPWS R6-95(2018)) |
| `code/check_subset.py` | consistency check, run on every push |
| `DATA_DICTIONARY.md` | columns, codes and vocabularies |

## Use

```
pip install -r requirements.txt
python code/check_subset.py          # consistency, and the totals printed in the paper
python code/review_assessments.py    # -> outputs/
python code/review_comparisons.py    # -> outputs/review_rows.csv, review_series.csv, review_claims.txt
```

## Not included

Source documents, page images and verbatim transcriptions of the source tables are not distributed, for copyright reasons.
Every value carries its locator in the printed source, and `doc_files.sha256` identifies the copy read; the documents can be
obtained from publishers and libraries.

## Licence

Data (`data/`, `DATA_DICTIONARY.md`): CC BY 4.0 (`LICENSE-DATA`). Code (`code/`): MIT (`LICENSE`).
Please cite the paper and this repository (`CITATION.cff`). The repository is archived at Zenodo:
https://doi.org/10.5281/zenodo.25816133 (all versions), https://doi.org/10.5281/zenodo.25816134 (version 1.0).

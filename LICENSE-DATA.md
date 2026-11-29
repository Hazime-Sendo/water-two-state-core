# License of research data and numerical results

Copyright (c) 2026 Hazime Sendo (ORCID 0009-0007-3285-0308)

## Scope
| Material | License |
|---|---|
| Source code (`src/`, `integrated/code/`, `integrated/tste/`, `validation/`, `scripts/`, `tests/`, `integrated/tests/`, workflow files) | Apache-2.0 (`LICENSE`) |
| Research data and numerical results produced by this code and owned by the author: `results/`, `integrated/results/`, `integrated/colab/` (reproduction evidence), `integrated/baseline_frozen/` outputs, `data/legacy_2026-10-01_verification_results.json`, and the tables/values in `docs/` | **Creative Commons Attribution 4.0 International (CC BY 4.0)** — https://creativecommons.org/licenses/by/4.0/ — legal code: https://creativecommons.org/licenses/by/4.0/legalcode |
| Third-party assets: IAPWS-95 reference values (generated at run time by the `iapws` package), literature values quoted in `data/literature_anchors.json` (rights remain with the original authors/publishers), and all dependencies (numpy, scipy, sympy, mpmath, python-flint, iapws, matplotlib, hypothesis, pytest) | Their own existing licenses; not relicensed here |

Where a file mixes both, its code is Apache-2.0 and its author-owned numerical results are CC BY 4.0.

## Attribution
Please cite the Zenodo record (version DOI 10.5281/zenodo.24650148; concept DOI 10.5281/zenodo.23199719) and the associated article (see `CITATION.cff`).

## Notes
Results are model results calibrated to IAPWS-95, not properties of water; interval certificates are local; no third-party independent replication has been performed (see `docs/SCOPE.md`).

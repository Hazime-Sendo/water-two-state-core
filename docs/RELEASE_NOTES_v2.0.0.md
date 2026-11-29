# v2.0.0 — Integrated version (Models A, B, C; TSTE core)
Adds the integrated paper's code, data and verification results under `integrated/`. v1.1.x content is unchanged.
- Models B and C (single Gibbs energy; non-ideal term J x(1-x)); TSTE calculation core with region classification and ice-Ih melting-curve flags.
- Analyses: J profile (three series), line crossing/approach, perturbation test (60 trials), melting-curve classification of the fit data, local interval certification of Model C (20 extrema + crossing sign change at 46 and 55 MPa).
- External-host reproduction (Google Colab, Linux, Python 3.13.18): manifest 129/129, 20/20 local certificates, 13/13 tests.
Limits: model results calibrated to IAPWS-95 (extrapolated below the ice-Ih melting temperature); interval certificates are local; continuity of the extremum branches is partial; no third-party independent replication; the optimisation history of Model A is not recoverable.
Files: `integrated/MANIFEST_SHA256.txt` lists SHA-256 of every file of `integrated/`.

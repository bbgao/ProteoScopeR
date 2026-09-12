# Manuscript case study

The manuscript v6 uses the September 10, 2026 group-only analysis:
69 samples, 3,667 imported protein groups, 3,662 retained groups, cyclic loess
normalization, five engines and three contrasts. The accompanying evidence
archive contains the exact native analysis bundle, review package, recommendation,
configuration, plots and verification script.

Those results were generated with **ProteoScopeR v0.2.4**. Its `minprob` was a
custom sample-wise Gaussian imputer (shift 1.8, width 0.3; seed 1701), used by
limma and the linear model. proDA, MSstats and msqrob2 used the normalized
incomplete matrix. The formula is `~ 0 + group` throughout; age and sex are not
included. MSstats is a protein-level adapter, not a precursor-level benchmark.

Do not replay the historical MinProb configuration under v1.0.0 or replace its
version field. Version 1.0.0 uses canonical `imputeLCMD::impute.MinProb`.
`reanalyze_v1.0.0.R` performs an explicitly **new** analysis with that algorithm:

```bash
Rscript case-study/reanalyze_v1.0.0.R /path/to/extracted/analysis_bundle /path/to/new_output
```

It requires the native `ProteoScopeData.rds`, all five engines and normalization
dependencies. The output directory must be new. The script fits the group-only
design, reruns all six normalization and seven missing-data screens, records
canonical imputation parameters, reruns all five engines, and exports a fresh
configuration/receipt. No historical count is asserted as a canonical result.

To recover the printed manuscript's numbers without refitting, run the separate
evidence archive's `verify_manuscript.py`. It checks file hashes and matrix
alignment, recomputes finite-testable selections and overlaps, independently
checks the exported linear-model results, and renders Figures 2–5. It does not
claim to rerun the R statistical engines or canonical imputation.

Clinical inputs are intentionally separate from the source release. They are
not placed under the software MIT license by implication. Before making the
repository public, confirm data-release permission, a durable data accession,
the exact source tag and the completed R/Docker validation logs.

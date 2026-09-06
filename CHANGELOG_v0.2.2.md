# ProteoScopeR v0.2.2

Release date: 2026-08-28

Author: Benbo Gao <gaobenbo@gmail.com>

Organization: Biomedical Research Center of Sir Run Run Shaw Hospital, Zhejiang University School of Medicine, Hangzhou 310016

## Regression recovery

- Restored concurrent differential-engine execution from v0.2.0:
  - sequential execution for one engine or one worker;
  - PSOCK clusters on Windows;
  - forked `parallel::mclapply()` execution on Unix-like systems;
  - configurable worker count;
  - per-engine matrices so proDA, MSstats, and msqrob2 can use normalized non-imputed values.
- Restored the realistic demo as a true independent-groups design with one unique subject per sample, an endpoint time label, and explicit design provenance.
- Restored server-side protein selection in the differential module for large feature sets.

## Compatibility decision

- Preserved v0.2.1's intentional removal of the MSstatsConvert API and dependency references.
- Retained the explicit platform import pipelines introduced in v0.2.1.

## New functionality

- Added `ps_statistical_engine_comparison()`.
- Added **Results table > Statistical-engine comparison** in Differential abundance.
- The comparison reports unique protein counts for each contrast and engine at:
  - raw p-value < 0.05;
  - raw p-value < 0.01;
  - adjusted p-value < 0.05;
  - adjusted p-value < 0.01.
- Added a Differential abundance worker control and execution-strategy reporting.
- Added a dedicated Help tab to all eight workflow modules.
- Added standardized file, version, date, author, organization, purpose, and copyright headers to every R source file.

## Version consistency

- Updated application, AI configuration download, reproducibility bundle, and installation guidance references to version 0.2.2.

## Package distribution

- Reorganized implementation sources under `R/`.
- Added `DESCRIPTION`, `NAMESPACE`, `LICENSE`, installed application assets,
  Rd documentation, testthat regression tests, an end-to-end vignette,
  data-generation scripts, CI configuration, Docker support, citation metadata,
  project files, and release documentation.

## Audit scope

The source-level audit compared every R file and all top-level functions in v0.2.0 and v0.2.1. Spatial-proteomics changes discussed elsewhere (fraction-axis ordering, localization profiles, and alluvial/Sankey modules) are not present in either uploaded source tree and therefore were not injected into this package.

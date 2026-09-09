# ProteoScopeR 0.2.4

Added exportable method-comparison figures for normalization, imputation and
differential abundance, with shared axes, current-threshold counts and
contrast-specific intersections. See CHANGELOG_v0.2.4.md and
COMPARISON_AUDIT_v0.2.4.md.

# ProteoScopeR 0.2.3

Approved analyses are now executed before final export. Fixed QRILC matrix extraction and near-zero QC scaling; moved renamed MSstats logs into log/. Native RDS exports preserve the analysis state. See CHANGELOG_v0.2.3.md for details.

# ProteoScopeR 0.2.2

## Regression recovery

- Restored parallel differential-engine execution with sequential, Windows
  PSOCK, and Unix-like fork strategies.
- Restored engine-specific matrices so missingness-aware engines can use
  normalized non-imputed values.
- Corrected the realistic demo to represent independent groups with unique
  subject identifiers.
- Restored server-side protein selection for large result sets.

## New functionality

- Added a statistical-engine comparison table with unique protein counts at
  raw p-value and adjusted p-value cutoffs of 0.05 and 0.01.
- Added a worker control and execution-strategy reporting to Differential
  abundance.
- Added Help tabs to all eight workflow modules.
- Added standardized ownership and version headers to every R source file.

## Import architecture

- Retained the explicit platform import pipelines from version 0.2.1.
- Preserved the intentional removal of the MSstatsConvert import API and its
  dependency references.

## Packaging

- Added complete R package metadata, namespace declarations, help pages, tests,
  vignette, installed Shiny assets, CI configuration, Docker support, citation
  metadata, and release documentation.

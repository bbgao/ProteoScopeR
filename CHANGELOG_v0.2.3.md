# ProteoScopeR v0.2.3

Release date: 2026-09-05

## Analysis and export corrections

- Added `run_final_analysis()` and the **Run approved analysis** button. Locking choices records approval; running applies sample decisions, filtering, normalization, missing-value handling, and the approved statistical engines to the original assay.
- Final interpretation exports require an execution receipt matching the configuration, in-memory assay/metadata and fitted results. Earlier screening tables cannot be relabeled as final results.
- New configuration locks survive JSON round trips. Older native locks remain verifiable, but results without execution receipts must be rerun.
- Configurations now retain the mixed-model formula, normalization grouping/batch/reference settings, and a fingerprint of the assay and metadata.
- Once an approved run completes, reproducible ZIP, native RDS and xOmicsShiny exports use that same analysis snapshot. Screening views retain their candidate comparisons. New imports reset the approval state.
- Native RDS exports now retain preprocessing and results under `analysis_state`; earlier native RDS downloads contained only the imported data object.
- Final summaries apply both configured significance thresholds and identify their counts as feature–contrast rows, not unique proteins pooled across contrasts.
- Retained the full statistical-engine cutoff table in the final export instead of replacing it with a pairwise agreement table.
- Exported the documented `export_xomics_rdata()` API and added the missing export-module Help tab.

## QC and missing values

- Stabilized robust QC scores when the median absolute deviation is at or below numerical tolerance. Such metrics use the existing standard-deviation fallback; nonfinite observations remain missing.
- Fixed QRILC extraction to use the first returned matrix from `imputeLCMD::impute.QRILC()`.

## Logs and cleanup

- New MSstats processing logs are written to `log/dataProcess_log_*.log` and `log/groupComparison_log_*.log`, with unique filenames. Configure another folder with `options(ProteoScopeR.log_dir = "/path/to/log")`.
- Absolute paths are passed directly to MSstats; the application does not change the working directory to capture logs. PSOCK workers receive the caller's log directory.
- Moved the two supplied historical logs into `log/` and removed `MSstats_` from their filenames. The contents are preserved.
- Removed duplicate backup implementations under `R/backup/` and interactive command history. Kept the supported import and analysis APIs and the original research software license.

See `CODE_REVIEW_v0.2.3.md` for validation scope and remaining release checks.

## Additional validation findings

- Fixed ZIP exports to resolve relative destinations before entering the temporary export directory.
- Declared the existing optional `future.apply` integration, removed unused Imports, and qualified base-package utilities explicitly.
- Replaced the obsolete example configuration with a schema-valid configuration generated from the built-in demo.
- Added the experimental inputs, corrected case-study results and reproduction script to the source ZIP under `case-study/`; these are excluded from the installed package.

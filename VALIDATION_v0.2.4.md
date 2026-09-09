ProteoScopeR v0.2.4 validation
============================

Source: supplied ProteoScopeR.zip (v0.2.3)
Paper: supplied ProteoScopeR_Technical_Note_JPR_Formatted_20260906_bgao.docx

Passed:
- testthat comparison-plots: 39 tests including reordered IDs, empty results, threshold changes, Shiny controls, and input provenance.
- Full testthat suite: passed; two pre-existing optional tests skipped because imputeLCMD and MSstats are unavailable in the validation runtime.
- R CMD check (v0.2.4): package install/load, namespace, syntax, dependencies, Rd files, examples, vignettes and tests completed. The check reports only the existing vignette-output warning and non-code notes.
- Case-study figures: 3 main figures plus 4 supplements; all PDF files are one-page and all PNG files are 300-dpi render outputs.
- Case-study input and approved-result file bytes preserved from the uploaded archive.
- Limma numerical spot-check: 11,001 joined result rows; maximum estimate difference from the supplied result table 4.885e-15.

Known validation limits:
- proDA was not refit for the packaged Figure 5; the default figure script renders the supplied approved proDA/limma result table. Use --refit when proDA and limma are installed.
- The clinical case study has no known ground truth; figures demonstrate sensitivity and method behavior, not accuracy.
- Optional QRILC and MSstats runtime tests require their packages.

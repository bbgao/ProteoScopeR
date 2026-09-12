# Apply order

Replace these existing repository files:

1. `README.md`
2. `case-study/README.md`
3. `case-study/reanalyze_v1.0.0.R`
4. `.github/workflows/R-CMD-check.yaml`

Add these new files:

5. `RELEASE_CHECKLIST.md`
6. `case-study/proteoscope_config_v1.0.0.yaml`

Before release, download the detailed logs from the currently failing GitHub
Actions runs and fix the reported R-CMD-check errors. Updating the checkout
action removes the Node 20 deprecation warning but does not, by itself, resolve
the R-CMD-check failures.

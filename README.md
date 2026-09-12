# ProteoScopeR v1.0.0

ProteoScopeR is an R package and Shiny application for preprocessing,
method comparison and statistical analysis of quantitative proteomics data.
It complements xOmicsShiny by preparing aligned matrices, annotations and
results for downstream exploration. Author and maintainer: **Benbo Gao**
(gaobenbo@gmail.com). The software is distributed under the **MIT License**.

## Install and launch

R 4.2 or later is required. From the extracted `ProteoScopeR` source directory:

```r
source("install_dependencies.R")
install.packages(".", repos = NULL, type = "source")
ProteoScopeR::run_app()
```

Alternatively open `ProteoScopeR.Rproj` and run `app.R`. Core functions can
be called without launching Shiny. Optional statistical packages are needed
only for the corresponding methods; an unavailable method is reported as an
error, not silently replaced by another statistical engine.

```r
data <- ProteoScopeR::simulate_proteomics_data(n_proteins = 600, replicates = 6, seed = 1701)
design <- ProteoScopeR::build_design(data$sample_data, design_type = "independent", group_var = "group")
contrasts <- ProteoScopeR::build_contrast_matrix("Treatment-Control", design)
result <- ProteoScopeR::run_differential(
  ProteoScopeR::analysis_assay(data), design, contrasts,
  engines = c("limma", "linear_model"), workers = 1L)
result$engine_comparison
```

## Workflow

1. Select the acquisition method and processor explicitly. Automatic platform
   recognition is disabled; uploaded files are checked against that selection.
2. Define the design and contrasts, inspect QC, and record filtering decisions.
3. Compare normalization and missing-data methods on the same specified input.
4. Compare differential workflows with explicit matrix routing and issue flags.
5. Optionally export evidence to an external AI service. Import its structured
   recommendation, record scientist decisions, lock and run the approved analysis.
6. Export the native reproducibility bundle or the dedicated xOmicsShiny file.

The default app routing sends the selected downstream matrix to limma and
the unmoderated linear model, but the normalized **non-imputed** matrix to
proDA, MSstats and msqrob2. MSstats uses a protein-level adapter and does not
implement arbitrary additional covariates. These are workflow comparisons,
not automatically identical-input benchmarks. Engine issue flags and finite
effect/P-value requirements remain visible in comparisons.

Comparison figures cover distributions, within-group variation, imputed-value
densities, effect agreement, volcano plots and selected-set intersections.
Correlation heatmaps use blue for negative, white for zero and red for positive
values. Neither agreement nor discovery count measures statistical accuracy.
The quick preprocessing screen uses the first two groups and is separate from
the configured final model. The xOmicsShiny zero encoding for nonfinite values
is a format convention, not an imputation estimate.

## MinProb migration

In v1.0.0, `method = "minprob"` calls **`imputeLCMD::impute.MinProb`** with
`q = 0.01`, `tune.sigma = 1` and seed 1701 by default. Programmatic callers can
set `minprob_q` and `minprob_tune_sigma`; the configuration and matrix attributes
record the implementation and parameters. An unavailable dependency or invalid
output is an explicit error; no custom Gaussian substitute is used.

The pre-1.0.0 option with the same name used a different sample-wise Gaussian
algorithm (mean minus 1.8 SD, width 0.3 SD). Its outputs are **not canonical
MinProb results**. Old shift/width arguments now fail with a migration message.
Historical configurations without the canonical implementation marker cannot
be executed as new approved MinProb analyses. Rerun missing-data handling and
approve a new configuration. Do not simply change the historical version label.

The manuscript's September 10, 2026 case study was generated with v0.2.4.
Its evidence is distributed separately and retains that version and algorithm
identity. Recalculating it with v1.0.0 will produce a new analysis, not a replay
of those historical imputed results. See `case-study/README.md`.

## AI review and privacy

There is **no integrated model API** and no automatic external transmission.
The user chooses whether to share downloaded files. Both AI exports default to
pseudonymized sample labels and omit unused sample metadata. This is **not
anonymization**: selected covariates, phenotype labels, assay values and narrative
evidence can remain sensitive. Inspect the entire archive and follow institutional
and consent requirements before uploading it to any external service. Native
analysis bundles retain the original data and are not privacy-filtered.

New recommendations include a `review_id` linking them to the reviewed configuration.
Validation rejects wrong types, unknown fields, unsupported/run-incompatible
methods, duplicate decisions and stale IDs. Legacy recommendations without an ID
produce a warning and require manual provenance review. Model provenance is
optional but explicitly recorded as missing when absent. No model identity is inferred.
The schema and prompt are exported with every review package; `inst/examples/`
also contains valid and invalid recommendation examples and a generation script.
Prompts request at most three decision-relevant unresolved questions.

AI recommendations are data, never evaluated as R code. Flagged samples default
to retention. Scientist rationale is required for every flagged-sample decision
and every modified/rejected recommendation. The rationale, confidence and model
metadata are retained in the audit. The lock alone does not calculate results:
click **Run approved analysis** before final export.

## Verification and release

Run the checks before publishing the release:

```r
source("tools/validate_release.R")
```

For a full source-package check use `R CMD build .`, followed by
`R CMD check --as-cran ProteoScopeR_1.0.0.tar.gz`. The GitHub Actions workflow
runs package checks on Windows, macOS and Linux. The Dockerfile is a build recipe,
not a previously validated image or a complete dependency lock.

This revision has static source checks and new regression tests, but no R runtime
was available in the editing environment. **R CMD check, the test suite and Docker
build still require execution before the version is declared stable.** No test
coverage percentage, runtime benchmark or all-engine re-fit is claimed.

```bash
docker build -t proteoscoper:1.0.0 .
docker run --rm -p 3838:3838 proteoscoper:1.0.0
```

Source repository and issue tracker (to be made public when stable):
[bbgao/ProteoScopeR](https://github.com/bbgao/ProteoScopeR) and
[issues](https://github.com/bbgao/ProteoScopeR/issues). Archive the validated tag
with a durable identifier before publication. No publication or GitHub push is
performed by this source archive. Clinical data are separate from the software
license and must be reviewed for release permissions.

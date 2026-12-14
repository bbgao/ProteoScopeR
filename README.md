# ProteoScopeR

**Latest release:** [ProteoScopeR v1.0.1](https://github.com/bbgao/ProteoScopeR/releases/tag/v1.0.1)

Version 1.0.1 adds a combined analysis PDF and makes zero replacement in the
xOmicsShiny export optional. See [NEWS.md](NEWS.md) for release notes.

- Clinical aqueous humor case study: [v1.0.0](https://github.com/bbgao/ProteoScopeR/tree/v1.0.0)
- IonStar spike-in benchmark: [v1.0.1](https://github.com/bbgao/ProteoScopeR/tree/v1.0.1)

[![R-CMD-check](https://github.com/bbgao/ProteoScopeR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/bbgao/ProteoScopeR/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

ProteoScopeR is an R package and Shiny application for preprocessing, method
comparison, and statistical analysis of quantitative proteomics data. It
complements xOmicsShiny by preparing aligned matrices, annotations, and results
for downstream exploration.

Author and maintainer: **Benbo Gao** (gaobenbo@gmail.com)  
License: **MIT License**

## Install and launch

R 4.2 or later is required. From the extracted source directory:

```r
source("install_dependencies.R")
utils::install.packages(".", repos = NULL, type = "source")
ProteoScopeR::run_app()
```

Alternatively, open `ProteoScopeR.Rproj` and run `app.R`. Core functions can
be called without launching Shiny. Optional statistical packages are required
only for the corresponding methods; an unavailable method produces an explicit
error and is never silently replaced by another statistical engine.

```r
data <- ProteoScopeR::simulate_proteomics_data(
  n_proteins = 600, replicates = 6, seed = 1701
)
design <- ProteoScopeR::build_design(
  data$sample_data, design_type = "independent", group_var = "group"
)
contrasts <- ProteoScopeR::build_contrast_matrix("Treatment-Control", design)
result <- ProteoScopeR::run_differential(
  ProteoScopeR::analysis_assay(data), design, contrasts,
  engines = c("limma", "linear_model"), workers = 1L
)
result$engine_comparison
```

## Workflow

1. Select the acquisition method and processing platform explicitly. Automatic
   platform recognition is disabled; submitted files are validated against the
   selected platform contract.
2. Define the design and contrasts, inspect quality-control outputs, and record
   filtering decisions.
3. Compare normalization and missing-data methods on the same specified input.
4. Compare differential workflows with explicit matrix routing and issue flags.
5. Optionally export evidence for external AI review, import a structured
   recommendation, record scientist decisions, lock settings, and run the
   approved analysis.
6. Export a reproducibility bundle or a dedicated xOmicsShiny file.

The default routing sends the selected downstream matrix to limma and the
unmoderated linear model, and the normalized **non-imputed** matrix to proDA,
MSstats, and msqrob2. For MSstats, ProteoScopeR converts protein-group abundances
into the required input format using synthetic feature identifiers. This route
does not represent the full precursor-level MSstats workflow and does not
support arbitrary additional covariates. These are workflow comparisons with
explicit differences in matrix treatment and model assumptions.

Comparison figures include distributions, within-group variation, imputed-value
densities, effect agreement, volcano plots, and selected-set intersections.
Effect-agreement heatmaps use blue for negative values, white for zero, and red
for positive values. Agreement and discovery counts are descriptive; neither is
a measure of statistical accuracy.

## Missing-data analysis

`method = "minprob"` calls `imputeLCMD::impute.MinProb` with `q = 0.01`,
`tune.sigma = 1`, and seed 1701 by default. Programmatic callers can set
`minprob_q` and `minprob_tune_sigma`; the analysis configuration and matrix
attributes record the implementation, parameters, package version, and seed.
An unavailable dependency or invalid output is an explicit error.

No-imputation/proDA specifies a dropout-aware downstream model rather than an
imputation algorithm. The pre-imputation matrix is retained for engines that
accept incomplete observations. Missingness comparisons report feature
retention, remaining missingness, filled-value location, and changes in
screening effects.

## AI review and privacy

There is **no integrated model API** and no automatic external transmission.
Users choose whether to transfer downloaded review files. AI review exports can
pseudonymize sample labels and omit unused metadata, but this is **not
anonymization**: selected covariates, phenotype labels, assay values, and free
text may remain sensitive.

Recommendations are data, never executable R code. The importer validates the
review identifier, run-compatible choices, response types, duplicate sample
decisions, and supported fields. Scientist rationale is retained for modified
recommendations and flagged-sample decisions. Model provenance is recorded when
supplied and otherwise remains explicitly not recorded.

## Case study

The locked v1.0.0 case study was completed on September 12, 2026 using 69
samples and 3,667 imported protein groups. An overall detection threshold of
30% retained 3,662 protein groups. The group-only design was `~ 0 + group` with
the contrasts nAMD–Ctrl, pmCNV–PM, and nAMD–pmCNV. The approved analysis used
cyclic-loess normalization, canonical MinProb for the complete-data branch, and
five differential workflows: limma, proDA, MSstats, msqrob2, and an ordinary
linear model. The approved configuration, scientist decision audit, execution
receipt, and result bundle are the authoritative record for this run.

The accompanying evidence package,
[`ProteoScopeR_analysis_bundle_v1.0.0.zip`](case-study/results/ProteoScopeR_analysis_bundle_v1.0.0.zip),
is available under `case-study/results/`. The input files `pg_matrix.tsv`,
`pr_matrix.tsv`, and `metafile.csv` are provided under
[`case-study/input/`](case-study/input/). The [`case-study/`](case-study/)
directory also contains the configuration and reanalysis script.
The entire `case-study/` directory is excluded from the installable source
package by `.Rbuildignore`.

Case-study data must be released only after confirming consent, institutional
approval, and any repository or accession requirements. The MIT License covers
the software; it does not by itself grant rights to clinical data.

## Verification and release

Run the following validation steps for a release candidate:

```r
source("tools/validate_release.R")
```

Then run:

```bash
R CMD build .
R CMD check --as-cran ProteoScopeR_1.0.1.tar.gz
docker build -t proteoscoper:1.0.1 .
docker run --rm -p 3838:3838 proteoscoper:1.0.1
```

Record the local package-check output, test output, Docker result, and the
cross-platform GitHub Actions results with the GitHub Release. Create the
annotated tag for the package version and publish the release from the validated
source revision. See `RELEASE_CHECKLIST.md` for the release record.

## Citation

Until the associated JPR paper is published, cite the software metadata in
`CITATION.cff` or `inst/CITATION` and record the exact Git commit used for the
analysis. A tagged release can be cited when available. The paper citation and
durable archive identifier will be added here after publication.

Source repository and issue tracker: <https://github.com/bbgao/ProteoScopeR>.

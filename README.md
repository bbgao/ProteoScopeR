# ProteoScopeR 0.2.4

## Method comparison figures (new in v0.2.4)

The app already computed normalization, missing-data and multi-engine sensitivity
comparisons. Version 0.2.4 adds reusable, exportable figures showing the methods
together:

- **Normalization → Method comparison**: sample abundance distributions for all
  successful candidates, plus within-group variability.
- **Missing data → Imputed-value distributions**: observed vs imputed densities
  on shared axes, with filled-value and retained-feature counts.
- **Differential abundance → Method comparison**: side-by-side volcano plots,
  pairwise effect scatterplots and exact significant-set intersections for one
  contrast. Counts respond to the current adjusted-P/log2FC thresholds.

Download PDF or 300-dpi PNG figures from each view. Script users can call
`plot_normalization_comparison()`, `plot_missing_comparison()`,
`compare_differential_methods()` and `plot_differential_comparison()`.
See `COMPARISON_AUDIT_v0.2.4.md` for the audit, assumptions and figure guide.
The case-study script `case-study/make_comparison_figures_v024.R` recreates the
three figures and supporting panels, tables and provenance.

ProteoScopeR is a modular R and Shiny application for transparent quantitative
proteomics analysis. It supports explicit platform-aware import, schema and
metadata validation, quality control, filtering, normalization, missing-data
diagnostics, experimental-design checks, differential abundance, multi-engine
comparison, controlled AI review, and reproducible export.

## Package contents

- `R/`: application modules and programmatic analysis functions.
- `inst/app/`: installed Shiny application and visual assets.
- `man/`: R help pages for the public API.
- `tests/testthat/`: regression and invariant tests.
- `vignettes/`: end-to-end workflow documentation.
- `data-raw/`: reproducible demo-data generation script.
- `.github/workflows/`: automated R package checks.

## Install from the source directory

```r
install.packages("remotes")
remotes::install_local("ProteoScopeR_v0.2.4", dependencies = TRUE)
```

For Bioconductor statistical engines and data containers, run:

```r
source("ProteoScopeR_v0.2.4/install_dependencies.R")
```

## Launch the application

```r
ProteoScopeR::run_app()
```

From an RStudio source checkout, open `ProteoScopeR_v0.2.4.Rproj` and run
`app.R`.

## Minimal programmatic example

```r
data <- ProteoScopeR::simulate_proteomics_data(
  n_proteins = 600,
  replicates = 6,
  seed = 1701
)

design <- ProteoScopeR::build_design(
  sample_data = data$sample_data,
  design_type = "independent",
  group_var = "group"
)

contrasts <- ProteoScopeR::build_contrast_matrix(
  "Treatment-Control",
  design
)

result <- ProteoScopeR::run_differential(
  matrix = ProteoScopeR::analysis_assay(data),
  design = design,
  contrasts = contrasts,
  engines = c("limma", "linear_model"),
  workers = 2
)

result$engine_comparison
```

## Statistical engines

Supported analysis engines include limma, proDA, MSstats, msqrob2, standard
linear models, mixed-effects models, paired tests, and ANOVA/interaction tests.
MSstats remains available as a differential-analysis engine. The retired
MSstatsConvert import API is intentionally not included; interactive import uses
the explicit platform pipelines introduced in version 0.2.1.

## Reproducibility principles

- Design errors and unavailable optional engines are reported explicitly.
- Outlier scores are review flags and never remove samples automatically.
- Missingness evidence is not presented as proof of MCAR, MAR, or MNAR.
- Missingness-aware engines can receive normalized non-imputed data.
- Parallel execution uses sequential, PSOCK, or fork strategies according to
  the requested worker count and operating system.
- Export bundles retain parameters, checksums, package versions, provenance,
  model results, and reproduction scripts.

## Author

Benbo Gao

Biomedical Research Center of Sir Run Run Shaw Hospital

Zhejiang University School of Medicine, Hangzhou 310016

Email: gaobenbo@gmail.com

## Approve and run the final analysis

In **AI workflow**, review the proposed choices, lock the configuration, then click
**Run approved analysis**. When the run completes, export the final interpretation
package or use **Reproducible export**. Those downloads use the completed approved
run; the other analysis pages retain the screening comparisons.

A configuration lock records decisions; it does not itself calculate results.
Final export rejects screening tables without a matching execution receipt.
If the imported assay or metadata changes, start a new review and run the analysis
again. Existing v0.2.2 final packages should be regenerated after approval.

For scripts, use `run_final_analysis(data, final_config)` after
`lock_final_config()`, then pass the returned `differential` state to
`export_ai_interpretation_package()` together with the original input and lock.
The native RDS download preserves preprocessing and results in `$analysis_state`.

## Log files

MSstats processing and comparison logs are saved under `log/` in the current
working directory. Names begin with `dataProcess_log_` or `groupComparison_log_`.
The directory is created when needed, and each call uses a unique filename.
To select another writable directory before running the app:

```r
options(ProteoScopeR.log_dir = file.path(getwd(), "log"))
ProteoScopeR::run_app()
```

The two logs included in this source ZIP are preserved records from the supplied
September 4 analysis, with their filenames updated. They are excluded from the
built R package and are not evidence of a v0.2.3 calculation.

## Experimental case study

The source ZIP includes `case-study/` with the supplied DIA-NN matrices, metadata,
native input object, recalculated proDA/limma results, and a reproduction script.
See its README for the settings and interpretation limits. These files are
excluded from the installed R package. The small built-in demo remains available
for quickly exploring the interface; `inst/extdata/example_config.yaml` now
contains a valid configuration generated for that demo.

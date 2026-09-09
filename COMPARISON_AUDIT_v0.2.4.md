# ProteoScopeR comparison audit and figure guide

Input: supplied `ProteoScopeR.zip`, DESCRIPTION version 0.2.3, and
`ProteoScopeR_Technical_Note_JPR_Formatted_20260906_bgao.docx`.
Output: version 0.2.4. The supplied Word manuscript was reviewed, not edited.

## What already existed in v0.2.3

| Workflow | Computation present | UI presentation present | Gap addressed in v0.2.4 |
| --- | --- | --- | --- |
| Normalization | `compare_normalizations()` in `R/normalization.R`; matrices, CV, mean–variance dependence, correlation, batch R2 and quick differential counts | Comparison table and metric bars; distributions, PCA and mean–variance panels show Before and the one applied method | All-method abundance-distribution facets; reusable plotting API; figure downloads |
| Missing data | `compare_missing_methods()` in `R/missing.R`; retained features, missingness, quick effects/counts, errors | Method-faceted observed/filled densities already existed, with free y axes and a 100,000-row display cap | Fixed-axis densities with shared bandwidth, exact counts and no downsampling; reusable API; downloads |
| Differential abundance | `run_differential()`, `ps_statistical_engine_comparison()`, consensus, agreement and membership summaries in `R/differential.R` | Threshold-count table, effect-correlation heatmap, one-engine volcano; existing membership view pools protein–contrast pairs | Multi-engine volcano facets, effect scatterplots and intersections for one selected contrast; current-threshold counts and downloads; input provenance |

The manuscript's general statements about comparison functions were supported
by source code. The three recommended manuscript-ready figure layouts were only
partly implemented. Multiple-method execution and side-by-side figure rendering
are separate capabilities; v0.2.4 provides both.

## Where to find the figures in Shiny

1. **4 Normalization**: choose comparison candidates and click **Run normalization
   comparison**, then open **Method comparison**. Choose sample distributions or
   within-group variability. This view works without applying a normalization.
2. **5 Missing data**: after applying the intended normalization, choose missing-
   data candidates and click **Run sensitivity analysis**, then open **Imputed-value
   distributions**. Choose density or retained-feature counts.
3. **6 Differential abundance**: run multiple compatible engines. Select a
   **Display contrast**, open **Method comparison**, and choose the engines and
   protein universe. The Figure, Counts, Pairwise agreement and Engine inputs
   sub-tabs show one output at a time. The sidebar FDR/log2FC thresholds update
   these comparisons without refitting models.

Each new figure view has PDF and PNG export; PNG uses 300 dpi. Increase dimensions
when displaying many methods. The separate legacy consensus views retain their
original run-time summaries; use the new Method comparison for contrast-specific,
current-threshold inspection.

## Case-study figures

Run `Rscript case-study/make_comparison_figures_v024.R` from the extracted source.
It uses the supplied native input with 3,667 protein groups and 69 samples and
creates `case-study/comparison-figures-v024/`. Figure numbering 3–5 follows the
two existing figures in the supplied manuscript and can be changed editorially.

- Figure 3: None, Median, Global scaling and Quantile normalization on the same
  imported log2 matrix. Sample positions refer to `sample_order.csv`; boxes use
  all finite observations. Supplement: within-group SD, not CV of log values.
- Figure 4: None, Complete case, MinProb and KNN on the same median-normalized
  matrix. Random seed 1701 is recorded. Supplement: retained-feature counts.
- Figure 5: proDA and limma, nAMD–pmCNV, adjusted P < 0.05 and |log2FC| >= 0.5.
  The default script uses the supplied approved statistical result table. It
  renders that table with the new v0.2.4 functions; this is not a new model fit.
  Pass `--refit` to recalculate both models when proDA and limma are installed.
  Supplements show effect agreement and exact significant-set intersections.

The script also saves comparison objects, counts, metrics, session information,
source-file checksums and `figure_provenance.json`. The native RDS provides the
approved sample identifiers and assay transformation. The supplied text tables
have line-ending differences relative to their embedded Git history, so the
archive bytes—not Git's historical file hashes—are the baseline for preservation.

## Scientific interpretation and limitations

- Normalization distributions and within-group variation demonstrate behavior,
  not accuracy. VSN and reference ratios may change scale; SD comparisons require
  interpretation appropriate to those transformations.
- Density shapes cannot validate missing-value estimates. No artificial masking
  benchmark is added or claimed in this release. proDA remains a missingness-
  aware differential model and is not portrayed as an imputation algorithm.
- The existing normalization and missing-data quick screens compare the first
  two groups in metadata order using simple mean differences / Welch tests.
  They do not use every user-defined contrast, covariate or repeated-measures
  term. Interpret them as exploratory screens. In this dataset the first two
  groups are pmCNV then nAMD, giving a nAMD–pmCNV effect direction.
- Differential testability requires finite effect and adjusted P values. With
  common-testable selected, all panels use the same proteins; adjusted P values
  remain those from each original engine/contrast family. With all-testable
  selected, compare the different denominators and input matrices explicitly.
- Available counts include rows with non-estimable results; testable counts do
  not. More discoveries, higher correlation or higher overlap is not proof of
  a superior method. No ground-truth performance claim is supported by this
  clinical case study.
- Optional engines remain conditional on their packages and suitable designs.
  This release does not add new inference engines or alter their estimators.

See `VALIDATION_v0.2.4.md` for the tests actually run in this release.

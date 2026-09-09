\name{method-comparison-plots}
\alias{plot_normalization_comparison}
\alias{plot_missing_comparison}
\alias{compare_differential_methods}
\alias{plot_differential_comparison}
\title{Compare Proteomics Methods with Reusable Figures}
\description{Plot all successful normalization or missing-data methods and compare
statistical engines for a single contrast using shared axes and explicit thresholds.}
\usage{
plot_normalization_comparison(comparison, sample_data, group_var = NULL,
  type = c("distribution", "variability"), ncol = 2L, sample_labels = FALSE)
plot_missing_comparison(comparison, original_matrix,
  type = c("density", "retained"), ncol = 2L)
compare_differential_methods(results, contrast, engines = NULL, fdr = .05,
  fold_change = .5, feature_scope = c("common_tested", "all_tested"))
plot_differential_comparison(comparison,
  type = c("volcano", "agreement", "overlap"), ncol = 2L, label_features = NULL)
}
\arguments{
\item{comparison}{Output from \code{compare_normalizations}, \code{compare_missing_methods},
or \code{compare_differential_methods}, as appropriate.}
\item{sample_data}{Metadata with unique sample_id and grouping columns.}
\item{group_var}{Grouping column; defaults to the comparison's recorded setting or group.}
\item{type}{Figure type, as listed in usage.}
\item{ncol}{Number of facet columns.}
\item{sample_labels}{Show sample IDs; otherwise label sample positions.}
\item{original_matrix}{Normalized log2 matrix before imputation, with unique feature/sample IDs.}
\item{results}{Standardized differential table or output of \code{run_differential}.}
\item{contrast}{One available contrast identifier.}
\item{engines}{Engines to compare; defaults to all available in the contrast.}
\item{fdr}{Adjusted P-value threshold, strictly less than.}
\item{fold_change}{Absolute log2FC threshold, greater than or equal.}
\item{feature_scope}{Use proteins testable by every selected engine or all testable proteins per engine.}
\item{label_features}{Optional feature IDs labeled in each volcano panel where available.}
}
\value{Plot functions return ggplot objects. Missing-data plots also have a
comparison_counts attribute. \code{compare_differential_methods} returns a
ProteoScopeComparison list containing plotted results, counts, pairwise agreement,
effect pairs, exact intersections, thresholds, and available matrix provenance.}
\details{
Normalization summaries use all finite values. Variability is within-group SD on
the transformed scale. VSN and reference-ratio methods may change scale.
Missing-data densities use a common bandwidth and fixed axes; each curve integrates
to one independently. proDA is excluded from density panels because it is a model
without imputation. Complete-case feature loss is explicitly counted.

Testable differential rows have finite estimates and adjusted P values in [0,1].
Duplicate feature/engine rows within a contrast are rejected. Adjusted P values
retain the original testing families and are never recalculated on the common
subset. Intersections are exclusive, contrast-specific protein sets, not pooled
protein-contrast counts. Empty significant sets are displayed explicitly, and
Jaccard similarity is NA when both sets are empty. Comparisons describe sensitivity;
they are not accuracy benchmarks and do not identify a universal best method.
}
\examples{
d <- simulate_proteomics_data(n_proteins = 40, replicates = 4)
m <- analysis_assay(d)
n <- compare_normalizations(m, d$sample_data, methods = c("none", "median"))
plot_normalization_comparison(n, d$sample_data)
mi <- compare_missing_methods(m, d$sample_data, methods = c("none", "minprob"))
plot_missing_comparison(mi, m)
design <- build_design(d$sample_data)
r <- run_differential(m, design, "Treatment-Control", "linear_model", workers = 1)
c <- compare_differential_methods(r, "Treatment-Control")
plot_differential_comparison(c)
}
\keyword{hplot}

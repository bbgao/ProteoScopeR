# Create a fresh ProteoScopeR v1.0.0 group-only case-study analysis.
# Usage: Rscript reanalyze_v1.0.0.R EXTRACTED_V100_BUNDLE NEW_OUTPUT_DIR

args <- base::commandArgs(trailingOnly = TRUE)
if (base::length(args) != 2L) {
  base::stop("Usage: Rscript reanalyze_v1.0.0.R EXTRACTED_V100_BUNDLE NEW_OUTPUT_DIR")
}

bundle <- base::normalizePath(args[[1L]], mustWork = TRUE)
output_dir <- args[[2L]]
if (base::file.exists(output_dir)) {
  base::stop("Choose a new output directory; existing output will not be overwritten.")
}

required <- c("ProteoScopeR", "limma", "proDA", "MSstats", "msqrob2",
              "imputeLCMD", "impute", "missForest", "vsn")
absent <- required[!base::vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (base::length(absent)) {
  base::stop("Install required packages first: ", base::paste(absent, collapse = ", "))
}
if (base::as.character(utils::packageVersion("ProteoScopeR")) != "1.0.0") {
  base::stop("Install ProteoScopeR 1.0.0 before running this script.")
}

data_path <- base::file.path(bundle, "ProteoScopeData.rds")
if (!base::file.exists(data_path)) {
  base::stop("The extracted bundle must contain ProteoScopeData.rds.")
}
data <- base::readRDS(data_path)
if (!base::inherits(data, "ProteoScopeData")) {
  base::stop("ProteoScopeData.rds does not contain a ProteoScopeData object.")
}

design <- ProteoScopeR::build_design(
  data$sample_data,
  design_type = "independent",
  group_var = "group",
  covariates = base::character()
)
design$contrast_strings <- c("nAMD-Ctrl", "pmCNV-PM", "nAMD-pmCNV")
design$contrasts <- ProteoScopeR::build_contrast_matrix(design$contrast_strings, design)

assay <- ProteoScopeR::analysis_assay(data)
filtered <- assay[base::rowMeans(base::is.finite(assay)) >= 0.30, , drop = FALSE]
filtering <- list(
  filtered_matrix = filtered,
  rule = "overall",
  overall_min = 0.30,
  group_min = 0.70,
  group_var = "group"
)

normalization <- list(selected_method = "cyclic_loess", group_var = "group", batch_var = "batch")
normalization$comparison <- ProteoScopeR::compare_normalizations(
  filtered, data$sample_data,
  methods = c("none", "median", "global_scaling", "quantile", "vsn", "cyclic_loess"),
  group_var = "group"
)
normalization$selected_matrix <- ProteoScopeR::normalize_proteomics(
  filtered, "cyclic_loess", data$sample_data
)

missing <- list(
  selected_method = "minprob",
  seed = 1701L,
  minprob_q = 0.01,
  minprob_tune_sigma = 1,
  no_imputation_matrix = normalization$selected_matrix
)
missing$comparison <- ProteoScopeR::compare_missing_methods(
  normalization$selected_matrix, data$sample_data,
  methods = c("none", "complete_case", "minprob", "knn", "missforest", "qrilc", "proda_no_imputation"),
  group_var = "group", seed = 1701L
)
if (base::length(normalization$comparison$errors) || base::length(missing$comparison$errors)) {
  base::stop("A requested preprocessing comparison failed; inspect dependencies and input data.")
}

engines <- c("limma", "proDA", "MSstats", "msqrob2", "linear_model")
config <- ProteoScopeR:::ps_config_from_state(
  data, design, filtering, normalization, missing, list(engines = engines)
)
decisions <- base::data.frame(
  decision = c("normalization_method", "missing_data_method", "differential_engines"),
  final_value = c("cyclic_loess", "minprob", base::paste(engines, collapse = ",")),
  status = "manual",
  scientist_rationale = "v1.0.0 group-only case-study analysis with documented preprocessing and multi-engine comparison.",
  stringsAsFactors = FALSE
)
config <- ProteoScopeR::lock_final_config(config, decisions)

base::dir.create(output_dir, recursive = TRUE)
base::options(ProteoScopeR.log_dir = base::file.path(output_dir, "log"))
state <- ProteoScopeR::run_final_analysis(data, config, workers = 1L)
state$normalization$comparison <- normalization$comparison
state$missing$comparison <- missing$comparison

base::saveRDS(state, base::file.path(output_dir, "analysis_state.rds"))
utils::write.csv(
  state$differential$result$results,
  base::file.path(output_dir, "differential_results.csv"),
  row.names = FALSE
)
ProteoScopeR::export_proteoscope_config(
  config, base::file.path(output_dir, "approved_final_config.json")
)
ProteoScopeR::export_analysis_bundle(
  state$data, state$design, state$normalization, state$missing, state$differential,
  base::file.path(output_dir, "analysis_bundle.zip"), filtering = state$filtering,
  final_config = config
)
base::message("New v1.0.0 analysis written to: ", base::normalizePath(output_dir))

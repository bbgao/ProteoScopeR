# New canonical-MinProb analysis, not a replay of v0.2.4 imputed results.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript reanalyze_v1.0.0.R EXTRACTED_BUNDLE NEW_OUTPUT_DIR")
bundle <- normalizePath(args[[1]], mustWork = TRUE)
out <- args[[2]]
if (file.exists(out)) stop("Choose a new output directory to preserve historical results.")
if (!requireNamespace("ProteoScopeR", quietly = TRUE) ||
    as.character(utils::packageVersion("ProteoScopeR")) != "1.0.0") stop("Install ProteoScopeR 1.0.0 first.")
required <- c("limma", "proDA", "MSstats", "msqrob2", "imputeLCMD", "impute", "missForest", "vsn")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing dependencies: ", paste(missing, collapse=", "))
data <- readRDS(file.path(bundle, "ProteoScopeData.rds"))
stopifnot(inherits(data, "ProteoScopeData"))
design <- ProteoScopeR::build_design(data$sample_data, design_type="independent", group_var="group", covariates=character())
design$contrast_strings <- c("nAMD-Ctrl", "pmCNV-PM", "nAMD-pmCNV")
design$contrasts <- ProteoScopeR::build_contrast_matrix(design$contrast_strings, design)
matrix <- ProteoScopeR::analysis_assay(data)
filtered <- matrix[rowMeans(is.finite(matrix)) >= .3, , drop=FALSE]
filtering <- list(filtered_matrix=filtered, rule="overall", overall_min=.3, group_min=.7, group_var="group")
normalization <- list(selected_method="cyclic_loess", group_var="group", batch_var="batch")
normalization$comparison <- ProteoScopeR::compare_normalizations(filtered, data$sample_data,
  methods=c("none", "median", "global_scaling", "quantile", "vsn", "cyclic_loess"), group_var="group")
normalization$selected_matrix <- ProteoScopeR::normalize_proteomics(filtered, "cyclic_loess", data$sample_data)
missing <- list(selected_method="minprob", seed=1701L, minprob_q=.01, minprob_tune_sigma=1,
  no_imputation_matrix=normalization$selected_matrix)
missing$comparison <- ProteoScopeR::compare_missing_methods(normalization$selected_matrix, data$sample_data,
  methods=c("none", "complete_case", "minprob", "knn", "missforest", "qrilc", "proda_no_imputation"), group_var="group", seed=1701L)
if (length(normalization$comparison$errors) || length(missing$comparison$errors)) stop("A requested preprocessing comparison failed; inspect dependencies and inputs.")
engines <- c("limma", "proDA", "MSstats", "msqrob2", "linear_model")
cfg <- ProteoScopeR:::ps_config_from_state(data, design, filtering, normalization, missing, list(engines=engines))
decisions <- data.frame(decision=c("normalization_method", "missing_data_method", "differential_engines"),
  final_value=c("cyclic_loess", "minprob", paste(engines, collapse=",")), status="manual",
  scientist_rationale="Explicit canonical-MinProb reanalysis; not a replay of historical v0.2.4 results.")
cfg <- ProteoScopeR::lock_final_config(cfg, decisions)
dir.create(out, recursive=TRUE)
options(ProteoScopeR.log_dir=file.path(out,"log"))
state <- ProteoScopeR::run_final_analysis(data, cfg, workers=1L)
state$normalization$comparison <- normalization$comparison
state$missing$comparison <- missing$comparison
saveRDS(state, file.path(out,"analysis_state.rds"))
utils::write.csv(state$differential$result$results, file.path(out,"differential_results.csv"), row.names=FALSE)
ProteoScopeR::export_proteoscope_config(cfg, file.path(out,"approved_final_config.json"))
ProteoScopeR::export_analysis_bundle(state$data, state$design, state$normalization, state$missing,
  state$differential, file.path(out,"analysis_bundle.zip"), filtering=state$filtering, final_config=cfg)
message("New v1.0.0 analysis written to ", normalizePath(out), ". Review and update the manuscript before using these new results.")

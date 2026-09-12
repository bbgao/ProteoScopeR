# =============================================================================
# File: final_analysis.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Execute approved workflows and preserve verified export snapshots.
# =============================================================================

# Execute an approved workflow from the imported assay. Screening results are
# deliberately not inputs to this calculation.

ps_analysis_input_fingerprint <- function(data) {
  ps_object_md5(data[c("assay", "sample_data", "feature_data", "level", "scale")])
}

ps_lock_checksum <- function(config) {
  config$lock_checksum_md5 <- NULL
  # JSON makes the lock portable between native R and exported JSON/YAML.
  text <- jsonlite::toJSON(config, auto_unbox = TRUE, null = "null",
                           na = "null", digits = NA, dataframe = "rows")
  ps_object_md5(base::as.character(text))
}

#' Run the scientist-approved final analysis
#'
#' Rebuild filtering, normalization, missing-value handling and model fits from
#' the imported assay. An execution receipt links the results to the locked
#' configuration and the in-memory input, including sample metadata.
#' @param data The original, unfiltered ProteoScopeData used to approve the run.
#' @param final_config Configuration returned by `lock_final_config()`.
#' @param workers Maximum differential-analysis workers; see `run_differential()`.
#' @return A list containing the analyzed data, design, preprocessing states,
#'   differential results and the input fingerprint. No Shiny session is needed.
#' @export
run_final_analysis <- function(data, final_config, workers = NULL) {
  check <- validate_proteoscope_config(final_config, data)
  if (!check$valid) base::stop(base::paste(check$errors, collapse = "\n"), call. = FALSE)
  if (!base::isTRUE(final_config$locked) || !ps_verify_lock_checksum(final_config)) {
    base::stop("A valid scientist-approved configuration lock is required.", call. = FALSE)
  }
  engines <- ps_character_vector(final_config$differential$engines)
  if (!base::length(engines)) base::stop("Approve at least one differential engine.", call. = FALSE)
  fingerprint <- ps_analysis_input_fingerprint(data)
  sample_ids <- ps_character_vector(final_config$design$sample_order)
  actions <- final_config$sample_decisions %||% list()
  decision_ids <- base::vapply(actions, function(x) ps_scalar_character(x$sample_id), character(1))
  decision_actions <- base::vapply(actions, function(x) ps_scalar_character(x$action), character(1))
  if (base::anyDuplicated(decision_ids) || base::any(!decision_ids %in% sample_ids) ||
      base::any(!decision_actions %in% c("retain", "investigate", "exclude"))) {
    base::stop("Sample decisions contain duplicate/unknown IDs or unsupported actions.", call. = FALSE)
  }
  sample_ids <- base::setdiff(sample_ids, decision_ids[decision_actions == "exclude"])
  if (base::length(sample_ids) < 3L) base::stop("Fewer than three samples remain after approval.", call. = FALSE)
  analyzed <- data
  analyzed$analysis_state <- NULL
  analyzed$assay <- data$assay[, sample_ids, drop = FALSE]
  analyzed$sample_data <- data$sample_data[base::match(sample_ids, data$sample_data$sample_id), , drop = FALSE]
  if (!base::is.null(analyzed$peptide_data$assay)) {
    analyzed$peptide_data$assay <- analyzed$peptide_data$assay[, sample_ids, drop = FALSE]
  }
  group_var <- ps_scalar_character(final_config$design$group_variable, "group")
  group_order <- ps_character_vector(final_config$design$group_order)
  analyzed$sample_data[[group_var]] <- base::factor(
    analyzed$sample_data[[group_var]], levels = group_order)
  # The exact fixed formula is authoritative. A separate mixed formula is saved
  # in new configurations, because it cannot be inferred safely from fixed terms.
  design <- build_design(analyzed$sample_data, design_type = "custom",
    group_var = group_var,
    subject_var = ps_scalar_character(final_config$design$subject_variable, "subject"),
    custom_formula = ps_scalar_character(final_config$design$formula))
  design$type <- ps_scalar_character(final_config$design$design_type)
  mixed_formula <- ps_scalar_character(final_config$design$mixed_formula)
  if ("mixed_effects" %in% engines && design$type %in% c("paired", "repeated") && !base::nzchar(mixed_formula)) {
    base::stop("This older configuration lacks a mixed-model formula. Stage and approve a new configuration.", call. = FALSE)
  }
  if (base::nzchar(mixed_formula)) design$mixed_formula_text <- mixed_formula
  design$contrast_strings <- ps_character_vector(final_config$design$contrasts)
  design$contrasts <- build_contrast_matrix(design$contrast_strings, design)
  design$diagnostics <- diagnose_design(design, analysis_assay(analyzed), contrasts = design$contrasts)
  if (base::any(design$diagnostics$report$severity == "error")) {
    base::stop("The approved sample set produces an invalid design; review the design before running.", call. = FALSE)
  }
  input_matrix <- analysis_assay(analyzed)
  filtering <- list()
  if (base::isTRUE(final_config$filtering$applied)) {
    filtering <- ps_filter_by_detection(input_matrix, analyzed$sample_data,
      rule = ps_scalar_character(final_config$filtering$rule),
      overall_min = final_config$filtering$overall_min %||% 0.20,
      group_min = final_config$filtering$group_min %||% 0.70,
      group_var = ps_scalar_character(final_config$filtering$group_variable, group_var))
    filtering$filtered_matrix <- filtering$matrix
    filtering$matrix <- NULL
    input_matrix <- filtering$filtered_matrix
  }
  if (base::nrow(input_matrix) < 2L) base::stop("Fewer than two features remain after filtering.", call. = FALSE)
  normalization <- list(
    selected_method = ps_scalar_character(final_config$normalization$selected_method),
    group_var = ps_scalar_character(final_config$normalization$group_variable, group_var),
    batch_var = ps_scalar_character(final_config$normalization$batch_variable, "batch"),
    reference_samples = ps_character_vector(final_config$normalization$reference_samples))
  normalization$selected_matrix <- normalize_proteomics(input_matrix,
    normalization$selected_method, analyzed$sample_data, normalization$group_var,
    normalization$batch_var, normalization$reference_samples)
  missing <- list(selected_method = ps_scalar_character(final_config$missing_data$selected_method),
                  seed = base::as.integer(final_config$missing_data$random_seed),
                  no_imputation_matrix = normalization$selected_matrix)
  if (identical(missing$selected_method, "minprob") &&
      !identical(final_config$missing_data$minprob_implementation, "imputeLCMD::impute.MinProb")) {
    stop("This configuration does not identify canonical MinProb. Rerun missing-data handling in v1.0.0 and approve a new configuration; historical results cannot be silently replayed with a different imputer.", call. = FALSE)
  }
  missing$minprob_q <- final_config$missing_data$minprob_q %||% 0.01
  missing$minprob_tune_sigma <- final_config$missing_data$minprob_tune_sigma %||% 1
  missing$selected_matrix <- impute_proteomics(normalization$selected_matrix,
    method = missing$selected_method, seed = missing$seed,
    minprob_q = missing$minprob_q, minprob_tune_sigma = missing$minprob_tune_sigma)
  if (base::nrow(missing$selected_matrix) < 2L) base::stop("Fewer than two features remain after missing-data handling.", call. = FALSE)
  result <- run_differential(missing$selected_matrix, design, design$contrasts, engines,
    fdr = final_config$differential$fdr_threshold,
    fold_change = final_config$differential$absolute_log2fc_threshold,
    confidence = final_config$differential$confidence_level,
    engine_matrices = list(proDA = normalization$selected_matrix,
      MSstats = normalization$selected_matrix, msqrob2 = normalization$selected_matrix),
    workers = workers)
  if (base::length(result$errors)) {
    base::stop(base::paste("Approved analysis failed:", base::paste(
      base::paste(base::names(result$errors), base::unlist(result$errors), sep = ": "),
      collapse = "; ")), call. = FALSE)
  }
  receipt <- list(config_checksum_md5 = final_config$lock_checksum_md5,
    input_fingerprint_md5 = fingerprint,
    result_checksum_md5 = ps_object_md5(result$results),
    normalized_matrix_md5 = ps_object_md5(normalization$selected_matrix),
    downstream_matrix_md5 = ps_object_md5(missing$selected_matrix),
    samples = sample_ids, completed_at = base::format(base::Sys.time(), tz = "UTC", usetz = TRUE),
    proteoscope_version = ps_proteoscope_version())
  differential <- list(result = result, engines = engines,
    contrast_strings = design$contrast_strings, execution = receipt,
    final_sample_qc = compute_sample_qc(normalization$selected_matrix, analyzed$sample_data,
      analyzed$feature_data[base::match(base::rownames(normalization$selected_matrix),
                                      analyzed$feature_data$feature_id), , drop = FALSE], group_var))
  list(data = analyzed, design = design, filtering = filtering,
       normalization = normalization, missing = missing, differential = differential,
       input_fingerprint = fingerprint, final_config = final_config)
}

ps_final_state_current <- function(state, data, final_config) {
  !base::is.null(state$differential$execution) &&
    base::identical(state$input_fingerprint, ps_analysis_input_fingerprint(data)) &&
    base::identical(state$final_config$lock_checksum_md5, final_config$lock_checksum_md5)
}

ps_export_states <- function(rv) {
  final <- rv$ai_workflow$final_analysis
  if (!base::is.null(final)) {
    if (!ps_final_state_current(final, rv$data, rv$ai_workflow$final_config)) {
      base::stop("The imported data changed after the approved run. Run the approved analysis again before exporting.", call. = FALSE)
    }
    return(final)
  }
  list(data = rv$data, design = rv$design %||% list(), filtering = rv$filtering %||% list(),
       normalization = rv$normalization %||% list(), missing = rv$missing %||% list(),
       differential = rv$differential %||% list())
}

ps_native_export_snapshot <- function(rv) {
  state <- ps_export_states(rv)
  data <- state$data
  state$data <- NULL
  data$analysis_state <- state
  data$analysis_state$ai_workflow <- rv$ai_workflow
  data$analysis_state$ai_workflow$final_analysis <- NULL
  data$provenance$events <- base::c(data$provenance$events %||% list(), rv$analysis_events %||% list())
  data
}

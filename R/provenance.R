# =============================================================================
# File: provenance.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Reproducible bundles, checksums, reports, and export provenance.
# =============================================================================

ps_write_json <- function(x, path) {
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    jsonlite::write_json(
      x,
      path,
      pretty = TRUE,
      auto_unbox = TRUE,
      null = "null",
      na = "null"
    )
  } else {
    lines <- c(
      "{",
      '  "warning": "Install jsonlite for a complete machine-readable parameter export",',
      paste0(
        '  "generated": "',
        format(Sys.time(), tz = "UTC", usetz = TRUE),
        '"'
      ),
      "}"
    )
    writeLines(lines, path, useBytes = TRUE)
  }
}

ps_write_bundle_csv <- function(data, path, unavailable_message = "Not available for this analysis.") {
  if (is.null(data)) {
    data <- data.frame(
      status = "not_available",
      message = unavailable_message,
      stringsAsFactors = FALSE
    )
  } else {
    data <- as.data.frame(data, stringsAsFactors = FALSE, check.names = FALSE)
    if (ncol(data) == 0L || nrow(data) == 0L) {
      data <- data.frame(
        status = "not_available",
        message = unavailable_message,
        stringsAsFactors = FALSE
      )
    }
  }
  utils::write.csv(data, path, row.names = FALSE, na = "")
  invisible(path)
}

ps_write_bundle_matrix <- function(matrix, path, unavailable_message = "Matrix was not generated.") {
  if (is.null(matrix)) {
    return(ps_write_bundle_csv(NULL, path, unavailable_message))
  }
  matrix <- as.matrix(matrix)
  table <- data.frame(
    feature_id = rownames(matrix) %||% paste0("feature_", seq_len(nrow(matrix))),
    as.data.frame(matrix, check.names = FALSE),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  ps_write_bundle_csv(table, path, unavailable_message)
}

ps_deparse_one <- function(x) {
  paste(deparse(x, width.cutoff = 500L), collapse = "")
}

ps_reproduction_script <- function(data,
                                   design,
                                   normalization,
                                   missing,
                                   differential,
                                   filtering = list()) {
  normalization_method <- normalization$selected_method %||% "none"
  missing_method <- missing$selected_method %||% "none"
  missing_seed <- as.integer(missing$seed %||% 1701L)
  engines <- differential$engines %||% character()
  contrast_strings <- design$contrast_strings %||%
    differential$contrast_strings %||%
    character()
  group_var <- design$group_var %||% "group"
  normalization_group <- normalization$group_var %||% group_var
  normalization_batch <- normalization$batch_var %||% ""
  reference_samples <- normalization$reference_samples %||% character()
  thresholds <- differential$result$thresholds %||% list(
    fdr = 0.05,
    fold_change = 0.5,
    confidence = 0.95
  )

  c(
    "# Reproduce the ProteoScopeR analysis",
    "# Run with: Rscript reproduce_analysis.R",
    "",
    "locate_bundle_dir <- function() {",
    "  arguments <- commandArgs(trailingOnly = FALSE)",
    "  file_argument <- grep(\"^--file=\", arguments, value = TRUE)",
    "  if (length(file_argument) > 0L) {",
    "    script <- sub(\"^--file=\", \"\", file_argument[1L])",
    "    return(dirname(normalizePath(script, mustWork = FALSE)))",
    "  }",
    "  frames <- sys.frames()",
    "  source_files <- vapply(frames, function(frame) {",
    "    value <- frame$ofile",
    "    if (is.null(value) || length(value) == 0L) \"\" else as.character(value)[1L]",
    "  }, character(1))",
    "  source_files <- source_files[nzchar(source_files)]",
    "  if (length(source_files) > 0L) {",
    "    return(dirname(normalizePath(source_files[length(source_files)], mustWork = FALSE)))",
    "  }",
    "  normalizePath(getwd(), mustWork = TRUE)",
    "}",
    "",
    "bundle_dir <- locate_bundle_dir()",
    "bundle_file <- function(name) file.path(bundle_dir, name)",
    "",
    "if (!requireNamespace(\"ProteoScopeR\", quietly = TRUE)) {",
    "  stop(",
    "    \"Install ProteoScopeR 1.0.0 or newer before running this script.\",",
    "    call. = FALSE",
    "  )",
    "}",
    "",
    "state <- readRDS(bundle_file(\"ProteoScopeR_analysis_state.rds\"))",
    "recorded <- utils::read.csv(bundle_file(\"package_versions.csv\"), stringsAsFactors = FALSE)",
    "expected <- recorded$version[match(\"ProteoScopeR\", recorded$package)]",
    "if (length(expected) != 1L || is.na(expected) || as.character(utils::packageVersion(\"ProteoScopeR\")) != expected)",
    "  stop(\"ProteoScopeR version differs from this bundle. Use the recorded version; old minprob outputs must not be silently recomputed with canonical MinProb.\")",
    "data <- state$data",
    "design <- state$design",
    "stopifnot(inherits(data, \"ProteoScopeData\"))",
    "",
    "analysis_input <- ProteoScopeR::analysis_assay(data)",
    "retention <- utils::read.csv(",
    "  bundle_file(\"filter_retention.csv\"),",
    "  stringsAsFactors = FALSE,",
    "  check.names = FALSE",
    ")",
    "if (all(c(\"feature_id\", \"retained\") %in% names(retention))) {",
    "  retained <- as.logical(retention$retained)",
    "  retained_ids <- as.character(retention$feature_id[!is.na(retained) & retained])",
    "  missing_ids <- setdiff(retained_ids, rownames(analysis_input))",
    "  if (length(missing_ids) > 0L) {",
    "    stop(\"Filtering metadata contains feature IDs absent from the cleaned assay.\")",
    "  }",
    "  analysis_input <- analysis_input[retained_ids, , drop = FALSE]",
    "}",
    "",
    "normalized <- ProteoScopeR::normalize_proteomics(",
    "  analysis_input,",
    paste0("  method = ", ps_deparse_one(normalization_method), ","),
    "  sample_data = data$sample_data,",
    paste0("  group_var = ", ps_deparse_one(normalization_group), ","),
    paste0("  batch_var = ", ps_deparse_one(normalization_batch), ","),
    paste0("  reference_samples = ", ps_deparse_one(reference_samples)),
    ")",
    "analysis_matrix <- ProteoScopeR::impute_proteomics(",
    "  normalized,",
    paste0(
      "  method = ",
      ps_deparse_one(missing_method),
      ", seed = ",
      missing_seed,
      "L, minprob_q = ", ps_deparse_one(missing$minprob_q %||% attr(missing$selected_matrix, "imputation_parameters")$q %||% 0.01),
      ", minprob_tune_sigma = ", ps_deparse_one(missing$minprob_tune_sigma %||% attr(missing$selected_matrix, "imputation_parameters")$tune.sigma %||% 1)
    ),
    ")",
    "",
    "write_matrix <- function(matrix, filename) {",
    "  table <- data.frame(",
    "    feature_id = rownames(matrix),",
    "    as.data.frame(matrix, check.names = FALSE),",
    "    check.names = FALSE",
    "  )",
    "  utils::write.csv(table, bundle_file(filename), row.names = FALSE, na = \"\")",
    "}",
    "write_matrix(normalized, \"reproduced_normalized_assay.csv\")",
    "write_matrix(analysis_matrix, \"reproduced_downstream_assay.csv\")",
    "",
    paste0("contrast_strings <- ", ps_deparse_one(contrast_strings)),
    "contrast_matrix <- design$contrasts",
    "if (is.null(contrast_matrix) && length(contrast_strings) > 0L && !is.null(design$matrix)) {",
    "  contrast_matrix <- ProteoScopeR::build_contrast_matrix(contrast_strings, design)",
    "}",
    paste0("engines <- ", ps_deparse_one(engines)),
    "if (length(engines) == 0L || is.null(design$matrix) || is.null(contrast_matrix)) {",
    "  message(\"Preprocessing was reproduced. Differential analysis was not present in the saved workflow.\")",
    "} else {",
    "  result <- ProteoScopeR::run_differential(",
    "    matrix = analysis_matrix,",
    "    design = design,",
    "    contrasts = contrast_matrix,",
    "    engines = engines,",
    paste0("    fdr = ", ps_deparse_one(thresholds$fdr %||% 0.05), ","),
    paste0(
      "    fold_change = ",
      ps_deparse_one(thresholds$fold_change %||% 0.5),
      ","
    ),
    paste0(
      "    confidence = ",
      ps_deparse_one(thresholds$confidence %||% 0.95),
      ","
    ),
    "    engine_matrices = list(",
    "      proDA = normalized,",
    "      MSstats = normalized,",
    "      msqrob2 = normalized",
    "    )",
    "  )",
    "  utils::write.csv(",
    "    result$results,",
    "    bundle_file(\"reproduced_differential_results.csv\"),",
    "    row.names = FALSE",
    "  )",
    "  utils::write.csv(",
    "    result$consensus,",
    "    bundle_file(\"reproduced_consensus_results.csv\"),",
    "    row.names = FALSE",
    "  )",
    "  if (length(result$errors) > 0L) {",
    "    error_table <- data.frame(",
    "      engine = names(result$errors),",
    "      message = unlist(result$errors, use.names = FALSE),",
    "      stringsAsFactors = FALSE",
    "    )",
    "    utils::write.csv(",
    "      error_table,",
    "      bundle_file(\"reproduced_engine_messages.csv\"),",
    "      row.names = FALSE",
    "    )",
    "    stop(\"One or more engines failed; see reproduced_engine_messages.csv.\")",
    "  }",
    "  if (!setequal(unique(result$results$engine), engines)) stop(\"Reproduced results are missing an approved engine.\")",
    "  expected_results <- state$differential$result$results",
    "  key <- function(x) paste(x$engine, x$contrast, x$feature_id, sep = \"::\")",
    "  if (anyDuplicated(key(result$results)) || !setequal(key(result$results), key(expected_results))) stop(\"Result keys differ from the saved analysis.\")",
    "  actual <- result$results[match(key(expected_results), key(result$results)), , drop = FALSE]",
    "  for (field in c(\"estimate\", \"p_value\", \"adj_p_value\")) {",
    "    if (!isTRUE(all.equal(actual[[field]], expected_results[[field]], tolerance = 1e-7, check.attributes = FALSE)))",
    "      stop(paste(\"Reproduced field differs beyond tolerance 1e-7:\", field))",
    "  }",
    "  message(\"Result keys and numerical results agree with the saved analysis (tolerance 1e-7).\")",
    "}",
    "utils::capture.output(",
    "  utils::sessionInfo(),",
    "  file = bundle_file(\"reproduced_sessionInfo.txt\")",
    ")",
    "message(\"Reproduction finished in: \", bundle_dir)"
  )
}

ps_analysis_report_rmd <- function() {
  c(
    "---",
    "title: \"ProteoScopeR analysis report\"",
    "output: html_document",
    "params:",
    "  bundle_dir: \".\"",
    "---",
    "",
    "```{r setup, include=FALSE}",
    "knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)",
    "bundle_dir <- normalizePath(params$bundle_dir, mustWork = TRUE)",
    "read_bundle_csv <- function(filename) {",
    "  path <- file.path(bundle_dir, filename)",
    "  if (!file.exists(path) || is.na(file.info(path)$size) || file.info(path)$size == 0L) {",
    "    return(data.frame(status = \"not_available\", message = paste(filename, \"is absent\")))",
    "  }",
    "  tryCatch(",
    "    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),",
    "    error = function(error) data.frame(",
    "      status = \"read_error\",",
    "      message = conditionMessage(error),",
    "      stringsAsFactors = FALSE",
    "    )",
    "  )",
    "}",
    "```",
    "",
    "## Input and design",
    "",
    "```{r}",
    "knitr::kable(read_bundle_csv(\"input_validation.csv\"))",
    "knitr::kable(read_bundle_csv(\"sample_metadata.csv\"))",
    "knitr::kable(read_bundle_csv(\"design_diagnostics.csv\"))",
    "```",
    "",
    "## Protein detection filtering",
    "",
    "```{r}",
    "knitr::kable(read_bundle_csv(\"filtering_summary.csv\"))",
    "```",
    "",
    "## Normalization and missing-data sensitivity",
    "",
    "```{r}",
    "knitr::kable(read_bundle_csv(\"normalization_comparison.csv\"))",
    "knitr::kable(read_bundle_csv(\"missingness_sensitivity.csv\"))",
    "```",
    "",
    "## Differential abundance",
    "",
    "```{r}",
    "results <- read_bundle_csv(\"differential_results.csv\")",
    "knitr::kable(utils::head(results, 30L))",
    "```",
    "",
    "## Session information",
    "",
    "```{r}",
    "session_path <- file.path(bundle_dir, \"sessionInfo.txt\")",
    "if (file.exists(session_path)) {",
    "  cat(readLines(session_path, warn = FALSE), sep = \"\\n\")",
    "}",
    "```"
  )
}

ps_render_report_script <- function() {
  c(
    "# Render analysis_report.Rmd from anywhere.",
    "arguments <- commandArgs(trailingOnly = FALSE)",
    "file_argument <- grep(\"^--file=\", arguments, value = TRUE)",
    "bundle_dir <- if (length(file_argument) > 0L) {",
    "  dirname(normalizePath(sub(\"^--file=\", \"\", file_argument[1L]), mustWork = FALSE))",
    "} else {",
    "  normalizePath(getwd(), mustWork = TRUE)",
    "}",
    "if (!requireNamespace(\"rmarkdown\", quietly = TRUE)) {",
    "  stop(\"Install rmarkdown before rendering the report.\", call. = FALSE)",
    "}",
    "rmarkdown::render(",
    "  input = file.path(bundle_dir, \"analysis_report.Rmd\"),",
    "  output_file = file.path(bundle_dir, \"analysis_report.html\"),",
    "  params = list(bundle_dir = bundle_dir),",
    "  envir = new.env(parent = globalenv())",
    ")"
  )
}

ps_verify_checksums_script <- function() {
  c(
    "# Verify the files included in the downloaded bundle.",
    "arguments <- commandArgs(trailingOnly = FALSE)",
    "file_argument <- grep(\"^--file=\", arguments, value = TRUE)",
    "bundle_dir <- if (length(file_argument) > 0L) {",
    "  dirname(normalizePath(sub(\"^--file=\", \"\", file_argument[1L]), mustWork = FALSE))",
    "} else {",
    "  normalizePath(getwd(), mustWork = TRUE)",
    "}",
    "checks <- utils::read.csv(",
    "  file.path(bundle_dir, \"checksums.csv\"),",
    "  stringsAsFactors = FALSE",
    ")",
    "paths <- file.path(bundle_dir, checks$file)",
    "actual <- unname(tools::md5sum(paths))",
    "valid <- !is.na(actual) & identical(length(actual), nrow(checks)) & actual == checks$md5",
    "report <- data.frame(file = checks$file, expected = checks$md5, actual = actual, valid = valid)",
    "print(report, row.names = FALSE)",
    "if (!all(valid)) stop(\"One or more bundle files failed checksum verification.\")",
    "message(\"All bundle checksums passed.\")"
  )
}

ps_bundle_readme <- function() {
  c(
    "ProteoScopeR reproducible analysis bundle",
    "==========================================",
    "",
    "1. Unzip the complete archive into one directory.",
    "2. Install ProteoScopeR version 1.0.0 or newer.",
    "3. Verify the archive: Rscript verify_checksums.R",
    "4. Re-run the analysis: Rscript reproduce_analysis.R",
    "5. Optional HTML report: Rscript render_report.R",
    "",
    "The bundle contains the cleaned, filtered, normalized, pre-imputation,",
    "and selected downstream matrices when those stages were run. Downloaded",
    "CSV/RDS data retain full precision; the app's decimal setting affects",
    "display only.",
    "",
    "Optional statistical engines must be installed to reproduce their results.",
    "Any unavailable engine is recorded in reproduced_engine_messages.csv."
  )
}

ps_xomics_match_column <- function(data, candidates) {
  if (is.null(data) || ncol(data) == 0L) {
    return(NULL)
  }
  actual <- names(data)
  index <- match(tolower(candidates), tolower(actual))
  index <- index[!is.na(index)]
  if (length(index) == 0L) NULL else actual[index[1L]]
}

ps_xomics_annotation <- function(data, feature_ids) {
  feature_data <- as.data.frame(
    data$feature_data,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  feature_index <- match(feature_ids, as.character(feature_data$feature_id))
  if (anyNA(feature_index)) {
    stop(
      "xOmicsShiny export could not align all assay features to feature metadata.",
      call. = FALSE
    )
  }
  feature_data <- feature_data[feature_index, , drop = FALSE]

  gene_column <- ps_xomics_match_column(
    feature_data,
    c(
      "Gene.Name", "gene_name", "gene", "genes", "gene_symbol",
      "gene symbol", "gene names"
    )
  )
  protein_column <- ps_xomics_match_column(
    feature_data,
    c(
      "Protein.ID", "protein_id", "protein ids", "majority protein ids",
      "leading razor protein", "original_feature_id", "full_feature_id",
      "protein", "accession"
    )
  )

  gene_name <- if (is.null(gene_column)) {
    feature_ids
  } else {
    as.character(feature_data[[gene_column]])
  }
  protein_id <- if (is.null(protein_column)) {
    feature_ids
  } else {
    as.character(feature_data[[protein_column]])
  }
  gene_name[is.na(gene_name) | !nzchar(trimws(gene_name))] <-
    feature_ids[is.na(gene_name) | !nzchar(trimws(gene_name))]
  protein_id[is.na(protein_id) | !nzchar(trimws(protein_id))] <-
    feature_ids[is.na(protein_id) | !nzchar(trimws(protein_id))]

  canonical <- data.frame(
    UniqueID = feature_ids,
    Gene.Name = gene_name,
    Protein.ID = protein_id,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  extra_names <- setdiff(
    names(feature_data),
    c("UniqueID", "Gene.Name", "Protein.ID")
  )
  cbind(
    canonical,
    feature_data[extra_names]
  )
}

ps_xomics_metadata <- function(data, design, sample_ids) {
  metadata <- design$sample_data %||% data$sample_data
  metadata <- as.data.frame(
    metadata,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  id_column <- ps_xomics_match_column(
    metadata,
    c("sample_id", "sampleid", "SampleID", "sample")
  )
  if (is.null(id_column)) {
    stop(
      "xOmicsShiny export requires a sample ID column in sample metadata.",
      call. = FALSE
    )
  }
  sample_index <- match(sample_ids, as.character(metadata[[id_column]]))
  if (anyNA(sample_index)) {
    stop(
      "xOmicsShiny export could not align all assay samples to sample metadata.",
      call. = FALSE
    )
  }
  metadata <- metadata[sample_index, , drop = FALSE]
  metadata$sampleid <- sample_ids

  group_var <- design$group_var %||% "group"
  group_column <- ps_xomics_match_column(
    metadata,
    unique(c(group_var, "group", "Group", "condition", "Condition"))
  )
  metadata$group <- if (is.null(group_column)) {
    rep("Unassigned", length(sample_ids))
  } else {
    as.character(metadata[[group_column]])
  }
  metadata$group[
    is.na(metadata$group) | !nzchar(trimws(metadata$group))
  ] <- "Unassigned"

  remove_names <- unique(c(id_column, "sample_id", "SampleID"))
  metadata <- metadata[c(
    "sampleid",
    "group",
    setdiff(names(metadata), c("sampleid", "group", remove_names))
  )]
  rownames(metadata) <- metadata$sampleid
  metadata
}

ps_xomics_test_names <- function(contrast, engine) {
  contrast <- trimws(as.character(contrast))
  test <- gsub("\\s+[vV][sS]\\s+", "vs", contrast)
  test <- gsub("\\s*-\\s*", "vs", test)
  engine <- as.character(engine)
  if (length(unique(engine)) > 1L) {
    test <- paste(test, as.character(engine), sep = "_")
  }
  key <- paste(contrast, engine, sep = "\r")
  first <- !duplicated(key)
  unique_test <- make.unique(test[first])
  unique_test[match(key, key[first])]
}

ps_xomics_results <- function(differential, feature_ids) {
  results <- differential$result$results
  if (is.null(results) || nrow(results) == 0L) {
    return(data.frame(
      UniqueID = feature_ids,
      test = "not_run",
      logFC = NA_real_,
      LIMMA.SE = NA_real_,
      P.Value = NA_real_,
      Adj.P.Value = NA_real_,
      Engine = NA_character_,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  results <- as.data.frame(
    results,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required <- c(
    "feature_id", "contrast", "engine", "estimate",
    "std_error", "p_value", "adj_p_value"
  )
  missing_columns <- setdiff(required, names(results))
  if (length(missing_columns) > 0L) {
    stop(
      "Differential results cannot be converted to xOmicsShiny; missing: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  results <- results[
    as.character(results$feature_id) %in% feature_ids,
    ,
    drop = FALSE
  ]
  if (nrow(results) == 0L) {
    return(data.frame(
      UniqueID = feature_ids,
      test = "not_run",
      logFC = NA_real_,
      LIMMA.SE = NA_real_,
      P.Value = NA_real_,
      Adj.P.Value = NA_real_,
      Engine = NA_character_,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ))
  }
  data.frame(
    UniqueID = as.character(results$feature_id),
    test = ps_xomics_test_names(results$contrast, results$engine),
    logFC = ps_numeric(results$estimate),
    LIMMA.SE = ps_numeric(results$std_error),
    P.Value = ps_numeric(results$p_value),
    Adj.P.Value = ps_numeric(results$adj_p_value),
    Engine = as.character(results$engine),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

ps_xomics_group_summary <- function(matrix, metadata) {
  groups <- unique(as.character(metadata$group))
  output <- data.frame(
    UniqueID = rownames(matrix),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  for (group in groups) {
    sample_ids <- metadata$sampleid[metadata$group == group]
    values <- matrix[, sample_ids, drop = FALSE]
    safe_group <- ps_safe_filename(group, fallback = "Unassigned")
    output[[paste0(safe_group, "_Mean")]] <- apply(
      values,
      1L,
      ps_safe_mean
    )
    output[[paste0(safe_group, "_sd")]] <- apply(
      values,
      1L,
      ps_safe_sd
    )
  }
  output
}

ps_xomics_wide_results <- function(results_long) {
  output <- data.frame(
    UniqueID = unique(as.character(results_long$UniqueID)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  tests <- unique(as.character(results_long$test))
  for (test in tests) {
    selected <- results_long[results_long$test == test, , drop = FALSE]
    selected <- selected[!duplicated(selected$UniqueID), , drop = FALSE]
    index <- match(output$UniqueID, selected$UniqueID)
    safe_test <- ps_safe_filename(test, fallback = "comparison")
    output[[paste0(safe_test, "_logFC")]] <- selected$logFC[index]
    output[[paste0(safe_test, "_LIMMA.SE")]] <- selected$LIMMA.SE[index]
    output[[paste0(safe_test, "_LIMMA.P.value")]] <- selected$P.Value[index]
    output[[paste0(safe_test, "_LIMMA.Adj.P.value")]] <-
      selected$Adj.P.Value[index]
  }
  output
}

ps_xomics_objects <- function(data,
                              design = list(),
                              normalization = list(),
                              missing = list(),
                              differential = list(),
                              filtering = list(),
                              zero_nonfinite = FALSE) {
  stopifnot(inherits(data, "ProteoScopeData"))
  analysis_matrix <- missing$selected_matrix %||%
    normalization$selected_matrix %||%
    filtering$filtered_matrix %||%
    analysis_assay(data)
  analysis_matrix <- as.matrix(analysis_matrix)
  storage.mode(analysis_matrix) <- "double"
  if (nrow(analysis_matrix) == 0L || ncol(analysis_matrix) == 0L) {
    stop("The selected downstream assay is empty.", call. = FALSE)
  }
  feature_ids <- rownames(analysis_matrix)
  sample_ids <- colnames(analysis_matrix)
  if (is.null(feature_ids) || is.null(sample_ids)) {
    stop(
      "xOmicsShiny export requires feature and sample names.",
      call. = FALSE
    )
  }

  MetaData <- ps_xomics_metadata(data, design, sample_ids)
  attr(MetaData, "zero_nonfinite") <- isTRUE(zero_nonfinite)
  ProteinGeneName <- ps_xomics_annotation(data, feature_ids)

  data_wide <- as.data.frame(
    analysis_matrix,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  data_wide[] <- lapply(data_wide, function(values) {
    values <- ps_numeric(values)
    if (isTRUE(zero_nonfinite)) values[!is.finite(values)] <- 0
    values
  })
  rownames(data_wide) <- feature_ids

  raw_matrix <- as.matrix(data$assay)
  raw_feature_index <- match(feature_ids, rownames(raw_matrix))
  raw_sample_index <- match(sample_ids, colnames(raw_matrix))
  if (anyNA(raw_feature_index) || anyNA(raw_sample_index)) {
    stop(
      "The selected downstream assay is not a subset of the cleaned assay.",
      call. = FALSE
    )
  }
  raw_matrix <- raw_matrix[
    raw_feature_index,
    raw_sample_index,
    drop = FALSE
  ]
  long_feature_id <- rep(feature_ids, times = length(sample_ids))
  long_sample_id <- rep(sample_ids, each = length(feature_ids))
  data_long <- data.frame(
    UniqueID = long_feature_id,
    sampleid = long_sample_id,
    group = MetaData$group[match(long_sample_id, MetaData$sampleid)],
    rawexpr = as.numeric(raw_matrix),
    expr = as.numeric(as.matrix(data_wide)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  results_long <- ps_xomics_results(differential, feature_ids)
  group_summary <- ps_xomics_group_summary(
    as.matrix(data_wide),
    MetaData
  )
  wide_results <- ps_xomics_wide_results(results_long)
  data_results <- merge(
    ProteinGeneName,
    group_summary,
    by = "UniqueID",
    all.x = TRUE,
    sort = FALSE
  )
  data_results <- merge(
    data_results,
    wide_results,
    by = "UniqueID",
    all.x = TRUE,
    sort = FALSE
  )
  data_results <- data_results[
    match(feature_ids, data_results$UniqueID),
    ,
    drop = FALSE
  ]

  list(
    MetaData = MetaData,
    ProteinGeneName = ProteinGeneName,
    data_long = data_long,
    data_wide = data_wide,
    results_long = results_long,
    data_results = data_results
  )
}

export_xomics_rdata <- function(data,
                                design = list(),
                                normalization = list(),
                                missing = list(),
                                differential = list(),
                                filtering = list(),
                                output_file = tempfile(fileext = ".RData"),
                                zero_nonfinite = FALSE) {
  objects <- ps_xomics_objects(
    data = data,
    design = design,
    normalization = normalization,
    missing = missing,
    differential = differential,
    filtering = filtering,
    zero_nonfinite = zero_nonfinite
  )
  output_file <- ps_output_path(output_file)
  output_dir <- dirname(output_file)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  export_environment <- list2env(objects, parent = emptyenv())
  save(
    list = names(objects),
    file = output_file,
    envir = export_environment,
    version = 3,
    compress = TRUE
  )
  if (!file.exists(output_file) || is.na(file.info(output_file)$size) ||
      file.info(output_file)$size == 0L) {
    stop("The xOmicsShiny RData file was not created.", call. = FALSE)
  }
  normalizePath(output_file, mustWork = TRUE)
}

#' Export a reproducible analysis bundle
#'
#' @param data `ProteoScopeData` object.
#' @param design Design configuration.
#' @param normalization Normalization comparison/selection state.
#' @param missing Missing-data comparison/selection state.
#' @param differential Differential-analysis state.
#' @param output_file Destination ZIP file.
#' @param filtering Protein detection-filter state.
#' @param display_digits Display precision selected in the application.
#' @return Path to the created and verified ZIP archive.
#' @param final_config Optional locked configuration for an approved run.
#' @export
export_analysis_bundle <- function(data,
                                   design = list(),
                                   normalization = list(),
                                   missing = list(),
                                   differential = list(),
                                   output_file = tempfile(
                                     "ProteoScopeR_analysis_",
                                     fileext = ".zip"
                                   ),
                                   filtering = list(),
                                   display_digits = 3L,
                                   final_config = NULL) {
  stopifnot(inherits(data, "ProteoScopeData"))
  output_file <- ps_output_path(output_file)
  bundle_dir <- tempfile("ProteoScopeR_bundle_")
  dir.create(bundle_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(bundle_dir, recursive = TRUE, force = TRUE), add = TRUE)

  cleaned_matrix <- data$assay
  analysis_matrix <- analysis_assay(data)
  filtered_matrix <- filtering$filtered_matrix %||% analysis_matrix
  normalized_matrix <- normalization$selected_matrix
  no_imputation_matrix <- missing$no_imputation_matrix %||% normalized_matrix
  downstream_matrix <- missing$selected_matrix %||%
    normalization$selected_matrix %||%
    filtering$filtered_matrix %||%
    analysis_matrix

  ps_write_bundle_matrix(
    cleaned_matrix,
    file.path(bundle_dir, "cleaned_assay.csv")
  )
  ps_write_bundle_csv(
    data$sample_data,
    file.path(bundle_dir, "sample_metadata.csv")
  )
  ps_write_bundle_csv(
    data$feature_data,
    file.path(bundle_dir, "feature_metadata.csv")
  )
  ps_write_bundle_csv(
    data$source$validation %||% validate_proteomics_data(data)$report,
    file.path(bundle_dir, "input_validation.csv")
  )

  ps_write_bundle_csv(
    if (!is.null(design$matrix)) {
      data.frame(
        sample_id = rownames(design$matrix),
        as.data.frame(design$matrix, check.names = FALSE),
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    },
    file.path(bundle_dir, "design_matrix.csv"),
    "Experimental design was not built."
  )
  ps_write_bundle_csv(
    design$diagnostics$report,
    file.path(bundle_dir, "design_diagnostics.csv"),
    "Experimental-design diagnostics were not run."
  )
  ps_write_bundle_csv(
    if (!is.null(design$contrasts)) {
      data.frame(
        coefficient = rownames(design$contrasts),
        as.data.frame(design$contrasts, check.names = FALSE),
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    },
    file.path(bundle_dir, "contrast_matrix.csv"),
    "No contrast matrix was built."
  )

  retention <- data.frame(
    feature_id = rownames(analysis_matrix),
    retained = rownames(analysis_matrix) %in% rownames(filtered_matrix),
    stringsAsFactors = FALSE
  )
  ps_write_bundle_csv(
    retention,
    file.path(bundle_dir, "filter_retention.csv")
  )
  ps_write_bundle_csv(
    filtering$summary,
    file.path(bundle_dir, "filtering_summary.csv"),
    "No protein detection filter was applied."
  )
  ps_write_bundle_csv(
    filtering$feature_metrics,
    file.path(bundle_dir, "filtering_feature_metrics.csv"),
    "No protein detection filter was applied."
  )
  ps_write_bundle_csv(
    if (!is.null(filtering$group_detection_rates)) {
      data.frame(
        feature_id = rownames(filtering$group_detection_rates),
        as.data.frame(filtering$group_detection_rates, check.names = FALSE),
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    },
    file.path(bundle_dir, "filtering_group_detection_rates.csv"),
    "Within-group detection rates were not calculated."
  )
  ps_write_bundle_matrix(
    filtered_matrix,
    file.path(bundle_dir, "filtered_assay.csv")
  )

  ps_write_bundle_matrix(
    normalized_matrix,
    file.path(bundle_dir, "normalized_assay.csv"),
    "A normalization method was not applied."
  )
  ps_write_bundle_matrix(
    no_imputation_matrix,
    file.path(bundle_dir, "pre_imputation_assay.csv"),
    "A normalized pre-imputation matrix was not generated."
  )
  ps_write_bundle_matrix(
    downstream_matrix,
    file.path(bundle_dir, "downstream_assay.csv")
  )
  ps_write_bundle_csv(
    normalization$comparison$metrics,
    file.path(bundle_dir, "normalization_comparison.csv"),
    "Normalization comparison was not run."
  )
  ps_write_bundle_csv(
    missing$comparison$metrics,
    file.path(bundle_dir, "missingness_sensitivity.csv"),
    "Missing-data sensitivity analysis was not run."
  )
  ps_write_bundle_csv(
    missing$diagnostics$mechanism_summary,
    file.path(bundle_dir, "missingness_diagnostics.csv"),
    "Missingness diagnostics were not run."
  )

  ps_write_bundle_csv(
    differential$result$results,
    file.path(bundle_dir, "differential_results.csv"),
    "Differential analysis was not run."
  )
  ps_write_bundle_csv(
    differential$result$consensus,
    file.path(bundle_dir, "consensus_results.csv"),
    "Multi-engine consensus results are not available."
  )
  ps_write_bundle_csv(
    differential$result$agreement,
    file.path(bundle_dir, "method_agreement.csv"),
    "Method-agreement results are not available."
  )
  ps_write_bundle_csv(
    differential$result$engine_comparison,
    file.path(bundle_dir, "statistical_engine_comparison.csv"),
    "Statistical-engine threshold counts are not available."
  )
  engine_errors <- differential$result$errors %||% list()
  ps_write_bundle_csv(
    if (length(engine_errors) > 0L) {
      data.frame(
        engine = names(engine_errors),
        message = unlist(engine_errors, use.names = FALSE),
        stringsAsFactors = FALSE
      )
    } else {
      NULL
    },
    file.path(bundle_dir, "engine_messages.csv"),
    "No top-level differential-engine errors were recorded."
  )

  parameters <- list(
    generated = format(Sys.time(), tz = "UTC", usetz = TRUE),
    package_version = ps_proteoscope_version(),
    display_digits = ps_display_digits(display_digits),
    input_source = data$source,
    design = list(
      type = design$type %||% NULL,
      group_var = design$group_var %||% NULL,
      subject_var = design$subject_var %||% NULL,
      fixed_effects = design$fixed_effects %||% character(),
      fixed_formula = design$fixed_formula_text %||% NULL,
      mixed_formula = design$mixed_formula_text %||% NULL,
      contrasts = design$contrast_strings %||%
        differential$contrast_strings %||%
        character()
    ),
    filtering = list(
      applied = !is.null(filtering$filtered_matrix),
      rule = filtering$rule %||% NULL,
      overall_min = filtering$overall_min %||% NULL,
      group_min = filtering$group_min %||% NULL,
      group_var = filtering$group_var %||% NULL,
      features_before = nrow(analysis_matrix),
      features_retained = nrow(filtered_matrix)
    ),
    normalization = list(
      selected_method = normalization$selected_method %||% "none",
      group_var = normalization$group_var %||% NULL,
      batch_var = normalization$batch_var %||% NULL,
      reference_samples = normalization$reference_samples %||% character()
    ),
    missing_data = list(
      selected_method = missing$selected_method %||% "none",
      group_var = missing$group_var %||% NULL,
      seed = missing$seed %||% 1701L,
      imputation_parameters = attr(missing$selected_matrix, "imputation_parameters")
    ),
    differential = list(
      engines = differential$engines %||% character(),
      thresholds = differential$result$thresholds %||% NULL,
      parallel = differential$result$parallel %||% NULL
    ),
    random_seed = missing$seed %||% 1701L
  )
  ps_write_json(parameters, file.path(bundle_dir, "parameters.json"))
  if (!is.null(differential$execution)) {
    ps_write_json(differential$execution, file.path(bundle_dir, "execution_receipt.json"))
  }
  if (!is.null(final_config)) {
    ps_write_json(final_config, file.path(bundle_dir, "approved_final_config.json"))
    ps_write_bundle_csv(ps_bind_rows(lapply(final_config$decision_audit, as.data.frame)),
      file.path(bundle_dir, "scientist_decision_audit.csv"))
  }

  analysis_state <- list(
    data = data,
    final_config = final_config,
    design = design,
    filtering = filtering,
    normalization = normalization,
    missing = missing,
    differential = differential,
    display_digits = ps_display_digits(display_digits)
  )
  ps_write_analysis_pdf(analysis_state, file.path(bundle_dir, "analysis_report.pdf"))
  saveRDS(
    analysis_state,
    file.path(bundle_dir, "ProteoScopeR_analysis_state.rds"),
    version = 3
  )
  saveRDS(data, file.path(bundle_dir, "ProteoScopeData.rds"), version = 3)
  if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    saveRDS(
      as_summarized_experiment(data),
      file.path(bundle_dir, "SummarizedExperiment.rds"),
      version = 3
    )
  }

  writeLines(
    ps_reproduction_script(
      data,
      design,
      normalization,
      missing,
      differential,
      filtering
    ),
    file.path(bundle_dir, "reproduce_analysis.R"),
    useBytes = TRUE
  )
  writeLines(
    ps_analysis_report_rmd(),
    file.path(bundle_dir, "analysis_report.Rmd"),
    useBytes = TRUE
  )
  writeLines(
    ps_render_report_script(),
    file.path(bundle_dir, "render_report.R"),
    useBytes = TRUE
  )
  writeLines(
    ps_verify_checksums_script(),
    file.path(bundle_dir, "verify_checksums.R"),
    useBytes = TRUE
  )
  writeLines(
    ps_bundle_readme(),
    file.path(bundle_dir, "README.txt"),
    useBytes = TRUE
  )

  utils::capture.output(
    utils::sessionInfo(),
    file = file.path(bundle_dir, "sessionInfo.txt")
  )
  package_names <- c(
    "ProteoScopeR", "shiny", "bslib", "DT", "ggplot2", "zip",
    "limma", "proDA", "MSstats", "msqrob2", "QFeatures",
    "SummarizedExperiment"
  )
  ps_write_bundle_csv(
    ps_package_versions(package_names),
    file.path(bundle_dir, "package_versions.csv")
  )

  checksum_files <- sort(list.files(
    bundle_dir,
    all.files = TRUE,
    no.. = TRUE,
    recursive = TRUE
  ))
  checksums <- data.frame(
    file = checksum_files,
    md5 = unname(tools::md5sum(file.path(bundle_dir, checksum_files))),
    stringsAsFactors = FALSE
  )
  ps_write_bundle_csv(checksums, file.path(bundle_dir, "checksums.csv"))

  output_dir <- dirname(output_file)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  if (file.exists(output_file)) {
    unlink(output_file)
  }
  archive_files <- sort(list.files(
    bundle_dir,
    all.files = TRUE,
    no.. = TRUE,
    recursive = TRUE
  ))
  if (requireNamespace("zip", quietly = TRUE)) {
    zip::zipr(
      zipfile = output_file,
      files = archive_files,
      root = bundle_dir,
      compression_level = 6L
    )
  } else {
    old_directory <- setwd(bundle_dir)
    on.exit(setwd(old_directory), add = TRUE)
    utils::zip(zipfile = output_file, files = archive_files)
  }

  if (!file.exists(output_file) || is.na(file.info(output_file)$size) ||
      file.info(output_file)$size == 0L) {
    stop("The reproducible ZIP was not created.", call. = FALSE)
  }
  archive_listing <- tryCatch(
    utils::unzip(output_file, list = TRUE),
    error = function(error) error
  )
  if (inherits(archive_listing, "error")) {
    stop(
      "The reproducible ZIP could not be verified: ",
      conditionMessage(archive_listing),
      call. = FALSE
    )
  }
  required_files <- c(
    "README.txt",
    "ProteoScopeData.rds",
    "ProteoScopeR_analysis_state.rds",
    "parameters.json",
    "checksums.csv",
    "reproduce_analysis.R",
    "analysis_report.Rmd",
    "render_report.R",
    "verify_checksums.R"
  )
  missing_files <- setdiff(required_files, archive_listing$Name)
  if (length(missing_files) > 0L) {
    stop(
      "The reproducible ZIP is incomplete; missing: ",
      paste(missing_files, collapse = ", "),
      call. = FALSE
    )
  }
  normalizePath(output_file, mustWork = TRUE)
}

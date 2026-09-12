# =============================================================================
# File: data_class.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: ProteoScopeData construction, validation, conversion, and accessors.
# =============================================================================

#' Construct a ProteoScopeR data container
#'
#' @param assay Numeric feature-by-sample matrix.
#' @param sample_data Data frame with one row per sample and a `sample_id` column.
#' @param feature_data Data frame with one row per feature and a `feature_id` column.
#' @param level Quantification level: protein, peptide, precursor, site, or PSM.
#' @param scale Measurement scale, normally `raw` or `log2`.
#' @param source Named list describing the source and import decisions.
#' @param raw_long Optional imported long table retained for traceability and
#'   feature-level workflows.
#' @param peptide_data Optional list containing peptide `assay` and `feature_data`.
#' @return An object of class `ProteoScopeData`.
#' @export
new_proteoscope_data <- function(assay,
                                 sample_data = NULL,
                                 feature_data = NULL,
                                 level = "protein",
                                 scale = c("log2", "raw", "unknown"),
                                 source = list(),
                                 raw_long = NULL,
                                 peptide_data = NULL) {
  scale <- match.arg(scale)
  assay <- as.matrix(assay)
  storage.mode(assay) <- "double"

  if (is.null(rownames(assay))) {
    rownames(assay) <- paste0("feature_", seq_len(nrow(assay)))
  }
  if (is.null(colnames(assay))) {
    colnames(assay) <- paste0("sample_", seq_len(ncol(assay)))
  }
  rownames(assay) <- make.unique(as.character(rownames(assay)))
  colnames(assay) <- make.unique(as.character(colnames(assay)))

  if (is.null(sample_data)) {
    sample_data <- default_sample_metadata(colnames(assay))
  }
  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE)
  if ("sample_id" %notin% names(sample_data)) {
    if (!is.null(rownames(sample_data)) && nrow(sample_data) == ncol(assay)) {
      sample_data$sample_id <- rownames(sample_data)
    } else {
      sample_data$sample_id <- colnames(assay)
    }
  }
  if (anyDuplicated(sample_data$sample_id)) {
    stop("sample_data$sample_id must be unique.", call. = FALSE)
  }
  sample_index <- match(colnames(assay), sample_data$sample_id)
  if (anyNA(sample_index)) {
    stop("Every assay column must have a matching sample_data row.", call. = FALSE)
  }
  sample_data <- sample_data[sample_index, , drop = FALSE]
  rownames(sample_data) <- sample_data$sample_id

  if (is.null(feature_data)) {
    feature_data <- data.frame(
      feature_id = rownames(assay),
      stringsAsFactors = FALSE
    )
  }
  feature_data <- as.data.frame(feature_data, stringsAsFactors = FALSE)
  if ("feature_id" %notin% names(feature_data)) {
    if (!is.null(rownames(feature_data)) && nrow(feature_data) == nrow(assay)) {
      feature_data$feature_id <- rownames(feature_data)
    } else {
      feature_data$feature_id <- rownames(assay)
    }
  }
  if (anyDuplicated(feature_data$feature_id)) {
    stop("feature_data$feature_id must be unique after duplicate handling.", call. = FALSE)
  }
  feature_index <- match(rownames(assay), feature_data$feature_id)
  if (anyNA(feature_index)) {
    stop("Every assay row must have a matching feature_data row.", call. = FALSE)
  }
  feature_data <- feature_data[feature_index, , drop = FALSE]
  rownames(feature_data) <- feature_data$feature_id

  object <- list(
    assay = assay,
    sample_data = sample_data,
    feature_data = feature_data,
    level = as.character(level)[1L],
    scale = scale,
    source = source,
    raw_long = raw_long,
    peptide_data = peptide_data,
    provenance = list(
      created = format(Sys.time(), tz = "UTC", usetz = TRUE),
      events = list(ps_event("data_container_created", list(
        features = nrow(assay), samples = ncol(assay), level = level, scale = scale
      )))
    )
  )
  class(object) <- c("ProteoScopeData", "list")
  validate_proteomics_data(object, stop_on_error = TRUE)
  object
}

#' @export
print.ProteoScopeData <- function(x, ...) {
  cat("ProteoScopeData\n")
  cat("  Level:   ", x$level, "\n", sep = "")
  cat("  Scale:   ", x$scale, "\n", sep = "")
  cat("  Features:", nrow(x$assay), "\n")
  cat("  Samples: ", ncol(x$assay), "\n")
  cat("  Missing: ", sprintf("%.1f%%", 100 * mean(!is.finite(x$assay))), "\n", sep = "")
  invisible(x)
}

#' Create default sample metadata
#' @param sample_ids Character vector of sample identifiers.
#' @return A sample metadata data frame.
#' @export
default_sample_metadata <- function(sample_ids) {
  sample_ids <- as.character(sample_ids)
  data.frame(
    sample_id = sample_ids,
    group = "Unassigned",
    batch = "Batch1",
    subject = sample_ids,
    time = "T0",
    treatment = "Unassigned",
    age = NA_real_,
    sex = NA_character_,
    dose = NA_real_,
    plex = "Plex1",
    reference = FALSE,
    stringsAsFactors = FALSE,
    row.names = sample_ids
  )
}

#' Validate a ProteoScopeR data object
#' @param data A `ProteoScopeData` object.
#' @param stop_on_error Stop when errors are detected.
#' @return A structured validation report.
#' @export
validate_proteomics_data <- function(data, stop_on_error = FALSE) {
  issues <- list()
  add <- function(severity, check, count, message, action = "") {
    issues[[length(issues) + 1L]] <<- ps_message_row(
      severity, check, count, message, action
    )
  }

  if (!inherits(data, "ProteoScopeData")) {
    add("error", "class", 1, "Object is not a ProteoScopeData container.")
  } else {
    if (!is.matrix(data$assay) || !is.numeric(data$assay)) {
      add("error", "assay_type", 1, "Assay must be a numeric matrix.")
    }
    if (is.null(rownames(data$assay)) || anyDuplicated(rownames(data$assay))) {
      add("error", "feature_ids", 1, "Assay row names must exist and be unique.")
    }
    if (is.null(colnames(data$assay)) || anyDuplicated(colnames(data$assay))) {
      add("error", "sample_ids", 1, "Assay column names must exist and be unique.")
    }
    if (nrow(data$sample_data) != ncol(data$assay) ||
        !identical(as.character(data$sample_data$sample_id), colnames(data$assay))) {
      add("error", "sample_alignment", 1, "Sample metadata is not aligned to assay columns.")
    }
    if (nrow(data$feature_data) != nrow(data$assay) ||
        !identical(as.character(data$feature_data$feature_id), rownames(data$assay))) {
      add("error", "feature_alignment", 1, "Feature metadata is not aligned to assay rows.")
    }
    infinite_values <- sum(is.infinite(data$assay))
    if (infinite_values > 0L) {
      add(
        "warning", "infinite_values", infinite_values,
        "Infinite assay values were detected and will be treated as missing downstream.",
        "Replace overflow or sentinel values with explicit missing values before modeling."
      )
    }
    all_missing <- rowSums(is.finite(data$assay)) == 0L
    if (any(all_missing)) {
      add(
        "warning", "all_missing_features", sum(all_missing),
        "Features with no measured values remain in the object.",
        "Remove them before modeling."
      )
    }
    sparse_samples <- colMeans(!is.finite(data$assay)) > 0.8
    if (any(sparse_samples)) {
      add(
        "warning", "high_missing_samples", sum(sparse_samples),
        "Samples with more than 80% missing values were detected.",
        "Review sample QC before analysis."
      )
    }
  }

  report <- if (length(issues) == 0L) {
    ps_message_row("pass", "container", 0, "All structural checks passed.")
  } else {
    ps_bind_rows(issues)
  }
  ok <- !any(report$severity == "error")
  if (isTRUE(stop_on_error) && !ok) {
    stop(
      paste(report$message[report$severity == "error"], collapse = " "),
      call. = FALSE
    )
  }
  list(ok = ok, report = report)
}

#' Return a log2 analysis assay
#' @param data A `ProteoScopeData` object.
#' @param zero_as_missing Treat non-positive raw values as missing.
#' @export
analysis_assay <- function(data, zero_as_missing = TRUE) {
  stopifnot(inherits(data, "ProteoScopeData"))
  mat <- data$assay
  if (identical(data$scale, "log2")) {
    return(mat)
  }
  if (identical(data$scale, "raw")) {
    if (isTRUE(zero_as_missing)) {
      mat[!is.finite(mat) | mat <= 0] <- NA_real_
    }
    return(log2(mat))
  }
  inferred <- ps_infer_scale(mat)
  if (identical(inferred$scale, "raw")) {
    mat[!is.finite(mat) | mat <= 0] <- NA_real_
    return(log2(mat))
  }
  mat
}

#' Convert supported R objects to ProteoScopeData
#' @param object Matrix, data frame, SummarizedExperiment, QFeatures, or ProteoScopeData.
#' @param assay_name Optional assay name or index for Bioconductor containers.
#' @param level Feature level.
#' @param scale Data scale.
#' @export
as_proteoscope_data <- function(object,
                                assay_name = NULL,
                                level = "protein",
                                scale = c("unknown", "log2", "raw")) {
  scale <- match.arg(scale)
  if (inherits(object, "ProteoScopeData")) {
    return(object)
  }
  if (is.matrix(object)) {
    if (identical(scale, "unknown")) {
      scale <- ps_infer_scale(object)$scale
    }
    return(new_proteoscope_data(object, level = level, scale = scale))
  }
  if (is.data.frame(object)) {
    numeric_cols <- vapply(object, ps_is_numeric_like, logical(1))
    if (sum(numeric_cols) < 2L) {
      stop("Data frame does not contain at least two numeric assay columns.", call. = FALSE)
    }
    non_numeric <- which(!numeric_cols)
    id_values <- if (length(non_numeric) > 0L) {
      as.character(object[[non_numeric[1L]]])
    } else {
      rownames(object) %||% paste0("feature_", seq_len(nrow(object)))
    }
    mat <- as.matrix(data.frame(lapply(object[numeric_cols], ps_numeric), check.names = FALSE))
    rownames(mat) <- make.unique(id_values)
    if (identical(scale, "unknown")) {
      scale <- ps_infer_scale(mat)$scale
    }
    return(new_proteoscope_data(mat, level = level, scale = scale))
  }

  qfeatures_source <- NULL
  peptide_data <- NULL
  if (inherits(object, "QFeatures")) {
    ps_require("QFeatures", "QFeatures import")
    ps_require("SummarizedExperiment", "QFeatures import")
    assay_names <- names(object)
    selected <- assay_name %||% assay_names[length(assay_names)]
    if (is.numeric(selected) && length(selected) == 1L && is.finite(selected) &&
        selected >= 1L && selected <= length(assay_names)) {
      selected <- assay_names[as.integer(selected)]
    }
    if (selected %notin% assay_names) {
      stop(
        "Unknown QFeatures assay '", selected, "'. Available assays: ",
        paste(assay_names, collapse = ", "),
        call. = FALSE
      )
    }
    peptide_candidates <- assay_names[
      grepl("peptide|precursor", assay_names, ignore.case = TRUE) & assay_names != selected
    ]
    if (length(peptide_candidates) > 0L) {
      peptide_object <- object[[peptide_candidates[1L]]]
      peptide_assay <- SummarizedExperiment::assay(peptide_object, 1L)
      peptide_features <- as.data.frame(SummarizedExperiment::rowData(peptide_object))
      peptide_features$feature_id <- rownames(peptide_assay)
      peptide_data <- list(
        assay = peptide_assay,
        feature_data = peptide_features,
        assay_name = peptide_candidates[1L]
      )
    }
    qfeatures_source <- list(class = "QFeatures", assays = assay_names, selected_assay = selected)
    object <- object[[selected]]
  }
  if (inherits(object, "SummarizedExperiment")) {
    ps_require("SummarizedExperiment", "SummarizedExperiment import")
    selected <- if (is.null(qfeatures_source)) assay_name %||% 1L else 1L
    mat <- SummarizedExperiment::assay(object, selected)
    sample_data <- as.data.frame(SummarizedExperiment::colData(object))
    sample_data$sample_id <- colnames(mat)
    feature_data <- as.data.frame(SummarizedExperiment::rowData(object))
    feature_data$feature_id <- rownames(mat)
    if (identical(scale, "unknown")) {
      scale <- ps_infer_scale(mat)$scale
    }
    return(new_proteoscope_data(
      mat,
      sample_data = sample_data,
      feature_data = feature_data,
      level = level,
      scale = scale,
      source = qfeatures_source %||% list(class = class(object)[1L], assay = selected),
      peptide_data = peptide_data
    ))
  }
  stop("Unsupported R object class: ", paste(class(object), collapse = "/"), call. = FALSE)
}

#' Convert ProteoScopeData to SummarizedExperiment
#' @param data A `ProteoScopeData` object.
#' @param assay_name Name for the exported assay.
#' @return A `SummarizedExperiment` object.
#' @export
as_summarized_experiment <- function(data, assay_name = "abundance") {
  ps_require("SummarizedExperiment", "SummarizedExperiment export")
  SummarizedExperiment::SummarizedExperiment(
    assays = stats::setNames(list(data$assay), assay_name),
    rowData = data$feature_data,
    colData = data$sample_data,
    metadata = list(
      ProteoScopeR_source = data$source,
      ProteoScopeR_provenance = data$provenance
    )
  )
}

#' Convert ProteoScopeData to QFeatures
#' @param data A `ProteoScopeData` object.
#' @param assay_name Name for the exported assay.
#' @return A `QFeatures` object.
#' @export
as_qfeatures <- function(data, assay_name = data$level) {
  ps_require("QFeatures", "QFeatures export")
  se <- as_summarized_experiment(data, assay_name = "abundance")
  assays <- stats::setNames(list(se), assay_name)
  if (!is.null(data$peptide_data$assay) && !is.null(data$peptide_data$feature_data)) {
    peptide_matrix <- as.matrix(data$peptide_data$assay)
    peptide_samples <- data$sample_data[
      match(colnames(peptide_matrix), data$sample_data$sample_id),
      , drop = FALSE
    ]
    if (anyNA(peptide_samples$sample_id)) {
      stop("Linked peptide assay samples cannot be aligned for QFeatures export.", call. = FALSE)
    }
    peptide_features <- as.data.frame(
      data$peptide_data$feature_data,
      stringsAsFactors = FALSE
    )
    peptide_features <- peptide_features[
      match(rownames(peptide_matrix), peptide_features$feature_id),
      , drop = FALSE
    ]
    if (anyNA(peptide_features$feature_id)) {
      stop("Linked peptide feature metadata cannot be aligned for QFeatures export.", call. = FALSE)
    }
    peptide_se <- SummarizedExperiment::SummarizedExperiment(
      assays = list(abundance = peptide_matrix),
      rowData = peptide_features,
      colData = peptide_samples
    )
    peptide_name <- data$peptide_data$assay_name %||% "peptides"
    peptide_name <- make.unique(c(names(assays), peptide_name))[length(assays) + 1L]
    assays[[peptide_name]] <- peptide_se
    assays <- assays[c(peptide_name, setdiff(names(assays), peptide_name))]
  }
  QFeatures::QFeatures(assays)
}

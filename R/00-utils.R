# =============================================================================
# File: 00-utils.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shared validation, formatting, numeric, and provenance utilities.
# =============================================================================

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

`%notin%` <- function(x, table) {
  !(x %in% table)
}

ps_require <- function(package, feature = package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop(
      "The optional package '", package, "' is required for ", feature,
      ". Install it and retry.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

ps_safe_names <- function(x) {
  out <- make.names(as.character(x), unique = TRUE)
  out[is.na(x) | trimws(as.character(x)) == ""] <- "unnamed"
  make.unique(out)
}

ps_safe_filename <- function(x, fallback = "proteoscoper") {
  x <- gsub("[^A-Za-z0-9._-]+", "_", as.character(x))
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  if (!nzchar(x)) fallback else x
}

ps_output_path <- function(path) {
  path <- base::path.expand(path)
  base::file.path(base::normalizePath(base::dirname(path), mustWork = TRUE),
                  base::basename(path))
}

ps_truthy <- function(x) {
  if (is.logical(x)) {
    return(!is.na(x) & x)
  }
  tolower(trimws(as.character(x))) %in% c(
    "+", "1", "true", "t", "yes", "y", "decoy", "contaminant"
  )
}

ps_numeric <- function(x) {
  if (is.numeric(x)) {
    return(as.numeric(x))
  }
  x <- gsub(",", "", as.character(x), fixed = TRUE)
  x[x %in% c("", "NA", "NaN", "null", "NULL", "-", "#N/A")] <- NA_character_
  suppressWarnings(as.numeric(x))
}

ps_is_numeric_like <- function(x, threshold = 0.9) {
  if (is.numeric(x) || is.integer(x)) {
    return(TRUE)
  }
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(trimws(x))]
  if (length(x) == 0L) {
    return(FALSE)
  }
  mean(is.finite(ps_numeric(x))) >= threshold
}

ps_safe_median <- function(x) {
  if (all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
}

ps_safe_mean <- function(x) {
  if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
}

ps_safe_sd <- function(x) {
  if (sum(is.finite(x)) < 2L) NA_real_ else stats::sd(x, na.rm = TRUE)
}

ps_robust_z <- function(x) {
  finite <- base::is.finite(x)
  out <- base::rep(NA_real_, base::length(x))
  if (!base::any(finite)) return(out)
  values <- x[finite]
  med <- stats::median(values)
  mad_value <- stats::mad(values, center = med, constant = 1.4826)
  # Aligned sample medians can differ only by numerical/rounding noise.
  tolerance <- base::sqrt(.Machine$double.eps) * base::max(1, base::abs(values))
  if (!base::is.finite(mad_value) || mad_value <= tolerance) {
    sd_value <- stats::sd(values)
    out[finite] <- if (!base::is.finite(sd_value) || sd_value <= tolerance) {
      0
    } else (values - base::mean(values)) / sd_value
  } else out[finite] <- (values - med) / mad_value
  out
}

ps_bind_rows <- function(items) {
  items <- Filter(function(x) !is.null(x) && nrow(x) > 0L, items)
  if (length(items) == 0L) {
    return(data.frame())
  }
  cols <- unique(unlist(lapply(items, names), use.names = FALSE))
  aligned <- lapply(items, function(item) {
    missing_cols <- setdiff(cols, names(item))
    for (col in missing_cols) {
      item[[col]] <- NA
    }
    item[cols]
  })
  out <- do.call(rbind, aligned)
  rownames(out) <- NULL
  out
}

ps_message_row <- function(severity, check, count, message, action = "") {
  data.frame(
    severity = as.character(severity),
    check = as.character(check),
    count = as.numeric(count),
    message = as.character(message),
    action = as.character(action),
    stringsAsFactors = FALSE
  )
}

ps_match_column <- function(columns, patterns, fixed_priority = character()) {
  if (length(columns) == 0L) {
    return(NULL)
  }
  lower <- tolower(columns)
  fixed_hit <- match(tolower(fixed_priority), lower, nomatch = 0L)
  fixed_hit <- fixed_hit[fixed_hit > 0L]
  if (length(fixed_hit) > 0L) {
    return(columns[fixed_hit[1L]])
  }
  for (pattern in patterns) {
    hit <- grep(pattern, lower, perl = TRUE)
    if (length(hit) > 0L) {
      return(columns[hit[1L]])
    }
  }
  NULL
}

ps_matrix_long <- function(mat, value_name = "intensity") {
  stopifnot(is.matrix(mat))
  idx <- which(is.finite(mat), arr.ind = TRUE)
  out <- data.frame(
    feature_id = rownames(mat)[idx[, 1L]],
    sample_id = colnames(mat)[idx[, 2L]],
    value = mat[idx],
    stringsAsFactors = FALSE
  )
  names(out)[3L] <- value_name
  out
}

ps_log2_sum <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) {
    return(NA_real_)
  }
  max_x <- max(x)
  max_x + log2(sum(2^(x - max_x)))
}

ps_infer_scale <- function(mat) {
  values <- as.numeric(mat)
  values <- values[is.finite(values)]
  if (length(values) == 0L) {
    return(list(scale = "unknown", confidence = 0, reason = "No finite values"))
  }
  q <- stats::quantile(values, c(0.01, 0.5, 0.99), na.rm = TRUE, names = FALSE)
  if (q[3L] > 100 || (q[2L] > 50 && all(values >= 0))) {
    return(list(
      scale = "raw", confidence = 0.9,
      reason = "Large positive values are consistent with untransformed intensities"
    ))
  }
  if (q[1L] > -30 && q[3L] < 80) {
    return(list(
      scale = "log2", confidence = 0.75,
      reason = "The compact numeric range is consistent with log2 intensities"
    ))
  }
  list(scale = "unknown", confidence = 0.4, reason = "Scale is ambiguous")
}

ps_event <- function(action, details = list()) {
  list(
    time = format(Sys.time(), tz = "UTC", usetz = TRUE),
    action = as.character(action),
    details = details
  )
}

ps_add_event <- function(data, action, details = list()) {
  if (!inherits(data, "ProteoScopeData")) {
    return(data)
  }
  data$provenance$events <- c(
    data$provenance$events %||% list(),
    list(ps_event(action, details))
  )
  data
}

ps_package_versions <- function(packages) {
  versions <- vapply(packages, function(package) {
    if (requireNamespace(package, quietly = TRUE)) {
      as.character(utils::packageVersion(package))
    } else {
      NA_character_
    }
  }, character(1))
  data.frame(package = packages, version = versions, stringsAsFactors = FALSE)
}

ps_check_choice <- function(x, choices, label = "value") {
  if (length(x) != 1L || is.na(x) || x %notin% choices) {
    stop(
      label, " must be one of: ", paste(choices, collapse = ", "),
      call. = FALSE
    )
  }
  x
}

ps_display_digits <- function(x = NULL, default = 3L) {
  value <- suppressWarnings(as.integer((x %||% default)[1L]))
  if (!is.finite(value)) {
    value <- as.integer(default)
  }
  max(0L, min(10L, value))
}

ps_format_decimal <- function(x,
                              digits = 3L,
                              suffix = "",
                              na_label = "not available",
                              big_mark = "") {
  digits <- ps_display_digits(digits)
  values <- suppressWarnings(as.numeric(x))
  output <- rep(as.character(na_label), length(values))
  valid <- is.finite(values)
  output[valid] <- paste0(
    formatC(
      values[valid],
      format = "f",
      digits = digits,
      big.mark = big_mark
    ),
    suffix
  )
  output
}

ps_datatable <- function(data, digits = 3L, ...) {
  digits <- ps_display_digits(digits)
  table <- DT::datatable(data, ...)
  data <- as.data.frame(data, stringsAsFactors = FALSE, check.names = FALSE)
  decimal_columns <- names(data)[vapply(data, function(column) {
    if (!is.numeric(column)) {
      return(FALSE)
    }
    values <- column[is.finite(column)]
    length(values) > 0L &&
      any(abs(values - round(values)) > sqrt(.Machine$double.eps))
  }, logical(1))]
  if (length(decimal_columns) > 0L) {
    table <- DT::formatRound(table, columns = decimal_columns, digits = digits)
  }
  table
}

# Data columns evaluated inside ggplot2 aesthetics.
utils::globalVariables(c(
  "A", "abundance", "average_abundance", "batch", "ci_high", "ci_low",
  "color", "column", "contrast", "cooks_distance", "detection_frequency", "differential_proteins",
  "estimate", "feature", "feature_id", "fill_value", "fitted", "group",
  "group_display", "intensity", "M", "mean_intensity", "mean_log2_intensity", "median_profile_correlation",
  "median_sample_correlation", "median_within_group_cv", "method", "method_pattern", "minus_log10_fdr", "missing_fraction",
  "p_value", "PC1", "PC2", "plex", "proteins", "reference",
  "relative_total", "sample_id", "samples", "shape", "significant", "standardized_residual",
  "status", "UMAP1", "UMAP2", "value", "variance", "variance_log2",
  "x_value", "y", "y_value"
))

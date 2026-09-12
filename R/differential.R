# =============================================================================
# File: differential.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Differential-abundance engines, parallel execution, and diagnostics.
# =============================================================================

ps_align_differential_inputs <- function(matrix, design) {
  matrix <- as.matrix(matrix)
  sample_order <- rownames(design$matrix)
  if (is.null(sample_order)) sample_order <- design$sample_data$sample_id
  missing <- setdiff(sample_order, colnames(matrix))
  if (length(missing) > 0L) {
    stop("Design samples are missing from the assay: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  matrix <- matrix[, sample_order, drop = FALSE]
  design$sample_data <- design$sample_data[match(sample_order, design$sample_data$sample_id), , drop = FALSE]
  original_colnames <- attr(design$matrix, "original_colnames", exact = TRUE)
  design$matrix <- design$matrix[sample_order, , drop = FALSE]
  if (!is.null(original_colnames)) {
    attr(design$matrix, "original_colnames") <- original_colnames
  }
  list(matrix = matrix, design = design)
}

ps_contrast_to_string <- function(contrast, tolerance = 1e-12) {
  keep <- which(abs(contrast) > tolerance)
  if (length(keep) == 0L) return("0")
  pieces <- vapply(keep, function(i) {
    coefficient <- contrast[i]
    name <- names(contrast)[i]
    magnitude <- abs(coefficient)
    term <- if (abs(magnitude - 1) < tolerance) name else paste0(signif(magnitude, 8), "*", name)
    if (coefficient < 0) paste0("-", term) else paste0("+", term)
  }, character(1))
  expression <- paste0(pieces, collapse = "")
  sub("^[+]", "", expression)
}

ps_standardize_result <- function(feature_id,
                                  contrast,
                                  engine,
                                  estimate = NA_real_,
                                  std_error = NA_real_,
                                  statistic = NA_real_,
                                  df = NA_real_,
                                  p_value = NA_real_,
                                  adj_p_value = NA_real_,
                                  ci_low = NA_real_,
                                  ci_high = NA_real_,
                                  average_abundance = NA_real_,
                                  n_obs = NA_integer_,
                                  issue = NA_character_) {
  data.frame(
    feature_id = as.character(feature_id),
    contrast = as.character(contrast),
    engine = as.character(engine),
    estimate = as.numeric(estimate),
    std_error = as.numeric(std_error),
    statistic = as.numeric(statistic),
    df = as.numeric(df),
    p_value = as.numeric(p_value),
    adj_p_value = as.numeric(adj_p_value),
    ci_low = as.numeric(ci_low),
    ci_high = as.numeric(ci_high),
    average_abundance = as.numeric(average_abundance),
    n_obs = as.integer(n_obs),
    issue = as.character(issue),
    stringsAsFactors = FALSE
  )
}

# Keep the standard column types even when every selected engine fails.
# In particular, a missing estimate column is NULL, and abs(NULL) errors.
ps_empty_differential_results <- function() {
  prototype <- ps_standardize_result(
    feature_id = NA_character_, contrast = NA_character_, engine = NA_character_
  )
  prototype[FALSE, , drop = FALSE]
}

ps_adjust_results <- function(results) {
  if (nrow(results) == 0L) return(results)
  key <- interaction(results$engine, results$contrast, drop = TRUE)
  results$adj_p_value <- stats::ave(results$p_value, key, FUN = function(x) {
    stats::p.adjust(x, method = "BH")
  })
  results
}

ps_run_lm <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  x <- design$matrix
  contrast_matrix <- contrast_matrix[colnames(x), , drop = FALSE]
  alpha <- 1 - confidence
  feature_rows <- vector("list", nrow(matrix))
  for (feature in seq_len(nrow(matrix))) {
    y <- matrix[feature, ]
    observed <- is.finite(y) & stats::complete.cases(x)
    xi <- x[observed, , drop = FALSE]
    yi <- y[observed]
    if (length(yi) <= ncol(x) || qr(xi)$rank < ncol(x)) {
      feature_rows[[feature]] <- ps_standardize_result(
        feature_id = rep(rownames(matrix)[feature], ncol(contrast_matrix)),
        contrast = colnames(contrast_matrix), engine = "linear_model",
        n_obs = length(yi), issue = "Insufficient observations or local rank deficiency"
      )
      next
    }
    fit <- stats::lm.fit(xi, yi)
    df <- length(yi) - fit$rank
    sigma2 <- sum(fit$residuals^2) / df
    r <- qr.R(fit$qr)
    covariance_pivoted <- sigma2 * chol2inv(r)
    pivot <- fit$qr$pivot[seq_len(ncol(xi))]
    covariance <- base::matrix(0, nrow = ncol(xi), ncol = ncol(xi))
    covariance[pivot, pivot] <- covariance_pivoted
    rows <- lapply(seq_len(ncol(contrast_matrix)), function(i) {
      contrast <- contrast_matrix[, i]
      estimate <- sum(contrast * fit$coefficients)
      standard_error <- sqrt(as.numeric(t(contrast) %*% covariance %*% contrast))
      statistic <- estimate / standard_error
      p_value <- 2 * stats::pt(-abs(statistic), df = df)
      critical <- stats::qt(1 - alpha / 2, df = df)
      ps_standardize_result(
        feature_id = rownames(matrix)[feature],
        contrast = colnames(contrast_matrix)[i], engine = "linear_model",
        estimate = estimate, std_error = standard_error, statistic = statistic,
        df = df, p_value = p_value,
        ci_low = estimate - critical * standard_error,
        ci_high = estimate + critical * standard_error,
        average_abundance = ps_safe_mean(yi), n_obs = length(yi)
      )
    })
    feature_rows[[feature]] <- ps_bind_rows(rows)
  }
  ps_adjust_results(ps_bind_rows(feature_rows))
}

ps_run_limma <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  ps_require("limma", "limma differential abundance")
  x <- design$matrix
  contrast_matrix <- contrast_matrix[colnames(x), , drop = FALSE]
  fit <- limma::lmFit(matrix, x)
  fit <- limma::contrasts.fit(fit, contrast_matrix)
  fit <- limma::eBayes(fit, trend = TRUE)
  rows <- lapply(seq_len(ncol(contrast_matrix)), function(i) {
    estimate <- fit$coefficients[, i]
    standard_error <- fit$stdev.unscaled[, i] * sqrt(fit$s2.post)
    df <- fit$df.total
    critical <- stats::qt(1 - (1 - confidence) / 2, df = df)
    ps_standardize_result(
      feature_id = rownames(matrix), contrast = colnames(contrast_matrix)[i],
      engine = "limma", estimate = estimate, std_error = standard_error,
      statistic = fit$t[, i], df = df, p_value = fit$p.value[, i],
      adj_p_value = stats::p.adjust(fit$p.value[, i], method = "BH"),
      ci_low = estimate - critical * standard_error,
      ci_high = estimate + critical * standard_error,
      average_abundance = fit$Amean,
      n_obs = rowSums(is.finite(matrix))
    )
  })
  ps_bind_rows(rows)
}

ps_run_proda <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  ps_require("proDA", "proDA missingness-aware differential abundance")
  fit <- proDA::proDA(matrix, design = design$matrix)
  rows <- lapply(seq_len(ncol(contrast_matrix)), function(i) {
    contrast <- contrast_matrix[, i]
    names(contrast) <- rownames(contrast_matrix)
    expression <- ps_contrast_to_string(contrast)
    result <- as.data.frame(proDA::test_diff(fit, expression, n_max = Inf))
    critical <- stats::qt(1 - (1 - confidence) / 2, df = result$df)
    ps_standardize_result(
      feature_id = result$name,
      contrast = colnames(contrast_matrix)[i], engine = "proDA",
      estimate = result$diff, std_error = result$se,
      statistic = result$t_statistic, df = result$df,
      p_value = result$pval, adj_p_value = result$adj_pval,
      ci_low = result$diff - critical * result$se,
      ci_high = result$diff + critical * result$se,
      average_abundance = result$avg_abundance, n_obs = result$n_obs
    )
  })
  ps_bind_rows(rows)
}

ps_group_contrast_matrix <- function(design, contrast_matrix, tolerance = 1e-8) {
  reference <- ps_group_reference_rows(design)
  group_levels <- reference$levels
  design_rows <- reference$matrix[, rownames(contrast_matrix), drop = FALSE]
  mapping <- t(design_rows)
  out <- t(vapply(seq_len(ncol(contrast_matrix)), function(i) {
    contrast <- contrast_matrix[, i]
    weights <- tryCatch(
      qr.solve(mapping, contrast, tol = tolerance),
      error = function(e) rep(NA_real_, length(group_levels))
    )
    residual <- if (all(is.finite(weights))) {
      max(abs(as.numeric(mapping %*% weights) - contrast))
    } else {
      Inf
    }
    if (!is.finite(residual) || residual > tolerance || abs(sum(weights)) > tolerance) {
      stop(
        "Contrast '", colnames(contrast_matrix)[i],
        "' is not a pure comparison among levels of '", design$group_var,
        "' at the reference covariate/factor settings.",
        call. = FALSE
      )
    }
    weights
  }, numeric(length(group_levels))))
  colnames(out) <- group_levels
  rownames(out) <- colnames(contrast_matrix)
  out
}

ps_result_column <- function(result,
                             candidates,
                             required = TRUE,
                             context = "statistical engine") {
  column <- candidates[candidates %in% names(result)][1L]
  if (length(column) == 0L || is.na(column)) {
    if (!isTRUE(required)) return(NULL)
    stop(
      context, " did not return a required result column (expected one of: ",
      paste(candidates, collapse = ", "), ").",
      call. = FALSE
    )
  }
  result[[column]]
}

ps_confidence_critical <- function(df, confidence = 0.95) {
  df <- ps_numeric(df)
  critical <- rep(NA_real_, length(df))
  valid_df <- is.finite(df) & df > 0
  if (any(valid_df)) {
    critical[valid_df] <- stats::qt(
      1 - (1 - confidence) / 2,
      df = df[valid_df]
    )
  }
  infinite_df <- is.infinite(df) & df > 0
  if (any(infinite_df)) {
    critical[infinite_df] <- stats::qnorm(1 - (1 - confidence) / 2)
  }
  critical
}

ps_append_issue <- function(issue, rows, message) {
  issue <- as.character(issue)
  issue[is.na(issue)] <- ""
  rows <- !is.na(rows) & rows
  issue[rows] <- ifelse(
    nzchar(issue[rows]),
    paste(issue[rows], message),
    message
  )
  issue[!nzchar(issue)] <- NA_character_
  issue
}

ps_log_directory <- function() {
  directory <- base::getOption("ProteoScopeR.log_dir", base::file.path(base::getwd(), "log"))
  if (!base::is.character(directory) || base::length(directory) != 1L ||
      base::is.na(directory) || !base::nzchar(directory)) {
    base::stop("ProteoScopeR.log_dir must be a non-empty directory path.", call. = FALSE)
  }
  if (!base::dir.exists(directory) &&
      !base::dir.create(directory, recursive = TRUE, showWarnings = FALSE)) {
    base::stop("Cannot create log directory: ", directory, call. = FALSE)
  }
  base::normalizePath(directory, mustWork = TRUE)
}

ps_msstats_log_path <- function(stage) {
  directory <- ps_log_directory()
  stamp <- base::format(base::Sys.time(), "%Y_%m_%d_%H_%M_%OS6")
  path <- base::tempfile(base::paste0(stage, "_log_", stamp, "_"),
                         tmpdir = directory, fileext = ".log")
  if (!base::file.create(path)) base::stop("Cannot write log file: ", path, call. = FALSE)
  path
}

ps_run_msstats <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  ps_require("MSstats", "MSstats differential abundance")
  group_contrasts <- ps_group_contrast_matrix(design, contrast_matrix)
  long <- canonical_to_msstats(
    matrix, design$sample_data,
    group_var = design$group_var, subject_var = design$subject_var
  )
  processed <- MSstats::dataProcess(
    long,
    logTrans = 2,
    normalization = FALSE,
    featureSubset = "all",
    summaryMethod = "linear",
    equalFeatureVar = TRUE,
    censoredInt = "NA",
    MBimpute = FALSE,
    use_log_file = TRUE,
    log_file_path = ps_msstats_log_path("dataProcess")
  )
  model <- MSstats::groupComparison(group_contrasts, processed,
    use_log_file = TRUE, log_file_path = ps_msstats_log_path("groupComparison"))
  result <- as.data.frame(model$ComparisonResult)
  if (nrow(result) == 0L) {
    stop("MSstats returned an empty ComparisonResult.", call. = FALSE)
  }

  feature <- as.character(ps_result_column(
    result, c("Protein", "PROTEIN", "ProteinName"),
    context = "MSstats"
  ))
  label <- as.character(ps_result_column(
    result, c("Label", "LABEL", "Comparison"),
    context = "MSstats"
  ))
  log_fc <- ps_numeric(ps_result_column(
    result, c("log2FC", "logFC"),
    context = "MSstats"
  ))
  standard_error <- ps_numeric(ps_result_column(
    result, c("SE", "se"),
    context = "MSstats"
  ))
  statistic <- ps_numeric(ps_result_column(
    result, c("Tvalue", "T", "tvalue", "t"),
    required = FALSE,
    context = "MSstats"
  ) %||% rep(NA_real_, nrow(result)))
  df <- ps_numeric(ps_result_column(
    result, c("DF", "df"),
    required = FALSE,
    context = "MSstats"
  ) %||% rep(NA_real_, nrow(result)))
  p_value <- ps_numeric(ps_result_column(
    result, c("pvalue", "Pvalue", "p.value", "p_value"),
    context = "MSstats"
  ))
  adjusted_raw <- ps_result_column(
    result, c("adj.pvalue", "adjPvalue", "adj.p.value", "adj_p_value"),
    required = FALSE,
    context = "MSstats"
  )
  adjusted <- if (is.null(adjusted_raw)) {
    stats::p.adjust(p_value, method = "BH")
  } else {
    ps_numeric(adjusted_raw)
  }
  critical <- ps_confidence_critical(df, confidence)
  issue_raw <- ps_result_column(
    result, c("issue", "Issue"),
    required = FALSE,
    context = "MSstats"
  )
  engine_issue <- if (is.null(issue_raw)) {
    rep(NA_character_, nrow(result))
  } else {
    as.character(issue_raw)
  }
  engine_issue <- ps_append_issue(
    engine_issue,
    is.na(df) | (!is.finite(df) & !is.infinite(df)) | df <= 0,
    "Confidence interval unavailable because MSstats returned missing or non-positive degrees of freedom."
  )
  ignored_terms <- setdiff(
    all.vars(design$fixed_formula),
    c(design$group_var, design$subject_var)
  )
  if (length(ignored_terms) > 0L) {
    limitation <- paste0(
      "Canonical MSstats groupComparison uses Condition='", design$group_var,
      "' and BioReplicate='", design$subject_var,
      "'; it does not adjust these additional design variables: ",
      paste(ignored_terms, collapse = ", "), "."
    )
    engine_issue <- ifelse(
      is.na(engine_issue) | !nzchar(engine_issue),
      limitation,
      paste(engine_issue, limitation)
    )
  }
  feature_index <- match(feature, rownames(matrix))
  average_abundance <- rep(NA_real_, length(feature))
  n_observed <- rep(NA_integer_, length(feature))
  matched <- which(!is.na(feature_index))
  if (length(matched) > 0L) {
    average_abundance[matched] <- apply(
      matrix[feature_index[matched], , drop = FALSE], 1L, ps_safe_mean
    )
    n_observed[matched] <- rowSums(
      is.finite(matrix[feature_index[matched], , drop = FALSE])
    )
  }
  ps_standardize_result(
    feature_id = feature, contrast = label, engine = "MSstats",
    estimate = log_fc, std_error = standard_error, statistic = statistic,
    df = df, p_value = p_value, adj_p_value = adjusted,
    ci_low = log_fc - critical * standard_error,
    ci_high = log_fc + critical * standard_error,
    average_abundance = average_abundance, n_obs = n_observed,
    issue = engine_issue
  )
}

ps_original_contrasts <- function(design, contrast_matrix) {
  original <- attr(design$matrix, "original_colnames")
  if (is.null(original) || length(original) != nrow(contrast_matrix)) {
    return(contrast_matrix)
  }
  out <- contrast_matrix
  rownames(out) <- original
  out
}

# msqrob2 stores each hypothesis table in rowData under its contrast name.
# Read that table directly (also supported by versions without msqrobCollect).
ps_engine_numeric_column <- function(result, column, required = TRUE,
                                     context = "statistical engine") {
  x <- result[[column, exact = TRUE]]
  if (base::is.null(x)) {
    if (required) base::stop(
      context, " result is missing column '", column, "'. Available columns: ",
      base::paste(base::names(result), collapse = ", "), call. = FALSE
    )
    return(base::rep(NA_real_, base::nrow(result)))
  }
  if (base::is.factor(x)) x <- base::as.character(x)
  if (base::is.list(x)) {
    if (base::any(base::lengths(x) > 1L)) {
      base::stop(context, " result column '", column,
                 "' contains non-scalar entries.", call. = FALSE)
    }
    x <- base::vapply(x, function(value) {
      if (base::length(value) == 0L) NA_character_ else base::as.character(value)
    }, base::character(1))
  }
  value <- base::suppressWarnings(base::as.numeric(x))
  if (base::length(value) != base::nrow(result) ||
      base::any(!base::is.na(x) & base::is.na(value))) {
    base::stop(context, " result column '", column,
               "' contains non-numeric values.", call. = FALSE)
  }
  value
}

ps_msqrob2_numeric_column <- function(result, column, required = TRUE) {
  ps_engine_numeric_column(result, column, required, context = "msqrob2")
}

ps_run_msqrob2 <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  ps_require("msqrob2", "msqrob2 robust differential abundance")
  ps_require("SummarizedExperiment", "msqrob2 data container")
  stage <- function(label, expr) {
    base::tryCatch(expr, error = function(e) {
      base::stop(
        "msqrob2 ", base::as.character(utils::packageVersion("msqrob2")),
        " [", label, "]: ", base::conditionMessage(e), call. = FALSE
      )
    })
  }
  if (!base::is.numeric(confidence) || base::length(confidence) != 1L ||
      !base::is.finite(confidence) || confidence <= 0 || confidence >= 1) {
    base::stop("msqrob2 confidence must be a number between 0 and 1.", call. = FALSE)
  }
  matrix <- base::as.matrix(matrix)
  contrast_matrix <- base::as.matrix(contrast_matrix)
  if (!base::is.numeric(matrix) || !base::is.numeric(contrast_matrix) ||
      base::any(!base::is.finite(contrast_matrix))) {
    base::stop("msqrob2 requires a numeric assay and finite numeric contrasts.", call. = FALSE)
  }
  if (base::is.null(base::rownames(matrix)) ||
      base::anyNA(base::rownames(matrix)) ||
      base::any(!base::nzchar(base::rownames(matrix))) ||
      base::anyDuplicated(base::rownames(matrix))) {
    base::stop("msqrob2 requires unique, nonblank feature identifiers.", call. = FALSE)
  }
  coefficients <- base::colnames(design$matrix)
  if (base::is.null(base::rownames(contrast_matrix)) ||
      base::anyDuplicated(base::rownames(contrast_matrix)) ||
      !base::setequal(base::rownames(contrast_matrix), coefficients)) {
    base::stop("msqrob2 contrast rows must match the design coefficients.", call. = FALSE)
  }
  contrast_matrix <- contrast_matrix[coefficients, , drop = FALSE]
  contrast_names <- base::colnames(contrast_matrix)
  if (base::is.null(contrast_names) || base::anyNA(contrast_names) ||
      base::any(!base::nzchar(contrast_names)) || base::anyDuplicated(contrast_names)) {
    base::stop("msqrob2 requires unique, nonblank contrast names.", call. = FALSE)
  }
  aligned <- ps_align_differential_inputs(matrix, design)
  matrix <- aligned$matrix
  design <- aligned$design
  # Use the SE method so formula variables are read from this assay's colData,
  # rather than relying on QFeatures to propagate sample metadata.
  se <- stage("data container", SummarizedExperiment::SummarizedExperiment(
    assays = base::list(abundance = matrix),
    colData = design$sample_data
  ))
  fitted <- stage("model fitting", msqrob2::msqrob(
    object = se, formula = design$fixed_formula, robust = TRUE, ridge = FALSE
  ))
  original_contrasts <- ps_original_contrasts(design, contrast_matrix)
  rows <- base::lapply(base::seq_len(base::ncol(original_contrasts)), function(i) {
    current <- original_contrasts[, i, drop = FALSE]
    contrast_name <- base::colnames(current)[1L]
    # An internal name cannot collide with model columns or user feature metadata.
    result_key <- "ps_msqrob2_test"
    base::colnames(current) <- result_key
    tested <- stage(base::paste("hypothesis test", contrast_name), msqrob2::hypothesisTest(
      object = fitted, contrast = current, overwrite = TRUE
    ))
    stage(base::paste("result extraction", contrast_name), {
      table <- SummarizedExperiment::rowData(tested)[[result_key]]
      if (base::is.null(table)) base::stop("No hypothesis table was returned.", call. = FALSE)
      result <- base::as.data.frame(table)
      feature_id <- base::rownames(result)
      if (base::is.null(feature_id) || base::anyNA(feature_id) ||
          base::any(!base::nzchar(feature_id)) || base::anyDuplicated(feature_id) ||
          !base::setequal(feature_id, base::rownames(matrix))) {
        base::stop("Hypothesis-table feature identifiers do not match the assay.", call. = FALSE)
      }
      feature_index <- base::match(feature_id, base::rownames(matrix))
      estimate <- ps_msqrob2_numeric_column(result, "logFC")
      std_error <- ps_msqrob2_numeric_column(result, "se")
      df <- ps_msqrob2_numeric_column(result, "df", required = FALSE)
      statistic <- ps_msqrob2_numeric_column(result, "t", required = FALSE)
      p_value <- ps_msqrob2_numeric_column(result, "pval")
      adjusted <- ps_msqrob2_numeric_column(result, "adjPval", required = FALSE)
      if (!"t" %in% base::names(result)) statistic <- estimate / std_error
      if (!"adjPval" %in% base::names(result)) adjusted <- stats::p.adjust(p_value, method = "BH")
      # Use posterior, not residual, degrees of freedom for moderated intervals.
      if (!"df" %in% base::names(result)) {
        models <- SummarizedExperiment::rowData(tested)[["msqrobModels"]]
        model_index <- base::match(feature_id, base::rownames(tested))
        if (!base::is.null(models)) {
          df <- base::vapply(model_index, function(j) {
            base::tryCatch(base::as.numeric(msqrob2::getDfPosterior(models[[j]])),
                           error = function(e) NA_real_)
          }, base::numeric(1))
        }
      }
      valid_df <- !base::is.na(df) & df > 0
      critical <- base::rep(NA_real_, base::length(df))
      critical[valid_df] <- stats::qt((1 + confidence) / 2, df = df[valid_df])
      issue <- base::rep(NA_character_, base::length(df))
      issue[!valid_df] <- "Posterior degrees of freedom unavailable; confidence interval omitted."
      failed <- !base::is.finite(estimate) | !base::is.finite(std_error) |
        std_error < 0 | !base::is.finite(p_value)
      issue[failed] <- "msqrob2 did not return an estimable test for this feature."
      ps_standardize_result(
        feature_id = feature_id, contrast = contrast_name, engine = "msqrob2",
        estimate = estimate, std_error = std_error, statistic = statistic, df = df,
        p_value = p_value, adj_p_value = adjusted,
        ci_low = estimate - critical * std_error,
        ci_high = estimate + critical * std_error,
        average_abundance = base::apply(matrix[feature_index, , drop = FALSE], 1L, ps_safe_mean),
        n_obs = base::rowSums(base::is.finite(matrix[feature_index, , drop = FALSE])),
        issue = issue
      )
    })
  })
  ps_bind_rows(rows)
}

ps_paired_groups <- function(design, contrast_matrix, column, tolerance = 1e-8) {
  group_matrix <- ps_group_contrast_matrix(design, contrast_matrix[, column, drop = FALSE])
  weights <- group_matrix[1L, ]
  nonzero <- which(abs(weights) > tolerance)
  if (length(nonzero) != 2L || !all(sort(sign(weights[nonzero])) == c(-1, 1))) {
    stop("Paired tests require a simple two-group contrast.", call. = FALSE)
  }
  list(
    positive = names(weights)[nonzero[which.max(weights[nonzero])]],
    negative = names(weights)[nonzero[which.min(weights[nonzero])]]
  )
}

ps_run_paired <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  metadata <- design$sample_data
  if (design$subject_var %notin% names(metadata)) {
    stop("Paired tests require a subject column.", call. = FALSE)
  }
  rows <- list()
  for (contrast_index in seq_len(ncol(contrast_matrix))) {
    groups <- ps_paired_groups(design, contrast_matrix, contrast_index)
    positive_meta <- metadata[as.character(metadata[[design$group_var]]) == groups$positive, , drop = FALSE]
    negative_meta <- metadata[as.character(metadata[[design$group_var]]) == groups$negative, , drop = FALSE]
    if (anyDuplicated(positive_meta[[design$subject_var]]) ||
        anyDuplicated(negative_meta[[design$subject_var]])) {
      stop(
        "Paired tests require exactly one observation per subject in each contrasted group.",
        call. = FALSE
      )
    }
    subjects <- intersect(
      as.character(positive_meta[[design$subject_var]]),
      as.character(negative_meta[[design$subject_var]])
    )
    positive_samples <- positive_meta$sample_id[match(subjects, positive_meta[[design$subject_var]])]
    negative_samples <- negative_meta$sample_id[match(subjects, negative_meta[[design$subject_var]])]
    feature_rows <- lapply(seq_len(nrow(matrix)), function(feature) {
      difference <- matrix[feature, positive_samples] - matrix[feature, negative_samples]
      difference <- difference[is.finite(difference)]
      if (length(difference) < 2L) {
        return(ps_standardize_result(
          feature_id = rownames(matrix)[feature],
          contrast = colnames(contrast_matrix)[contrast_index], engine = "paired_test",
          n_obs = length(difference), issue = "Fewer than two complete subject pairs"
        ))
      }
      test <- stats::t.test(difference, mu = 0, conf.level = confidence)
      ps_standardize_result(
        feature_id = rownames(matrix)[feature],
        contrast = colnames(contrast_matrix)[contrast_index], engine = "paired_test",
        estimate = unname(test$estimate),
        std_error = stats::sd(difference) / sqrt(length(difference)),
        statistic = unname(test$statistic), df = unname(test$parameter),
        p_value = test$p.value,
        ci_low = test$conf.int[1L], ci_high = test$conf.int[2L],
        average_abundance = ps_safe_mean(c(
          matrix[feature, positive_samples], matrix[feature, negative_samples]
        )),
        n_obs = length(difference)
      )
    })
    rows[[contrast_index]] <- ps_bind_rows(feature_rows)
  }
  ps_adjust_results(ps_bind_rows(rows))
}

# Keep numerical extraction inside the feature error handler. emmeans uses
# z.ratio/asymp.LCL/asymp.UCL when inference is asymptotic.
ps_mixed_result <- function(result, feature_id, average_abundance, n_obs) {
  result <- base::as.data.frame(result)
  if (base::nrow(result) == 0L) base::stop("Empty contrast summary.", call. = FALSE)
  column <- function(candidates, required = TRUE) {
    found <- candidates[candidates %in% base::names(result)]
    name <- if (base::length(found)) found[1L] else candidates[1L]
    ps_engine_numeric_column(result, name, required, context = "Mixed-effects")
  }
  estimate <- column("estimate")
  se <- column("SE")
  p_value <- column("p.value")
  issue <- base::rep(NA_character_, base::nrow(result))
  issue <- ps_append_issue(issue,
    !base::is.finite(estimate) | !base::is.finite(se) | se < 0 |
      !base::is.finite(p_value),
    "Mixed-effects contrast was not estimable for this feature.")
  ps_standardize_result(
    feature_id = base::rep(feature_id, base::nrow(result)),
    contrast = ps_result_column(result, "contrast", context = "Mixed-effects"),
    engine = "mixed_effects", estimate = estimate, std_error = se,
    statistic = column(base::c("t.ratio", "z.ratio")), df = column("df"),
    p_value = p_value,
    ci_low = column(base::c("lower.CL", "asymp.LCL")),
    ci_high = column(base::c("upper.CL", "asymp.UCL")),
    average_abundance = average_abundance, n_obs = n_obs, issue = issue
  )
}

ps_run_mixed <- function(matrix, design, contrast_matrix, confidence = 0.95) {
  ps_require("lmerTest", "mixed-effects differential abundance")
  ps_require("emmeans", "mixed-effects contrasts")
  if (!base::is.numeric(confidence) || base::length(confidence) != 1L ||
      !base::is.finite(confidence) || confidence <= 0 || confidence >= 1) {
    base::stop("Mixed-effects confidence must be a number between 0 and 1.", call. = FALSE)
  }
  matrix <- base::as.matrix(matrix)
  contrast_matrix <- base::as.matrix(contrast_matrix)
  if (!base::is.numeric(matrix) || !base::is.numeric(contrast_matrix) ||
      base::any(!base::is.finite(contrast_matrix))) {
    base::stop("Mixed-effects requires a numeric assay and finite numeric contrasts.", call. = FALSE)
  }
  if (!base::grepl("[|]", design$mixed_formula_text)) {
    base::stop(
      "The mixed-effects engine requires a random-effect term. Choose a paired, repeated-measures, or custom mixed design.",
      call. = FALSE
    )
  }
  aligned <- ps_align_differential_inputs(matrix, design)
  matrix <- aligned$matrix
  design <- aligned$design
  group_contrasts <- base::tryCatch(
    ps_group_contrast_matrix(design, contrast_matrix),
    error = function(e) base::stop("Mixed-effects [contrast setup]: ",
      base::conditionMessage(e), call. = FALSE)
  )
  rhs <- base::sub("^[[:space:]]*~", "", design$mixed_formula_text)
  formula <- stats::as.formula(base::paste("abundance ~", rhs))
  rows <- base::vector("list", base::nrow(matrix))
  for (feature in base::seq_len(base::nrow(matrix))) {
    stage <- "input preparation"
    data <- design$sample_data
    result <- base::tryCatch({
      data$abundance <- base::as.numeric(matrix[feature, data$sample_id])
      data <- data[base::is.finite(data$abundance), , drop = FALSE]
      stage <- "model fitting"
      fit <- lmerTest::lmer(formula, data = data, REML = FALSE)
      stage <- "estimated marginal means"
      means <- emmeans::emmeans(fit, specs = design$group_var)
      # Match contrast weights to the actual emmeans grid order.
      grid <- base::as.data.frame(means)
      levels <- base::as.character(grid[[design$group_var]])
      if (base::anyDuplicated(levels) ||
          !base::setequal(levels, base::colnames(group_contrasts))) {
        base::stop("Estimated group levels do not match the requested contrasts.", call. = FALSE)
      }
      contrast_methods <- base::lapply(base::seq_len(base::nrow(group_contrasts)),
        function(i) base::unname(group_contrasts[i, levels]))
      base::names(contrast_methods) <- base::rownames(group_contrasts)
      stage <- "contrast testing"
      tests <- emmeans::contrast(means, method = contrast_methods, adjust = "none")
      stage <- "contrast summary"
      table <- base::as.data.frame(base::summary(
        tests, infer = base::c(TRUE, TRUE), level = confidence, adjust = "none"
      ))
      stage <- "result extraction"
      ps_mixed_result(table, base::rownames(matrix)[feature],
                      ps_safe_mean(data$abundance), base::nrow(data))
    }, error = function(e) {
      ps_standardize_result(
        feature_id = base::rep(base::rownames(matrix)[feature], base::nrow(group_contrasts)),
        contrast = base::rownames(group_contrasts), engine = "mixed_effects",
        n_obs = base::nrow(data),
        issue = base::paste0("Mixed-effects [", stage, "]: ", base::conditionMessage(e))
      )
    })
    rows[[feature]] <- result
  }
  combined <- ps_adjust_results(ps_bind_rows(rows))
  if (base::nrow(combined) > 0L && !base::any(base::is.finite(combined$p_value))) {
    messages <- base::unique(combined$issue[!base::is.na(combined$issue)])
    base::stop("Mixed-effects returned no valid tests. ",
      base::paste(utils::head(messages, 3L), collapse = " | "), call. = FALSE)
  }
  combined
}

ps_run_anova <- function(matrix, design) {
  rhs <- sub("^[[:space:]]*~", "", design$fixed_formula_text)
  # ANOVA requires an intercept-based parameterization for conventional term tests.
  rhs <- sub("^0[[:space:]]*[+]", "", rhs)
  formula <- stats::as.formula(paste("abundance ~", rhs))
  rows <- vector("list", nrow(matrix))
  for (feature in seq_len(nrow(matrix))) {
    data <- design$sample_data
    data$abundance <- as.numeric(matrix[feature, data$sample_id])
    data <- data[is.finite(data$abundance), , drop = FALSE]
    table_value <- tryCatch(
      stats::anova(stats::lm(formula, data = data)),
      error = function(e) e
    )
    if (inherits(table_value, "error")) {
      rows[[feature]] <- ps_standardize_result(
        feature_id = rownames(matrix)[feature], contrast = "model",
        engine = "ANOVA_interaction", n_obs = nrow(data),
        issue = conditionMessage(table_value)
      )
      next
    }
    term_names <- rownames(table_value)
    keep <- term_names != "Residuals"
    rows[[feature]] <- ps_standardize_result(
      feature_id = rep(rownames(matrix)[feature], sum(keep)),
      contrast = term_names[keep], engine = "ANOVA_interaction",
      statistic = table_value$`F value`[keep],
      df = table_value$Df[keep],
      p_value = table_value$`Pr(>F)`[keep],
      average_abundance = ps_safe_mean(data$abundance), n_obs = nrow(data)
    )
  }
  ps_adjust_results(ps_bind_rows(rows))
}

ps_consensus_results <- function(results, fdr = 0.05, fold_change = 0.5) {
  if (nrow(results) == 0L) return(data.frame())
  key <- interaction(results$feature_id, results$contrast, drop = TRUE, lex.order = TRUE)
  groups <- split(seq_len(nrow(results)), key)
  ps_bind_rows(lapply(groups, function(index) {
    sub <- results[index, , drop = FALSE]
    valid <- is.finite(sub$estimate) & is.finite(sub$adj_p_value)
    significant <- valid & sub$adj_p_value < fdr & abs(sub$estimate) >= fold_change
    directions <- sign(sub$estimate[significant])
    data.frame(
      feature_id = sub$feature_id[1L],
      contrast = sub$contrast[1L],
      engines_tested = sum(valid),
      significant_votes = sum(significant),
      median_estimate = ps_safe_median(sub$estimate[valid]),
      direction_agreement = if (length(directions) == 0L) NA_real_ else
        max(mean(directions > 0), mean(directions < 0)),
      significant_engines = paste(sub$engine[significant], collapse = ", "),
      stringsAsFactors = FALSE
    )
  }))
}

ps_method_agreement <- function(results) {
  if (base::is.null(results) || base::nrow(results) == 0L) return(base::data.frame())
  valid <- results[is.finite(results$estimate), , drop = FALSE]
  if (nrow(valid) == 0L) return(data.frame())
  contrasts <- unique(valid$contrast)
  ps_bind_rows(lapply(contrasts, function(contrast) {
    sub <- valid[valid$contrast == contrast, , drop = FALSE]
    engines <- unique(sub$engine)
    if (length(engines) < 2L) return(NULL)
    pairs <- utils::combn(engines, 2L, simplify = FALSE)
    ps_bind_rows(lapply(pairs, function(pair) {
      a <- sub[sub$engine == pair[1L], c("feature_id", "estimate", "adj_p_value")]
      b <- sub[sub$engine == pair[2L], c("feature_id", "estimate", "adj_p_value")]
      names(a)[2:3] <- c("estimate_a", "fdr_a")
      names(b)[2:3] <- c("estimate_b", "fdr_b")
      merged <- merge(a, b, by = "feature_id")
      data.frame(
        contrast = contrast,
        engine_a = pair[1L], engine_b = pair[2L],
        shared_features = nrow(merged),
        estimate_correlation = if (nrow(merged) < 3L) NA_real_ else
          suppressWarnings(stats::cor(
            merged$estimate_a, merged$estimate_b, use = "pairwise.complete.obs"
          )),
        sign_agreement = if (nrow(merged) == 0L) NA_real_ else
          mean(sign(merged$estimate_a) == sign(merged$estimate_b), na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }))
  }))
}

ps_membership_patterns <- function(results, fdr = 0.05, fold_change = 0.5) {
  if (base::is.null(results) || base::nrow(results) == 0L) return(base::data.frame())
  significant <- results[
    is.finite(results$adj_p_value) & results$adj_p_value < fdr &
      is.finite(results$estimate) & abs(results$estimate) >= fold_change,
    , drop = FALSE
  ]
  if (nrow(significant) == 0L) return(data.frame())
  key <- interaction(significant$feature_id, significant$contrast, drop = TRUE)
  patterns <- vapply(split(significant$engine, key), function(x) {
    paste(sort(unique(x)), collapse = " + ")
  }, character(1))
  counts <- sort(table(patterns), decreasing = TRUE)
  data.frame(
    method_pattern = names(counts), proteins = as.integer(counts),
    stringsAsFactors = FALSE
  )
}

#' Summarize statistical-engine significance counts
#'
#' Counts are calculated independently for every engine and contrast. A protein
#' is counted once per engine/contrast, even if an engine returns duplicate rows.
#' The fixed raw and adjusted p-value cutoffs make the table directly comparable
#' across runs and do not replace the user-selected consensus FDR threshold.
#'
#' @param results Standardized differential-abundance results.
#' @return A data frame containing the number of proteins passing raw p-value
#'   cutoffs 0.05 and 0.01 and adjusted p-value cutoffs 0.05 and 0.01.
#' @export
ps_statistical_engine_comparison <- function(results) {
  empty <- data.frame(
    contrast = character(),
    engine = character(),
    proteins_tested = integer(),
    proteins_with_p_value = integer(),
    p_value_lt_0_05 = integer(),
    p_value_lt_0_01 = integer(),
    proteins_with_adjusted_p_value = integer(),
    adjusted_p_value_lt_0_05 = integer(),
    adjusted_p_value_lt_0_01 = integer(),
    stringsAsFactors = FALSE
  )
  if (!is.data.frame(results) || nrow(results) == 0L) return(empty)
  required <- c("feature_id", "contrast", "engine", "p_value", "adj_p_value")
  missing_columns <- setdiff(required, names(results))
  if (length(missing_columns) > 0L) {
    stop(
      "Differential results are missing required column(s): ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  engine_order <- unique(as.character(results$engine))
  contrast_order <- unique(as.character(results$contrast))
  group_key <- paste(results$contrast, results$engine, sep = "\r")
  rows <- lapply(split(seq_len(nrow(results)), factor(group_key, levels = unique(group_key))), function(index) {
    data <- results[index, , drop = FALSE]
    feature_id <- as.character(data$feature_id)
    valid_feature <- !is.na(feature_id) & nzchar(trimws(feature_id))
    p_value <- suppressWarnings(as.numeric(data$p_value))
    adjusted_p_value <- suppressWarnings(as.numeric(data$adj_p_value))
    count_unique <- function(keep) {
      length(unique(feature_id[valid_feature & !is.na(keep) & keep]))
    }
    data.frame(
      contrast = as.character(data$contrast[1L]),
      engine = as.character(data$engine[1L]),
      proteins_tested = length(unique(feature_id[valid_feature])),
      proteins_with_p_value = count_unique(is.finite(p_value)),
      p_value_lt_0_05 = count_unique(is.finite(p_value) & p_value < 0.05),
      p_value_lt_0_01 = count_unique(is.finite(p_value) & p_value < 0.01),
      proteins_with_adjusted_p_value = count_unique(is.finite(adjusted_p_value)),
      adjusted_p_value_lt_0_05 = count_unique(
        is.finite(adjusted_p_value) & adjusted_p_value < 0.05
      ),
      adjusted_p_value_lt_0_01 = count_unique(
        is.finite(adjusted_p_value) & adjusted_p_value < 0.01
      ),
      stringsAsFactors = FALSE
    )
  })
  out <- ps_bind_rows(rows)
  out <- out[order(
    match(out$contrast, contrast_order),
    match(out$engine, engine_order)
  ), , drop = FALSE]
  rownames(out) <- NULL
  out
}

ps_execute_differential_engine <- function(engine,
                                           matrix,
                                           design,
                                           contrast_matrix,
                                           confidence,
                                           engine_matrices) {
  value <- tryCatch(
    {
      engine_matrix <- engine_matrices[[engine]] %||% matrix
      engine_matrix <- engine_matrix[, rownames(design$matrix), drop = FALSE]
      switch(
        engine,
        limma = ps_run_limma(engine_matrix, design, contrast_matrix, confidence),
        proDA = ps_run_proda(engine_matrix, design, contrast_matrix, confidence),
        MSstats = ps_run_msstats(engine_matrix, design, contrast_matrix, confidence),
        msqrob2 = ps_run_msqrob2(engine_matrix, design, contrast_matrix, confidence),
        linear_model = ps_run_lm(engine_matrix, design, contrast_matrix, confidence),
        mixed_effects = ps_run_mixed(engine_matrix, design, contrast_matrix, confidence),
        paired_test = ps_run_paired(engine_matrix, design, contrast_matrix, confidence),
        ANOVA_interaction = ps_run_anova(engine_matrix, design)
      )
    },
    error = function(e) e
  )
  if (inherits(value, "error")) {
    return(list(engine = engine, result = NULL, error = conditionMessage(value)))
  }
  list(engine = engine, result = value, error = NULL)
}

ps_differential_worker_count <- function(n_tasks, workers = NULL) {
  if (n_tasks <= 1L) return(1L)
  if (is.null(workers)) {
    workers <- getOption("ProteoScopeR.parallel_workers", NULL)
  }
  if (is.null(workers)) {
    cores <- suppressWarnings(parallel::detectCores(logical = FALSE))
    if (length(cores) != 1L || !is.finite(cores) || cores < 1L) {
      cores <- suppressWarnings(parallel::detectCores(logical = TRUE))
    }
    if (length(cores) != 1L || !is.finite(cores) || cores < 1L) cores <- 1L
    workers <- max(1L, as.integer(cores))
  }
  if (!is.numeric(workers) || length(workers) != 1L ||
      !is.finite(workers) || workers < 1L) {
    stop("'workers' must be a single positive number.", call. = FALSE)
  }
  min(n_tasks, max(1L, as.integer(workers)))
}

ps_collect_differential_worker_objects <- function(seed, envir) {
  pending <- unique(seed)
  objects <- list()
  while (length(pending) > 0L) {
    name <- pending[1L]
    pending <- pending[-1L]
    if (name %in% names(objects) || !exists(name, envir = envir, inherits = FALSE)) next
    object <- get(name, envir = envir, inherits = FALSE)
    objects[name] <- list(object)
    if (is.function(object) && !is.primitive(object)) {
      referenced <- all.names(body(object), functions = TRUE, unique = TRUE)
      referenced <- referenced[vapply(referenced, function(candidate) {
        exists(candidate, envir = envir, inherits = FALSE) &&
          is.function(get(candidate, envir = envir, inherits = FALSE))
      }, logical(1))]
      pending <- unique(c(pending, setdiff(referenced, names(objects))))
    }
  }
  objects
}

ps_build_differential_psock_worker <- function() {
  source_environment <- environment(ps_execute_differential_engine)
  objects <- ps_collect_differential_worker_objects(
    "ps_execute_differential_engine",
    source_environment
  )
  worker_environment <- new.env(parent = globalenv())
  list2env(objects, envir = worker_environment)
  for (name in names(objects)) {
    object <- get(name, envir = worker_environment, inherits = FALSE)
    if (is.function(object) && !is.primitive(object) &&
        (identical(environment(object), source_environment) ||
          identical(environment(object), globalenv()))) {
      environment(object) <- worker_environment
      assign(name, object, envir = worker_environment)
    }
  }
  worker <- function(engine, engine_matrix, design, contrast_matrix, confidence) {
    ps_execute_differential_engine(
      engine = engine,
      matrix = engine_matrix,
      design = design,
      contrast_matrix = contrast_matrix,
      confidence = confidence,
      engine_matrices = list()
    )
  }
  environment(worker) <- worker_environment
  worker
}

ps_run_differential_engines <- function(engines,
                                        matrix,
                                        design,
                                        contrast_matrix,
                                        confidence,
                                        engine_matrices,
                                        workers = NULL) {
  worker_count <- ps_differential_worker_count(length(engines), workers)
  run_one <- function(engine) {
    ps_execute_differential_engine(
      engine, matrix, design, contrast_matrix, confidence, engine_matrices
    )
  }
  if (length(engines) <= 1L || worker_count <= 1L) {
    return(list(
      runs = lapply(engines, run_one),
      workers = 1L,
      strategy = "sequential"
    ))
  }
  if (identical(.Platform$OS.type, "windows")) {
    cluster <- parallel::makePSOCKcluster(worker_count)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(
      cluster,
      function(paths, log_dir) {
        .libPaths(paths)
        options(ProteoScopeR.log_dir = log_dir)
      },
      .libPaths(),
      if ("MSstats" %in% engines) ps_log_directory() else NULL
    )
    psock_worker <- ps_build_differential_psock_worker()
    task_matrices <- lapply(engines, function(engine) {
      engine_matrices[[engine]] %||% matrix
    })
    runs <- parallel::clusterMap(
      cluster,
      psock_worker,
      engines,
      task_matrices,
      MoreArgs = list(
        design = design,
        contrast_matrix = contrast_matrix,
        confidence = confidence
      ),
      RECYCLE = FALSE,
      SIMPLIFY = FALSE,
      USE.NAMES = FALSE
    )
    strategy <- "PSOCK"
  } else {
    runs <- parallel::mclapply(
      engines,
      run_one,
      mc.cores = worker_count,
      mc.preschedule = FALSE,
      mc.set.seed = TRUE,
      mc.silent = TRUE
    )
    strategy <- "fork"
  }
  list(runs = runs, workers = worker_count, strategy = strategy)
}

#' Run one or more differential-abundance engines
#'
#' @param matrix Log2 feature-by-sample matrix.
#' @param design Result from `build_design()`.
#' @param contrasts Character expressions or a contrast matrix.
#' @param engines One or more engines: limma, proDA, MSstats, msqrob2,
#'   linear_model, mixed_effects, paired_test, or ANOVA_interaction.
#' @param fdr Consensus FDR threshold.
#' @param fold_change Consensus absolute log2 fold-change threshold.
#' @param confidence Confidence interval level.
#' @param engine_matrices Optional named list of alternate matrices for specific
#'   engines. This allows missingness-aware engines such as proDA to receive the
#'   non-imputed normalized matrix while other engines receive an imputed matrix.
#' @param workers Maximum parallel workers when multiple engines are selected.
#'   The default uses the `ProteoScopeR.parallel_workers` option when set, or the
#'   detected number of physical CPU cores. Set to 1 for sequential execution.
#' @return Results, errors, consensus, agreement, and set-membership summaries.
#' @export
run_differential <- function(matrix,
                             design,
                             contrasts = NULL,
                             engines = c("limma", "linear_model"),
                             fdr = 0.05,
                             fold_change = 0.5,
                             confidence = 0.95,
                             engine_matrices = list(),
                             workers = NULL) {
  aligned <- ps_align_differential_inputs(matrix, design)
  matrix <- aligned$matrix
  design <- aligned$design
  contrast_matrix <- if (is.matrix(contrasts)) contrasts else
    build_contrast_matrix(contrasts, design)
  contrast_matrix <- contrast_matrix[colnames(design$matrix), , drop = FALSE]

  supported <- c(
    "limma", "proDA", "MSstats", "msqrob2", "linear_model",
    "mixed_effects", "paired_test", "ANOVA_interaction"
  )
  unknown <- setdiff(engines, supported)
  if (length(unknown) > 0L) {
    stop("Unknown engine(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  engines <- unique(engines)
  engine_runs <- ps_run_differential_engines(
    engines = engines,
    matrix = matrix,
    design = design,
    contrast_matrix = contrast_matrix,
    confidence = confidence,
    engine_matrices = engine_matrices,
    workers = workers
  )
  results <- list()
  errors <- list()
  for (i in seq_along(engine_runs$runs)) {
    value <- engine_runs$runs[[i]]
    engine <- engines[i]
    if (inherits(value, "try-error")) {
      errors[[engine]] <- as.character(value)
    } else if (!is.list(value) || is.null(value$engine)) {
      errors[[engine]] <- "The parallel worker returned an invalid result."
    } else if (!is.null(value$error)) {
      errors[[value$engine]] <- value$error
    } else {
      results[[value$engine]] <- value$result
    }
  }
  combined <- ps_bind_rows(results)
  if (base::is.null(combined) || base::nrow(combined) == 0L) {
    combined <- ps_empty_differential_results()
  }
  list(
    results = combined,
    by_engine = results,
    errors = errors,
    design = design,
    contrast_matrix = contrast_matrix,
    consensus = ps_consensus_results(combined, fdr, fold_change),
    agreement = ps_method_agreement(combined),
    membership = ps_membership_patterns(combined, fdr, fold_change),
    engine_comparison = ps_statistical_engine_comparison(combined),
    input_matrices = ps_bind_rows(lapply(names(results), function(engine) {
      m <- ps_align_differential_inputs(engine_matrices[[engine]] %||% matrix, design)$matrix
      # Hash values and identifiers only; preprocessing attributes may differ
      # even when engines received exactly the same numerical assay.
      data.frame(engine = engine, features = nrow(m), samples = ncol(m),
        missing_values = sum(!is.finite(m)),
        matrix_md5 = ps_object_md5(list(values = as.numeric(m),
          feature_id = rownames(m), sample_id = colnames(m))),
        stringsAsFactors = FALSE)
    })),
    thresholds = list(fdr = fdr, fold_change = fold_change, confidence = confidence),
    parallel = list(
      enabled = engine_runs$workers > 1L,
      workers = engine_runs$workers,
      strategy = engine_runs$strategy
    )
  )
}

ps_plot_volcano <- function(results, contrast, engine, fdr = 0.05, fold_change = 0.5) {
  data <- results[results$contrast == contrast & results$engine == engine, , drop = FALSE]
  data$status <- "Not significant"
  significant <- is.finite(data$adj_p_value) & data$adj_p_value < fdr &
    is.finite(data$estimate) & abs(data$estimate) >= fold_change
  data$status[significant & data$estimate > 0] <- "Up"
  data$status[significant & data$estimate < 0] <- "Down"
  data$minus_log10_fdr <- -log10(pmax(data$adj_p_value, .Machine$double.xmin))
  ggplot2::ggplot(data, ggplot2::aes(x = estimate, y = minus_log10_fdr, color = status)) +
    ggplot2::geom_point(alpha = 0.65, size = 1.5, na.rm = TRUE) +
    ggplot2::scale_color_manual(values = c(Down = "#226E9C", `Not significant` = "grey65", Up = "#B40426")) +
    ggplot2::geom_vline(xintercept = c(-fold_change, fold_change), linetype = 2) +
    ggplot2::geom_hline(yintercept = -log10(fdr), linetype = 2) +
    ggplot2::labs(x = "Log2 fold change", y = "-log10 FDR", color = NULL) +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_da_ma <- function(results, contrast, engine, fdr = 0.05) {
  data <- results[results$contrast == contrast & results$engine == engine, , drop = FALSE]
  data$significant <- is.finite(data$adj_p_value) & data$adj_p_value < fdr
  ggplot2::ggplot(data, ggplot2::aes(x = average_abundance, y = estimate, color = significant)) +
    ggplot2::geom_point(alpha = 0.6, size = 1.4, na.rm = TRUE) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::scale_color_manual(values = c(`FALSE` = "grey65", `TRUE` = "#B40426")) +
    ggplot2::labs(x = "Average log2 abundance", y = "Log2 fold change", color = "FDR significant") +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_confidence_intervals <- function(results, contrast, engine, top_n = 30L) {
  data <- results[results$contrast == contrast & results$engine == engine, , drop = FALSE]
  data <- data[order(data$adj_p_value, -abs(data$estimate)), , drop = FALSE]
  data <- utils::head(data[is.finite(data$ci_low) & is.finite(data$ci_high), , drop = FALSE], top_n)
  data$feature_id <- factor(data$feature_id, levels = rev(data$feature_id))
  ggplot2::ggplot(data, ggplot2::aes(x = estimate, y = feature_id)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high), height = 0.2) +
    ggplot2::geom_point(color = "#A23B72", size = 2) +
    ggplot2::labs(x = "Log2 fold change with confidence interval", y = NULL) +
    ggplot2::theme_minimal(base_size = 11)
}

ps_plot_pvalue_histogram <- function(results, contrast, engine) {
  data <- results[results$contrast == contrast & results$engine == engine, , drop = FALSE]
  ggplot2::ggplot(data, ggplot2::aes(x = p_value)) +
    ggplot2::geom_histogram(bins = 40, fill = "#226E9C", color = "white", na.rm = TRUE) +
    ggplot2::labs(x = "Raw p-value", y = "Proteins") +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_method_agreement <- function(results, contrast) {
  data <- results[results$contrast == contrast & is.finite(results$estimate), , drop = FALSE]
  engines <- unique(data$engine)
  if (length(engines) < 2L) stop("Select at least two successful engines.", call. = FALSE)
  wide <- Reduce(function(a, b) merge(a, b, by = "feature_id", all = TRUE), lapply(engines, function(engine) {
    out <- data[data$engine == engine, c("feature_id", "estimate")]
    names(out)[2L] <- engine
    out
  }))
  correlation <- suppressWarnings(stats::cor(
    wide[engines], use = "pairwise.complete.obs"
  ))
  ps_plot_matrix_heatmap(correlation, paste("Fold-change agreement:", contrast), limits = c(-1, 1))
}

ps_plot_membership <- function(membership) {
  if (nrow(membership) == 0L) stop("No significant set memberships at current thresholds.", call. = FALSE)
  membership <- membership[order(membership$proteins, decreasing = TRUE), , drop = FALSE]
  membership <- utils::head(membership, 25L)
  patterns <- membership$method_pattern
  engines <- sort(unique(trimws(unlist(strsplit(patterns, "[+]")))))
  grid <- expand.grid(
    method_pattern = patterns,
    engine = engines,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$selected <- mapply(function(pattern, engine) {
    engine %in% trimws(strsplit(pattern, "[+]")[[1L]])
  }, grid$method_pattern, grid$engine)
  grid$method_pattern <- factor(grid$method_pattern, levels = patterns)
  grid$y <- -match(grid$engine, rev(engines))
  selected <- grid[grid$selected, , drop = FALSE]
  bars <- membership
  bars$method_pattern <- factor(bars$method_pattern, levels = patterns)
  positive_breaks <- pretty(c(0, max(bars$proteins)), n = 4L)
  positive_breaks <- positive_breaks[positive_breaks >= 0]
  ggplot2::ggplot() +
    ggplot2::geom_col(
      data = bars,
      ggplot2::aes(x = method_pattern, y = proteins),
      fill = "#A23B72", width = 0.65
    ) +
    ggplot2::geom_point(
      data = grid,
      ggplot2::aes(x = method_pattern, y = y),
      color = "grey82", size = 2.5
    ) +
    ggplot2::geom_line(
      data = selected,
      ggplot2::aes(x = method_pattern, y = y, group = method_pattern),
      color = "#123B52", linewidth = 0.8
    ) +
    ggplot2::geom_point(
      data = selected,
      ggplot2::aes(x = method_pattern, y = y),
      color = "#123B52", size = 3
    ) +
    ggplot2::geom_hline(yintercept = 0, color = "grey45") +
    ggplot2::scale_y_continuous(
      breaks = c(-seq_along(engines), positive_breaks),
      labels = c(rev(engines), positive_breaks),
      expand = ggplot2::expansion(mult = c(0.05, 0.08))
    ) +
    ggplot2::labs(
      x = "Significant-engine intersection (top 25)",
      y = "Engines / protein-contrast count"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank()
    )
}

ps_plot_protein_diagnostics <- function(matrix, design, feature_id) {
  if (feature_id %notin% rownames(matrix)) stop("Unknown feature ID.", call. = FALSE)
  data <- design$sample_data
  data$abundance <- as.numeric(matrix[feature_id, data$sample_id])
  data$group_display <- as.character(data[[design$group_var]])
  ggplot2::ggplot(data, ggplot2::aes(x = group_display, y = abundance, color = group_display)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.2) +
    ggplot2::geom_point(size = 2.5, position = ggplot2::position_jitter(width = 0.08), na.rm = TRUE) +
    ggplot2::labs(x = design$group_var, y = "Log2 abundance", color = design$group_var, title = feature_id) +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_protein_model_residuals <- function(matrix, design, feature_id) {
  if (feature_id %notin% rownames(matrix)) stop("Unknown feature ID.", call. = FALSE)
  y <- as.numeric(matrix[feature_id, rownames(design$matrix)])
  x <- design$matrix
  observed <- is.finite(y) & stats::complete.cases(x)
  xi <- x[observed, , drop = FALSE]
  yi <- y[observed]
  if (length(yi) <= ncol(xi) || qr(xi)$rank < ncol(xi)) {
    stop("Too few observations or a local rank deficiency prevents residual diagnostics.", call. = FALSE)
  }
  fit <- stats::lm.fit(xi, yi)
  df <- length(yi) - fit$rank
  sigma <- sqrt(sum(fit$residuals^2) / df)
  q <- qr.Q(fit$qr, complete = FALSE)
  leverage <- rowSums(q^2)
  denominator <- pmax(1 - leverage, .Machine$double.eps)
  standardized <- if (is.finite(sigma) && sigma > 0) {
    fit$residuals / (sigma * sqrt(denominator))
  } else {
    rep(0, length(yi))
  }
  cooks <- standardized^2 * leverage / (fit$rank * denominator)
  metadata <- design$sample_data[match(rownames(xi), design$sample_data$sample_id), , drop = FALSE]
  data <- data.frame(
    sample_id = rownames(xi),
    fitted = as.numeric(fit$fitted.values),
    residual = as.numeric(fit$residuals),
    standardized_residual = standardized,
    cooks_distance = cooks,
    group = as.character(metadata[[design$group_var]]),
    stringsAsFactors = FALSE
  )
  ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = fitted, y = standardized_residual, color = group,
      size = cooks_distance, label = sample_id
    )
  ) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::geom_hline(yintercept = c(-2, 2), linetype = 3, color = "grey55") +
    ggplot2::geom_point(alpha = 0.8) +
    ggplot2::geom_text(vjust = -0.7, size = 3, show.legend = FALSE) +
    ggplot2::scale_size_continuous(range = c(2, 8)) +
    ggplot2::labs(
      x = "Fitted log2 abundance", y = "Standardized residual",
      color = design$group_var, size = "Cook's distance",
      title = paste(feature_id, "linear-model diagnostic")
    ) +
    ggplot2::theme_minimal(base_size = 11)
}

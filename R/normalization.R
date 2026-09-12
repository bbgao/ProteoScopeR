# =============================================================================
# File: normalization.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Normalization methods, comparisons, diagnostics, and plots.
# =============================================================================

ps_normalize_median <- function(matrix) {
  medians <- apply(matrix, 2L, ps_safe_median)
  target <- stats::median(medians[is.finite(medians)])
  sweep(matrix, 2L, medians - target, "-")
}

ps_normalize_global <- function(matrix) {
  log_totals <- apply(matrix, 2L, ps_log2_sum)
  target <- stats::median(log_totals[is.finite(log_totals)])
  sweep(matrix, 2L, log_totals - target, "-")
}

ps_normalize_quantile_na <- function(matrix) {
  pooled <- as.numeric(matrix)
  pooled <- pooled[is.finite(pooled)]
  if (length(pooled) < 10L) {
    stop("Too few observed values for quantile normalization.", call. = FALSE)
  }
  probabilities <- seq(0, 1, length.out = 2001L)
  reference <- as.numeric(stats::quantile(
    pooled, probs = probabilities, na.rm = TRUE, names = FALSE, type = 8
  ))
  out <- matrix
  for (column in seq_len(ncol(matrix))) {
    observed <- which(is.finite(matrix[, column]))
    if (length(observed) < 2L) {
      next
    }
    ranks <- rank(matrix[observed, column], ties.method = "average")
    percentiles <- (ranks - 0.5) / length(observed)
    out[observed, column] <- stats::approx(
      probabilities, reference, xout = percentiles,
      rule = 2, ties = "ordered"
    )$y
  }
  out
}

ps_reference_samples <- function(sample_data, reference_samples = NULL) {
  if (!is.null(reference_samples) && length(reference_samples) > 0L) {
    return(intersect(as.character(reference_samples), sample_data$sample_id))
  }
  if ("reference" %in% names(sample_data)) {
    flag <- ps_truthy(sample_data$reference)
    return(as.character(sample_data$sample_id[flag]))
  }
  character()
}

ps_reference_channel <- function(matrix, sample_data, batch_var, reference_samples) {
  references <- ps_reference_samples(sample_data, reference_samples)
  if (length(references) == 0L) {
    stop("Mark at least one reference channel in the design table.", call. = FALSE)
  }
  if (batch_var %notin% names(sample_data)) {
    stop("Reference-channel normalization requires a plex or batch column.", call. = FALSE)
  }
  batches <- unique(as.character(sample_data[[batch_var]]))
  out <- matrix
  for (batch in batches) {
    sample_ids <- sample_data$sample_id[as.character(sample_data[[batch_var]]) == batch]
    batch_references <- intersect(sample_ids, references)
    if (length(batch_references) == 0L) {
      stop("No reference channel was marked for ", batch_var, " '", batch, "'.", call. = FALSE)
    }
    reference_profile <- apply(matrix[, batch_references, drop = FALSE], 1L, ps_safe_median)
    out[, sample_ids] <- sweep(matrix[, sample_ids, drop = FALSE], 1L, reference_profile, "-")
  }
  out
}

ps_internal_reference_scaling <- function(matrix, sample_data, batch_var, reference_samples) {
  references <- ps_reference_samples(sample_data, reference_samples)
  if (length(references) == 0L) {
    stop("Internal-reference scaling requires marked bridge/reference channels.", call. = FALSE)
  }
  if (batch_var %notin% names(sample_data)) {
    stop("Internal-reference scaling requires a plex or batch column.", call. = FALSE)
  }
  batches <- unique(as.character(sample_data[[batch_var]]))
  bridge_profiles <- base::matrix(
    NA_real_, nrow = nrow(matrix), ncol = length(batches),
    dimnames = list(rownames(matrix), batches)
  )
  for (batch in batches) {
    batch_samples <- sample_data$sample_id[as.character(sample_data[[batch_var]]) == batch]
    batch_references <- intersect(batch_samples, references)
    if (length(batch_references) == 0L) {
      stop("No internal reference was marked for ", batch_var, " '", batch, "'.", call. = FALSE)
    }
    bridge_profiles[, batch] <- apply(
      matrix[, batch_references, drop = FALSE], 1L, ps_safe_median
    )
  }
  global_bridge <- apply(bridge_profiles, 1L, ps_safe_mean)
  out <- matrix
  for (batch in batches) {
    batch_samples <- sample_data$sample_id[as.character(sample_data[[batch_var]]) == batch]
    correction <- bridge_profiles[, batch] - global_bridge
    out[, batch_samples] <- sweep(matrix[, batch_samples, drop = FALSE], 1L, correction, "-")
  }
  out
}

ps_batch_adjust <- function(matrix, sample_data, batch_var, group_var) {
  if (batch_var %notin% names(sample_data)) {
    stop("Batch-aware normalization requires a batch column.", call. = FALSE)
  }
  batch <- factor(sample_data[[batch_var]])
  if (nlevels(batch) < 2L) {
    return(matrix)
  }
  design <- NULL
  if (group_var %in% names(sample_data)) {
    design <- stats::model.matrix(~ 0 + factor(sample_data[[group_var]]))
  }
  batch_matrix <- stats::model.matrix(~ batch)
  group_matrix <- if (is.null(design)) base::matrix(1, nrow = ncol(matrix), ncol = 1L) else design
  full <- cbind(group_matrix, batch_matrix[, -1L, drop = FALSE])
  if (qr(full)$rank < ncol(full)) {
    stop(
      "Batch-aware adjustment is not identifiable because batch is confounded with the retained group design.",
      call. = FALSE
    )
  }
  if (requireNamespace("limma", quietly = TRUE)) {
    return(limma::removeBatchEffect(matrix, batch = batch, design = design))
  }

  # Dependency-free fallback: estimate batch coefficients while retaining group.
  batch_columns <- seq.int(ncol(group_matrix) + 1L, ncol(full))
  out <- matrix
  for (feature in seq_len(nrow(matrix))) {
    y <- matrix[feature, ]
    observed <- is.finite(y) & stats::complete.cases(full)
    if (sum(observed) <= qr(full[observed, , drop = FALSE])$rank) {
      next
    }
    fit <- stats::lm.fit(full[observed, , drop = FALSE], y[observed])
    correction <- full[observed, batch_columns, drop = FALSE] %*% fit$coefficients[batch_columns]
    out[feature, observed] <- y[observed] - as.numeric(correction)
  }
  out
}

#' Normalize a log2 proteomics assay
#'
#' @param matrix Log2 feature-by-sample matrix.
#' @param method Normalization method.
#' @param sample_data Aligned sample metadata.
#' @param group_var Biological group column retained in batch adjustment.
#' @param batch_var Batch or plex column.
#' @param reference_samples Optional reference-channel sample identifiers.
#' @return Normalized matrix with method notes as attributes.
#' @export
normalize_proteomics <- function(matrix,
                                 method = c(
                                   "none", "median", "global_scaling", "quantile",
                                   "vsn", "cyclic_loess", "internal_reference_scaling",
                                   "reference_channel", "batch_aware"
                                 ),
                                 sample_data = NULL,
                                 group_var = "group",
                                 batch_var = "batch",
                                 reference_samples = NULL) {
  method <- match.arg(method)
  matrix <- as.matrix(matrix)
  storage.mode(matrix) <- "double"
  if (is.null(sample_data)) {
    sample_data <- default_sample_metadata(colnames(matrix))
  }
  sample_data <- sample_data[match(colnames(matrix), sample_data$sample_id), , drop = FALSE]
  if (anyNA(sample_data$sample_id)) {
    stop("Sample metadata is not aligned with the matrix.", call. = FALSE)
  }

  note <- switch(
    method,
    none = "No between-sample normalization was applied.",
    median = "Column medians were aligned on the log2 scale.",
    global_scaling = "Total signal was aligned using stable log2 sum scaling.",
    quantile = "Observed values were mapped to a common pooled quantile reference.",
    vsn = "Variance-stabilizing normalization was fitted with vsn.",
    cyclic_loess = "Cyclic loess normalization was fitted with limma.",
    internal_reference_scaling = "TMT plexes were aligned using internal reference channels.",
    reference_channel = "Each TMT channel was expressed relative to its within-plex reference profile.",
    batch_aware = paste(
      "Batch effects were removed while retaining the group design.",
      "Use this output for visualization/sensitivity; include batch in the inferential model."
    )
  )

  out <- switch(
    method,
    none = matrix,
    median = ps_normalize_median(matrix),
    global_scaling = ps_normalize_global(matrix),
    quantile = {
      if (requireNamespace("preprocessCore", quietly = TRUE) && !anyNA(matrix)) {
        normalized <- preprocessCore::normalize.quantiles(matrix, copy = TRUE)
        dimnames(normalized) <- dimnames(matrix)
        normalized
      } else {
        ps_normalize_quantile_na(matrix)
      }
    },
    vsn = {
      ps_require("vsn", "variance-stabilizing normalization")
      ps_require("Biobase", "variance-stabilizing normalization")
      raw <- 2^matrix
      fit <- vsn::vsn2(raw)
      normalized <- Biobase::exprs(fit)
      dimnames(normalized) <- dimnames(matrix)
      normalized
    },
    cyclic_loess = {
      ps_require("limma", "cyclic loess normalization")
      limma::normalizeBetweenArrays(matrix, method = "cyclicloess")
    },
    internal_reference_scaling = ps_internal_reference_scaling(
      matrix, sample_data, batch_var, reference_samples
    ),
    reference_channel = ps_reference_channel(
      matrix, sample_data, batch_var, reference_samples
    ),
    batch_aware = ps_batch_adjust(matrix, sample_data, batch_var, group_var)
  )
  dimnames(out) <- dimnames(matrix)
  attr(out, "normalization_method") <- method
  attr(out, "normalization_note") <- note
  out
}

ps_within_group_cv <- function(matrix, sample_data, group_var) {
  if (group_var %notin% names(sample_data)) {
    return(NA_real_)
  }
  raw <- 2^matrix
  groups <- unique(as.character(sample_data[[group_var]]))
  values <- unlist(lapply(groups, function(group) {
    samples <- sample_data$sample_id[as.character(sample_data[[group_var]]) == group]
    if (length(samples) < 2L) {
      return(numeric())
    }
    sub <- raw[, samples, drop = FALSE]
    means <- apply(sub, 1L, ps_safe_mean)
    sds <- apply(sub, 1L, ps_safe_sd)
    sds / means
  }), use.names = FALSE)
  values <- values[is.finite(values) & values >= 0]
  if (length(values) == 0L) NA_real_ else stats::median(values)
}

ps_mean_variance_correlation <- function(matrix) {
  means <- apply(matrix, 1L, ps_safe_mean)
  variances <- apply(matrix, 1L, function(x) {
    if (sum(is.finite(x)) < 2L) NA_real_ else stats::var(x, na.rm = TRUE)
  })
  keep <- is.finite(means) & is.finite(variances)
  if (sum(keep) < 5L) return(NA_real_)
  unname(suppressWarnings(stats::cor(
    means[keep], variances[keep], method = "spearman"
  )))
}

ps_median_correlation <- function(matrix) {
  correlation <- suppressWarnings(stats::cor(matrix, use = "pairwise.complete.obs"))
  values <- correlation[lower.tri(correlation)]
  values <- values[is.finite(values)]
  if (length(values) == 0L) NA_real_ else stats::median(values)
}

ps_pca_batch_r2 <- function(matrix, sample_data, batch_var) {
  if (batch_var %notin% names(sample_data) || length(unique(sample_data[[batch_var]])) < 2L) {
    return(NA_real_)
  }
  filled <- matrix
  row_medians <- apply(filled, 1L, ps_safe_median)
  fallback <- stats::median(as.numeric(filled), na.rm = TRUE)
  row_medians[!is.finite(row_medians)] <- fallback
  for (column in seq_len(ncol(filled))) {
    missing <- !is.finite(filled[, column])
    filled[missing, column] <- row_medians[missing]
  }
  keep <- apply(filled, 1L, function(x) {
    value <- stats::sd(x)
    is.finite(value) && value > 0
  })
  if (sum(keep) < 2L) return(NA_real_)
  pca <- stats::prcomp(t(filled[keep, , drop = FALSE]), center = TRUE, scale. = FALSE)
  batch <- factor(sample_data[[batch_var]])
  pcs <- seq_len(min(2L, ncol(pca$x)))
  r2 <- vapply(pcs, function(i) {
    summary(stats::lm(pca$x[, i] ~ batch))$r.squared
  }, numeric(1))
  mean(r2)
}

ps_quick_da_count <- function(matrix, sample_data, group_var, fdr = 0.05) {
  if (group_var %notin% names(sample_data)) return(NA_integer_)
  groups <- unique(as.character(sample_data[[group_var]]))
  if (length(groups) < 2L) return(NA_integer_)
  a <- sample_data$sample_id[as.character(sample_data[[group_var]]) == groups[1L]]
  b <- sample_data$sample_id[as.character(sample_data[[group_var]]) == groups[2L]]
  result <- t(vapply(seq_len(nrow(matrix)), function(i) {
    x <- matrix[i, a]
    y <- matrix[i, b]
    x <- x[is.finite(x)]
    y <- y[is.finite(y)]
    if (length(x) < 2L || length(y) < 2L) return(c(effect = NA, p = NA))
    test <- tryCatch(stats::t.test(y, x), error = function(e) NULL)
    if (is.null(test)) return(c(effect = NA, p = NA))
    c(effect = mean(y) - mean(x), p = test$p.value)
  }, numeric(2)))
  adjusted <- stats::p.adjust(result[, "p"], method = "BH")
  sum(is.finite(adjusted) & adjusted < fdr & abs(result[, "effect"]) >= 0.5)
}

#' Compare normalization methods without declaring a universal winner
#'
#' @param matrix Log2 feature-by-sample matrix.
#' @param sample_data Aligned sample metadata.
#' @param methods Methods passed to `normalize_proteomics()`.
#' @param group_var Biological group column.
#' @param batch_var Batch column.
#' @param reference_samples Optional reference samples.
#' @return Lists of normalized matrices, metrics, notes, and errors.
#' @export
compare_normalizations <- function(matrix,
                                   sample_data,
                                   methods = c("none", "median", "global_scaling", "quantile"),
                                   group_var = "group",
                                   batch_var = "batch",
                                   reference_samples = NULL) {
  matrix <- as.matrix(matrix)
  sample_data <- sample_data[match(colnames(matrix), sample_data$sample_id), , drop = FALSE]
  if (anyNA(sample_data$sample_id)) {
    stop("Sample metadata is not aligned with the matrix.", call. = FALSE)
  }
  matrices <- list()
  rows <- list()
  errors <- list()
  before_medians <- apply(matrix, 2L, ps_safe_median)
  for (method in unique(methods)) {
    result <- tryCatch(
      normalize_proteomics(
        matrix, method = method, sample_data = sample_data,
        group_var = group_var, batch_var = batch_var,
        reference_samples = reference_samples
      ),
      error = function(e) e
    )
    if (inherits(result, "error")) {
      errors[[method]] <- conditionMessage(result)
      rows[[method]] <- data.frame(
        method = method,
        status = "unavailable",
        median_within_group_cv = NA_real_,
        pca_batch_r2 = NA_real_,
        mean_variance_spearman = NA_real_,
        median_sample_correlation = NA_real_,
        median_distribution_shift = NA_real_,
        differential_proteins = NA_integer_,
        note = conditionMessage(result),
        stringsAsFactors = FALSE
      )
      next
    }
    matrices[[method]] <- result
    after_medians <- apply(result, 2L, ps_safe_median)
    rows[[method]] <- data.frame(
      method = method,
      status = "ok",
      median_within_group_cv = ps_within_group_cv(result, sample_data, group_var),
      pca_batch_r2 = ps_pca_batch_r2(result, sample_data, batch_var),
      mean_variance_spearman = ps_mean_variance_correlation(result),
      median_sample_correlation = ps_median_correlation(result),
      median_distribution_shift = stats::median(abs(after_medians - before_medians), na.rm = TRUE),
      differential_proteins = ps_quick_da_count(result, sample_data, group_var),
      note = attr(result, "normalization_note") %||% "",
      stringsAsFactors = FALSE
    )
  }
  list(
    matrices = matrices,
    metrics = ps_bind_rows(rows),
    errors = errors,
    settings = list(methods = unique(methods), group_var = group_var,
      batch_var = batch_var, reference_samples = reference_samples),
    guidance = paste(
      "Use the recommendation as a starting point, then confirm it against the",
      "experimental design, distribution plots, within-group variability, and PCA.",
      "The number of differential proteins is a sensitivity check and is never used",
      "to select a normalization method."
    )
  )
}

ps_recommend_normalization <- function(comparison,
                                       preferred_method = "median") {
  fallback <- list(
    method = preferred_method,
    rationale = paste(
      "Median normalization is the default for log2 label-free proteomics when",
      "most proteins are not expected to shift in the same direction."
    ),
    primary_evidence = paste(
      "Prioritize low within-group CV, then confirm aligned distributions and",
      "preserved biological separation in PCA."
    )
  )
  if (is.null(comparison) || is.null(comparison$metrics)) {
    return(fallback)
  }

  metrics <- comparison$metrics
  metrics <- metrics[
    metrics$status == "ok" &
      metrics$method %in% c(
        "none", "median", "global_scaling", "quantile",
        "vsn", "cyclic_loess"
      ),
    ,
    drop = FALSE
  ]
  if (nrow(metrics) == 0L) {
    available <- names(comparison$matrices)
    if (length(available) > 0L) {
      fallback$method <- available[1L]
      fallback$rationale <- paste(
        "The usual label-free candidates were unavailable;",
        "the first successfully computed method is shown as a starting point."
      )
    }
    return(fallback)
  }

  rank_metric <- function(x, decreasing = FALSE) {
    out <- rep((nrow(metrics) + 1) / 2, nrow(metrics))
    finite <- is.finite(x)
    if (any(finite)) {
      values <- if (isTRUE(decreasing)) -x[finite] else x[finite]
      out[finite] <- rank(values, ties.method = "average")
    }
    out
  }

  score <-
    3 * rank_metric(metrics$median_within_group_cv) +
    1.5 * rank_metric(abs(metrics$mean_variance_spearman)) +
    rank_metric(metrics$median_sample_correlation, decreasing = TRUE) +
    0.5 * rank_metric(metrics$median_distribution_shift)

  # Prefer the robust default when its diagnostic score is essentially tied.
  best_score <- min(score, na.rm = TRUE)
  near_best <- which(score <= best_score + 0.5)
  preferred <- which(metrics$method == preferred_method)
  selected <- if (length(preferred) > 0L && preferred %in% near_best) {
    preferred
  } else {
    which.min(score)
  }
  method <- metrics$method[selected]

  list(
    method = method,
    rationale = paste0(
      "Data-guided starting method: ", gsub("_", " ", method),
      ". It gives the strongest combined balance of within-group CV,",
      " mean-variance dependence, sample correlation, and distributional change",
      " among the successfully compared label-free methods."
    ),
    primary_evidence = paste(
      "The comparison table and within-group CV are the primary quantitative",
      "evidence. Confirm that PCA retains biological structure and does not merely",
      "erase batch separation caused by a confounded design."
    )
  )
}

# =============================================================================
# File: qc.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Quality-control metrics, filtering logic, and visualizations.
# =============================================================================

ps_fill_feature_medians <- function(matrix) {
  out <- matrix
  row_medians <- apply(out, 1L, ps_safe_median)
  fallback <- stats::median(as.numeric(out), na.rm = TRUE)
  row_medians[!is.finite(row_medians)] <- fallback
  for (column in seq_len(ncol(out))) {
    missing <- !is.finite(out[, column])
    out[missing, column] <- row_medians[missing]
  }
  out
}

ps_pca <- function(matrix, max_features = 5000L) {
  variances <- apply(matrix, 1L, function(x) {
    if (sum(is.finite(x)) < 2L) 0 else stats::var(x, na.rm = TRUE)
  })
  keep <- which(is.finite(variances) & variances > 0)
  if (length(keep) < 2L) {
    stop("At least two variable features are required for PCA.", call. = FALSE)
  }
  if (length(keep) > max_features) {
    keep <- keep[order(variances[keep], decreasing = TRUE)[seq_len(max_features)]]
  }
  filled <- ps_fill_feature_medians(matrix[keep, , drop = FALSE])
  stats::prcomp(t(filled), center = TRUE, scale. = FALSE)
}

ps_pairwise_sample_distance <- function(matrix) {
  samples <- colnames(matrix)
  out <- base::matrix(0, nrow = length(samples), ncol = length(samples),
                      dimnames = list(samples, samples))
  for (i in seq_along(samples)) {
    for (j in seq_len(i - 1L)) {
      keep <- is.finite(matrix[, i]) & is.finite(matrix[, j])
      distance <- if (sum(keep) < 2L) {
        NA_real_
      } else {
        sqrt(mean((matrix[keep, i] - matrix[keep, j])^2))
      }
      out[i, j] <- distance
      out[j, i] <- distance
    }
  }
  out
}

#' Filter proteins or other assay features by observed-value detection rate
#'
#' Detection is defined from finite values in the original analysis-scale assay.
#' The function must therefore be used before normalization and imputation.
#'
#' @param matrix Numeric feature-by-sample matrix.
#' @param sample_data Sample metadata aligned through `sample_id`.
#' @param rule Detection rule: `overall` or `any_group`.
#' @param overall_min Minimum proportion detected across all samples.
#' @param group_min Minimum proportion detected within at least one group.
#' @param group_var Biological-group metadata column.
#' @return A list containing the filtered matrix, keep vector, feature-level
#'   detection metrics, group detection rates, and a filter summary.
ps_filter_by_detection <- function(matrix,
                                   sample_data,
                                   rule = c("overall", "any_group"),
                                   overall_min = 0.20,
                                   group_min = 0.70,
                                   group_var = "group") {
  rule <- match.arg(rule)
  matrix <- as.matrix(matrix)
  storage.mode(matrix) <- "double"

  if (nrow(matrix) == 0L || ncol(matrix) == 0L) {
    stop("Detection filtering requires a non-empty feature-by-sample matrix.",
         call. = FALSE)
  }
  if (is.null(rownames(matrix)) || is.null(colnames(matrix))) {
    stop("Detection filtering requires feature and sample identifiers.",
         call. = FALSE)
  }
  if (!is.numeric(overall_min) || length(overall_min) != 1L ||
      !is.finite(overall_min) || overall_min < 0 || overall_min > 1) {
    stop("overall_min must be a single proportion between 0 and 1.",
         call. = FALSE)
  }
  if (!is.numeric(group_min) || length(group_min) != 1L ||
      !is.finite(group_min) || group_min < 0 || group_min > 1) {
    stop("group_min must be a single proportion between 0 and 1.",
         call. = FALSE)
  }

  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE)
  if ("sample_id" %notin% names(sample_data)) {
    stop("Sample metadata must contain a sample_id column.", call. = FALSE)
  }
  sample_data <- sample_data[
    match(colnames(matrix), as.character(sample_data$sample_id)),
    ,
    drop = FALSE
  ]
  if (anyNA(sample_data$sample_id)) {
    stop("Sample metadata is not aligned with the assay columns.",
         call. = FALSE)
  }

  detected <- is.finite(matrix)
  overall_rate <- rowMeans(detected)
  overall_count <- rowSums(detected)
  group_rates <- base::matrix(
    numeric(),
    nrow = nrow(matrix),
    ncol = 0L,
    dimnames = list(rownames(matrix), character())
  )

  if (identical(rule, "any_group")) {
    if (is.null(group_var) || length(group_var) != 1L ||
        !nzchar(group_var) || group_var %notin% names(sample_data)) {
      stop(
        "The within-group detection rule requires a biological-group column.",
        call. = FALSE
      )
    }
    group_values <- trimws(as.character(sample_data[[group_var]]))
    valid_group <- !is.na(group_values) & nzchar(group_values)
    if (!all(valid_group)) {
      stop(
        "The biological-group column contains missing or blank values.",
        call. = FALSE
      )
    }
    groups <- unique(group_values)
    if (length(groups) == 0L) {
      stop("No biological groups are available for detection filtering.",
           call. = FALSE)
    }
    group_rates <- vapply(groups, function(group) {
      rowMeans(detected[, group_values == group, drop = FALSE])
    }, numeric(nrow(matrix)))
    if (is.null(dim(group_rates))) {
      group_rates <- base::matrix(
        group_rates,
        nrow = nrow(matrix),
        dimnames = list(rownames(matrix), groups)
      )
    } else {
      rownames(group_rates) <- rownames(matrix)
      colnames(group_rates) <- groups
    }
  }

  max_group_rate <- if (ncol(group_rates) == 0L) {
    rep(NA_real_, nrow(matrix))
  } else {
    apply(group_rates, 1L, max)
  }
  best_group <- if (ncol(group_rates) == 0L) {
    rep(NA_character_, nrow(matrix))
  } else {
    colnames(group_rates)[max.col(group_rates, ties.method = "first")]
  }
  keep <- if (identical(rule, "overall")) {
    overall_rate >= overall_min
  } else {
    max_group_rate >= group_min
  }
  names(keep) <- rownames(matrix)

  feature_metrics <- data.frame(
    feature_id = rownames(matrix),
    detected_samples = overall_count,
    total_samples = ncol(matrix),
    overall_detection_rate = overall_rate,
    maximum_group_detection_rate = max_group_rate,
    best_detected_group = best_group,
    retained = keep,
    stringsAsFactors = FALSE
  )
  summary <- data.frame(
    rule = rule,
    group_variable = if (identical(rule, "any_group")) group_var else NA_character_,
    threshold_percent = 100 * if (identical(rule, "overall")) overall_min else group_min,
    features_before = nrow(matrix),
    features_retained = sum(keep),
    features_removed = sum(!keep),
    retained_percent = 100 * mean(keep),
    stringsAsFactors = FALSE
  )

  list(
    matrix = matrix[keep, , drop = FALSE],
    keep = keep,
    feature_metrics = feature_metrics,
    group_detection_rates = group_rates,
    summary = summary,
    rule = rule,
    overall_min = overall_min,
    group_min = group_min,
    group_var = if (identical(rule, "any_group")) group_var else NULL
  )
}

#' Compute sample-level proteomics quality metrics
#' @param matrix Log2 feature-by-sample matrix.
#' @param sample_data Aligned sample metadata.
#' @param feature_data Optional feature annotations.
#' @param group_var Biological group column.
#' @return One row per sample with robust outlier scores.
#' @export
compute_sample_qc <- function(matrix,
                              sample_data,
                              feature_data = NULL,
                              group_var = "group") {
  matrix <- as.matrix(matrix)
  sample_data <- sample_data[match(colnames(matrix), sample_data$sample_id), , drop = FALSE]
  correlations <- suppressWarnings(stats::cor(matrix, use = "pairwise.complete.obs"))
  median_correlation <- vapply(seq_len(ncol(matrix)), function(i) {
    values <- correlations[i, -i]
    values <- values[is.finite(values)]
    if (length(values) == 0L) NA_real_ else stats::median(values)
  }, numeric(1))
  group_consistency <- rep(NA_real_, ncol(matrix))
  if (group_var %in% names(sample_data)) {
    for (i in seq_len(ncol(matrix))) {
      same_group <- which(
        as.character(sample_data[[group_var]]) == as.character(sample_data[[group_var]][i])
      )
      same_group <- setdiff(same_group, i)
      values <- correlations[i, same_group]
      values <- values[is.finite(values)]
      group_consistency[i] <- if (length(values) == 0L) NA_real_ else stats::median(values)
    }
  }

  pca_distance <- rep(NA_real_, ncol(matrix))
  if (ncol(matrix) >= 3L) {
    pca <- tryCatch(ps_pca(matrix), error = function(e) NULL)
    if (!is.null(pca)) {
      n_pc <- min(3L, ncol(pca$x))
      scores <- pca$x[, seq_len(n_pc), drop = FALSE]
      center <- apply(scores, 2L, stats::median, na.rm = TRUE)
      scale <- apply(scores, 2L, stats::mad, na.rm = TRUE)
      scale[!is.finite(scale) | scale == 0] <- 1
      pca_distance <- sqrt(rowSums(sweep(sweep(scores, 2L, center, "-"), 2L, scale, "/")^2))
    }
  }

  contaminant_percentage <- rep(NA_real_, ncol(matrix))
  if (!is.null(feature_data) && "contaminant" %in% names(feature_data)) {
    contaminant <- ps_truthy(feature_data$contaminant)
    contaminant_signal <- colSums(2^matrix[contaminant, , drop = FALSE], na.rm = TRUE)
    total_signal <- colSums(2^matrix, na.rm = TRUE)
    contaminant_percentage <- 100 * contaminant_signal / total_signal
  }

  metrics <- data.frame(
    sample_id = colnames(matrix),
    identified_features = colSums(is.finite(matrix)),
    missing_percent = 100 * colMeans(!is.finite(matrix)),
    median_intensity = apply(matrix, 2L, ps_safe_median),
    variance = apply(matrix, 2L, function(x) {
      if (sum(is.finite(x)) < 2L) NA_real_ else stats::var(x, na.rm = TRUE)
    }),
    total_log2_signal = apply(matrix, 2L, ps_log2_sum),
    median_correlation = median_correlation,
    replicate_consistency = group_consistency,
    pca_robust_distance = pca_distance,
    contaminant_percent = contaminant_percentage,
    stringsAsFactors = FALSE
  )
  z_missing <- abs(ps_robust_z(metrics$missing_percent))
  z_median <- abs(ps_robust_z(metrics$median_intensity))
  z_corr <- pmax(0, -ps_robust_z(metrics$median_correlation))
  z_pca <- pmax(0, ps_robust_z(metrics$pca_robust_distance))
  components <- cbind(z_missing, z_median, z_corr, z_pca)
  components[!is.finite(components)] <- 0
  metrics$outlier_score <- sqrt(rowMeans(components^2))
  metrics$outlier_flag <- metrics$outlier_score >= 2.5
  cbind(metrics, sample_data[, setdiff(names(sample_data), "sample_id"), drop = FALSE])
}

#' Compute feature-level proteomics quality metrics
#' @param matrix Log2 feature-by-sample matrix.
#' @param sample_data Aligned sample metadata.
#' @param feature_data Optional feature annotations.
#' @param group_var Biological group column.
#' @return One row per feature.
#' @export
compute_feature_qc <- function(matrix,
                               sample_data,
                               feature_data = NULL,
                               group_var = "group") {
  matrix <- as.matrix(matrix)
  raw <- 2^matrix
  mean_raw <- apply(raw, 1L, ps_safe_mean)
  sd_raw <- apply(raw, 1L, ps_safe_sd)
  overall_cv <- sd_raw / mean_raw

  within_group_cv <- rep(NA_real_, nrow(matrix))
  if (group_var %in% names(sample_data)) {
    groups <- unique(as.character(sample_data[[group_var]]))
    cv_matrix <- vapply(groups, function(group) {
      samples <- sample_data$sample_id[as.character(sample_data[[group_var]]) == group]
      if (length(samples) < 2L) {
        return(rep(NA_real_, nrow(matrix)))
      }
      sub <- raw[, samples, drop = FALSE]
      apply(sub, 1L, ps_safe_sd) / apply(sub, 1L, ps_safe_mean)
    }, numeric(nrow(matrix)))
    if (is.null(dim(cv_matrix))) {
      cv_matrix <- base::matrix(cv_matrix, ncol = 1L)
    }
    within_group_cv <- apply(cv_matrix, 1L, ps_safe_median)
  }

  metrics <- data.frame(
    feature_id = rownames(matrix),
    detected_samples = rowSums(is.finite(matrix)),
    detection_frequency = rowMeans(is.finite(matrix)),
    missing_percent = 100 * rowMeans(!is.finite(matrix)),
    mean_log2_intensity = apply(matrix, 1L, ps_safe_mean),
    sd_log2_intensity = apply(matrix, 1L, ps_safe_sd),
    variance_log2 = apply(matrix, 1L, function(x) {
      if (sum(is.finite(x)) < 2L) NA_real_ else stats::var(x, na.rm = TRUE)
    }),
    cv_raw = overall_cv,
    median_within_group_cv = within_group_cv,
    stringsAsFactors = FALSE
  )
  if (!is.null(feature_data)) {
    feature_data <- feature_data[match(metrics$feature_id, feature_data$feature_id), , drop = FALSE]
    extra <- feature_data[, setdiff(names(feature_data), "feature_id"), drop = FALSE]
    metrics <- cbind(metrics, extra)
  }
  metrics
}

ps_peptide_protein_consistency <- function(data) {
  linked_protein_assay <- !is.null(data$peptide_data) &&
    !is.null(data$peptide_data$assay) && !is.null(data$peptide_data$feature_data)
  direct_peptide_assay <- data$level %in% c("peptide", "precursor", "PSM")
  if (!linked_protein_assay && !direct_peptide_assay) {
    return(data.frame(
      protein_id = character(), peptides = integer(),
      median_profile_correlation = numeric(), stringsAsFactors = FALSE
    ))
  }
  peptide_matrix <- if (linked_protein_assay) data$peptide_data$assay else data$assay
  peptide_features <- if (linked_protein_assay) data$peptide_data$feature_data else data$feature_data
  protein_column <- ps_match_column(
    names(peptide_features), c(
      "^protein[._ ]?ids?$", "^proteins?$", "^protein[._ ]?group",
      "leading.*protein", "protein.*accession"
    )
  )
  if (is.null(protein_column)) {
    return(data.frame())
  }
  proteins <- unique(as.character(peptide_features[[protein_column]]))
  proteins <- proteins[!is.na(proteins) & nzchar(trimws(proteins))]
  if (linked_protein_assay) proteins <- intersect(proteins, rownames(data$assay))
  rows <- lapply(proteins, function(protein) {
    peptide_ids <- peptide_features$feature_id[
      as.character(peptide_features[[protein_column]]) == protein
    ]
    peptide_ids <- intersect(peptide_ids, rownames(peptide_matrix))
    if (length(peptide_ids) == 0L) return(NULL)
    protein_profile <- if (linked_protein_assay) {
      data$assay[protein, ]
    } else {
      apply(peptide_matrix[peptide_ids, , drop = FALSE], 2L, ps_safe_median)
    }
    correlations <- vapply(peptide_ids, function(peptide) {
      suppressWarnings(stats::cor(
        peptide_matrix[peptide, ], protein_profile,
        use = "pairwise.complete.obs"
      ))
    }, numeric(1))
    data.frame(
      protein_id = protein,
      peptides = length(peptide_ids),
      median_profile_correlation = ps_safe_median(correlations),
      stringsAsFactors = FALSE
    )
  })
  ps_bind_rows(rows)
}

ps_qc_long_sample <- function(matrix, max_points = 80000L) {
  long <- ps_matrix_long(matrix)
  if (nrow(long) > max_points) {
    index <- unique(round(seq(1, nrow(long), length.out = max_points)))
    long <- long[index, , drop = FALSE]
  }
  long$sample_id <- factor(long$sample_id, levels = colnames(matrix))
  long
}

ps_plot_distributions <- function(matrix, sample_data, group_var = "group") {
  long <- ps_qc_long_sample(matrix)
  meta_index <- match(as.character(long$sample_id), sample_data$sample_id)
  long$group <- if (group_var %in% names(sample_data)) {
    as.character(sample_data[[group_var]][meta_index])
  } else {
    "All"
  }
  ggplot2::ggplot(long, ggplot2::aes(x = sample_id, y = intensity, fill = group)) +
    ggplot2::geom_violin(scale = "width", trim = TRUE, na.rm = TRUE) +
    ggplot2::geom_boxplot(width = 0.13, outlier.shape = NA, fill = "white", na.rm = TRUE) +
    ggplot2::labs(x = NULL, y = "Log2 intensity", fill = "Group") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

ps_plot_missing_heatmap <- function(matrix, max_features = 180L) {
  missing_rate <- rowMeans(!is.finite(matrix))
  order_features <- order(abs(missing_rate - 0.5), decreasing = FALSE)
  order_features <- order_features[seq_len(min(length(order_features), max_features))]
  sub <- !is.finite(matrix[order_features, , drop = FALSE])
  grid <- expand.grid(
    feature = factor(rownames(sub), levels = rev(rownames(sub))),
    sample = factor(colnames(sub), levels = colnames(sub)),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$missing <- as.vector(sub)
  ggplot2::ggplot(grid, ggplot2::aes(x = sample, y = feature, fill = missing)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_manual(values = c(`FALSE` = "#226E9C", `TRUE` = "#F3B61F")) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Missing") +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.text.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank()
    )
}

ps_plot_matrix_heatmap <- function(matrix, title, limits = NULL, midpoint = NULL) {
  grid <- expand.grid(
    row = factor(rownames(matrix), levels = rev(rownames(matrix))),
    column = factor(colnames(matrix), levels = colnames(matrix)),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$value <- as.vector(matrix)
  plot <- ggplot2::ggplot(grid, ggplot2::aes(x = column, y = row, fill = value)) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "#3B4CC0", mid = "white", high = "#B40426",
      midpoint = midpoint %||% if (!is.null(limits) && limits[1L] < 0 && limits[2L] > 0) 0 else
        stats::median(grid$value, na.rm = TRUE), limits = limits,
      na.value = "#BDBDBD"
    ) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Value", title = title) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid = ggplot2::element_blank()
    )
  plot
}

ps_plot_correlation <- function(matrix) {
  correlation <- suppressWarnings(stats::cor(matrix, use = "pairwise.complete.obs"))
  ps_plot_matrix_heatmap(correlation, "Sample correlation", limits = c(-1, 1))
}

ps_plot_distance <- function(matrix) {
  distance <- ps_pairwise_sample_distance(matrix)
  ps_plot_matrix_heatmap(distance, "Pairwise-complete RMS sample distance") +
    ggplot2::scale_fill_gradient(low = "white", high = "#B40426", na.value = "grey85")
}

ps_plot_pca <- function(matrix, sample_data, color_var = "group", shape_var = "batch") {
  pca <- ps_pca(matrix)
  variance <- 100 * pca$sdev^2 / sum(pca$sdev^2)
  scores <- data.frame(
    sample_id = rownames(pca$x),
    PC1 = pca$x[, 1L],
    PC2 = pca$x[, 2L],
    stringsAsFactors = FALSE
  )
  meta <- sample_data[match(scores$sample_id, sample_data$sample_id), , drop = FALSE]
  scores$color <- if (color_var %in% names(meta)) as.character(meta[[color_var]]) else "All"
  scores$shape <- if (shape_var %in% names(meta)) as.character(meta[[shape_var]]) else "All"
  ggplot2::ggplot(scores, ggplot2::aes(x = PC1, y = PC2, color = color, shape = shape)) +
    ggplot2::geom_point(size = 3.2) +
    ggplot2::geom_text(ggplot2::aes(label = sample_id), vjust = -0.8, size = 3, show.legend = FALSE) +
    ggplot2::labs(
      x = sprintf("PC1 (%.1f%%)", variance[1L]),
      y = sprintf("PC2 (%.1f%%)", variance[2L]),
      color = color_var, shape = shape_var
    ) +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_umap <- function(matrix, sample_data, color_var = "group", seed = 1701L) {
  ps_require("uwot", "UMAP")
  filled <- t(ps_fill_feature_medians(matrix))
  set.seed(seed)
  embedding <- uwot::umap(filled, n_neighbors = min(15L, nrow(filled) - 1L), verbose = FALSE)
  data <- data.frame(
    sample_id = rownames(filled), UMAP1 = embedding[, 1L], UMAP2 = embedding[, 2L],
    stringsAsFactors = FALSE
  )
  meta <- sample_data[match(data$sample_id, sample_data$sample_id), , drop = FALSE]
  data$color <- if (color_var %in% names(meta)) as.character(meta[[color_var]]) else "All"
  ggplot2::ggplot(data, ggplot2::aes(x = UMAP1, y = UMAP2, color = color)) +
    ggplot2::geom_point(size = 3.2) +
    ggplot2::geom_text(ggplot2::aes(label = sample_id), vjust = -0.8, size = 3, show.legend = FALSE) +
    ggplot2::labs(color = color_var) +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_sample_metrics <- function(metrics, x = "sample_id", y = "missing_percent", fill = "group") {
  if (fill %notin% names(metrics)) metrics[[fill]] <- "All"
  plot_data <- data.frame(
    x_value = metrics[[x]], y_value = metrics[[y]], fill_value = metrics[[fill]],
    stringsAsFactors = FALSE
  )
  ggplot2::ggplot(plot_data, ggplot2::aes(x = x_value, y = y_value, fill = fill_value)) +
    ggplot2::geom_col() +
    ggplot2::labs(x = NULL, y = y, fill = fill) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

ps_plot_mean_variance <- function(feature_metrics) {
  ggplot2::ggplot(
    feature_metrics,
    ggplot2::aes(x = mean_log2_intensity, y = sqrt(variance_log2), color = detection_frequency)
  ) +
    ggplot2::geom_point(alpha = 0.5, size = 1.2, na.rm = TRUE) +
    ggplot2::geom_smooth(method = "loess", se = FALSE, color = "#A23B72", na.rm = TRUE) +
    ggplot2::scale_color_viridis_c() +
    ggplot2::labs(x = "Mean log2 intensity", y = "Standard deviation", color = "Detection") +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_ma_samples <- function(matrix, sample_a, sample_b) {
  a <- matrix[, sample_a]
  b <- matrix[, sample_b]
  data <- data.frame(
    feature_id = rownames(matrix),
    A = (a + b) / 2,
    M = b - a,
    stringsAsFactors = FALSE
  )
  ggplot2::ggplot(data, ggplot2::aes(x = A, y = M)) +
    ggplot2::geom_point(alpha = 0.45, size = 1.1, na.rm = TRUE) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, color = "#A23B72") +
    ggplot2::geom_smooth(method = "loess", se = FALSE, color = "#226E9C", na.rm = TRUE) +
    ggplot2::labs(x = "Average log2 intensity", y = paste0(sample_b, " - ", sample_a)) +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_tmt_balance <- function(matrix, sample_data) {
  totals <- apply(matrix, 2L, ps_log2_sum)
  data <- data.frame(
    sample_id = colnames(matrix),
    log2_total = totals,
    relative_total = 2^(totals - stats::median(totals, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
  meta <- sample_data[match(data$sample_id, sample_data$sample_id), , drop = FALSE]
  data$plex <- if ("plex" %in% names(meta)) as.character(meta$plex) else "All"
  data$reference <- if ("reference" %in% names(meta)) ps_truthy(meta$reference) else FALSE
  ggplot2::ggplot(data, ggplot2::aes(x = sample_id, y = relative_total, fill = plex, alpha = reference)) +
    ggplot2::geom_col() +
    ggplot2::geom_hline(yintercept = 1, linetype = 2) +
    ggplot2::scale_alpha_manual(values = c(`FALSE` = 0.75, `TRUE` = 1)) +
    ggplot2::labs(x = NULL, y = "Total channel signal / median", fill = "Plex", alpha = "Reference") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

ps_plot_peptide_consistency <- function(consistency) {
  if (nrow(consistency) == 0L) {
    stop("No linked peptide-level assay is available.", call. = FALSE)
  }
  ggplot2::ggplot(
    consistency,
    ggplot2::aes(x = median_profile_correlation)
  ) +
    ggplot2::geom_histogram(bins = 35, color = "white", fill = "#226E9C") +
    ggplot2::labs(x = "Median peptide-to-protein profile correlation", y = "Proteins") +
    ggplot2::theme_minimal(base_size = 12)
}

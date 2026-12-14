# =============================================================================
# File: missing.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Missingness diagnostics, imputation, sensitivity, and visualizations.
# =============================================================================

ps_missing_assumptions <- function() {
  data.frame(
    method = c(
      "No imputation", "Complete case", "MinProb / left-censored",
      "KNN", "missForest", "QRILC", "proDA"
    ),
    primary_assumption = c(
      "The selected statistical model can handle incomplete observations.",
      "Rows retained after filtering are representative; discarded rows do not change the target estimand.",
      "Missing values are primarily low-abundance, left-censored observations (MNAR-like).",
      "Features with similar observed profiles predict one another; missingness is approximately MAR conditional on neighbours.",
      "Nonlinear relations among measured samples/features predict missing entries; missingness is approximately MAR conditional on predictors.",
      "Missing values arise from a left-censored distribution estimated by quantile regression.",
      "Detection probability follows an intensity-dependent dropout curve and uncertainty should be modeled without filled-in values."
    ),
    principal_risk = c(
      "Classical models may lose power or become biased if they ignore informative missingness.",
      "Large loss of proteins and selection toward highly abundant features.",
      "False precision and inflated fold changes if values are not truly left-censored.",
      "Signal leakage and over-smoothing when neighbourhood structure is weak.",
      "High computation cost and overfitting; OOB error does not validate the missingness mechanism.",
      "Model instability in very small samples or extreme missingness.",
      "Model assumptions may fail for TMT, targeted, or non-dropout missingness."
    ),
    changes_observed_matrix = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
}

# Use the active future plan so missing-data diagnostics and method comparisons
# use the same parallel backend configured for differential analysis.
ps_missing_parallel_lapply <- function(x, fun, seed = TRUE) {
  if (length(x) <= 1L) {
    return(lapply(x, fun))
  }
  if (!base::requireNamespace("future.apply", quietly = TRUE)) {
    return(base::lapply(x, fun))
  }
  future.apply::future_lapply(x, fun, future.seed = seed)
}

#' Diagnose patterns consistent with MCAR, MAR, or MNAR mechanisms
#'
#' The labels are descriptive evidence summaries, not proofs of a causal
#' missingness mechanism.
#'
#' @param matrix Log2 feature-by-sample matrix.
#' @param sample_data Aligned sample metadata.
#' @param group_var Biological group column.
#' @return Diagnostic metrics, evidence statements, and assumptions table.
#' @export
diagnose_missingness <- function(matrix, sample_data, group_var = "group") {
  matrix <- as.matrix(matrix)
  sample_data <- sample_data[match(colnames(matrix), sample_data$sample_id), , drop = FALSE]
  if (anyNA(sample_data$sample_id)) {
    stop("Sample metadata is not aligned with the matrix.", call. = FALSE)
  }
  feature_mean <- apply(matrix, 1L, ps_safe_mean)
  feature_missing <- rowMeans(!is.finite(matrix))
  keep_feature <- is.finite(feature_mean) & is.finite(feature_missing)
  intensity_correlation <- if (sum(keep_feature) >= 5L) {
    unname(suppressWarnings(stats::cor(
      feature_mean[keep_feature], feature_missing[keep_feature],
      method = "spearman"
    )))
  } else {
    NA_real_
  }
  sample_median <- apply(matrix, 2L, ps_safe_median)
  sample_missing <- colMeans(!is.finite(matrix))
  sample_correlation <- if (sum(is.finite(sample_median)) >= 4L) {
    unname(suppressWarnings(stats::cor(
      sample_median, sample_missing, method = "spearman"
    )))
  } else {
    NA_real_
  }

  group_association_fraction <- NA_real_
  group_p <- rep(NA_real_, nrow(matrix))
  if (group_var %in% names(sample_data) &&
      length(unique(sample_data[[group_var]])) >= 2L) {
    group <- factor(sample_data[[group_var]])
    group_p <- unlist(ps_missing_parallel_lapply(seq_len(nrow(matrix)), function(feature) {
      missing <- !is.finite(matrix[feature, ])
      table_value <- table(missing, group)
      if (nrow(table_value) >= 2L && ncol(table_value) >= 2L && all(colSums(table_value) > 0L)) {
        return(tryCatch(
          suppressWarnings(stats::chisq.test(table_value, simulate.p.value = FALSE)$p.value),
          error = function(e) NA_real_
        ))
      }
      NA_real_
    }), use.names = FALSE)
    adjusted <- stats::p.adjust(group_p, method = "BH")
    tested <- is.finite(adjusted)
    if (any(tested)) {
      group_association_fraction <- mean(adjusted[tested] < 0.05)
    }
  }

  evidence <- list()
  evidence[[1L]] <- ps_message_row(
    if (is.finite(intensity_correlation) && intensity_correlation < -0.3) "warning" else "info",
    "intensity_dependence", intensity_correlation,
    paste0(
      "Spearman correlation between observed feature mean and missing fraction is ",
      if (is.finite(intensity_correlation)) signif(intensity_correlation, 3) else "not estimable", "."
    ),
    if (is.finite(intensity_correlation) && intensity_correlation < -0.3) {
      "More missingness among low-intensity features is evidence consistent with left censoring/MNAR-like dropout."
    } else {
      "A weak association does not prove MCAR."
    }
  )
  evidence[[2L]] <- ps_message_row(
    if (is.finite(group_association_fraction) && group_association_fraction > 0.1) "warning" else "info",
    "group_specific_missingness", group_association_fraction,
    paste0(
      if (is.finite(group_association_fraction)) {
        sprintf("%.1f%%", 100 * group_association_fraction)
      } else {
        "An unestimated fraction"
      },
      " of testable features show group-associated missingness at BH FDR 5%."
    ),
    "Group-dependent missingness can be biological or technical and is evidence consistent with MAR or differential censoring."
  )
  evidence[[3L]] <- ps_message_row(
    if (mean(!is.finite(matrix)) > 0.5) "warning" else "info",
    "overall_missingness", mean(!is.finite(matrix)),
    sprintf("Overall missingness is %.1f%%.", 100 * mean(!is.finite(matrix))),
    "High missingness magnifies dependence on model and imputation assumptions."
  )

  classification <- character()
  if (is.finite(intensity_correlation) && intensity_correlation < -0.3) {
    classification <- c(classification, "MNAR-like / left-censoring evidence")
  }
  if (is.finite(group_association_fraction) && group_association_fraction > 0.1) {
    classification <- c(classification, "group-associated MAR or differential dropout evidence")
  }
  if (length(classification) == 0L &&
      is.finite(intensity_correlation) && abs(intensity_correlation) < 0.1 &&
      (is.na(group_association_fraction) || group_association_fraction < 0.05)) {
    classification <- "patterns are compatible with MCAR, but MCAR is not established"
  }
  if (length(classification) == 0L) {
    classification <- "mixed or inconclusive evidence"
  }

  sample_summary <- data.frame(
    sample_id = colnames(matrix),
    observed_features = colSums(is.finite(matrix)),
    missing_features = colSums(!is.finite(matrix)),
    missing_percent = 100 * colMeans(!is.finite(matrix)),
    median_observed_intensity = apply(matrix, 2L, ps_safe_median),
    stringsAsFactors = FALSE
  )
  sample_summary <- cbind(
    sample_summary,
    sample_data[, setdiff(names(sample_data), "sample_id"), drop = FALSE]
  )
  feature_summary <- data.frame(
    feature_id = rownames(matrix),
    observed_samples = rowSums(is.finite(matrix)),
    missing_samples = rowSums(!is.finite(matrix)),
    missing_percent = 100 * feature_missing,
    mean_observed_intensity = feature_mean,
    group_missing_p_value = group_p,
    group_missing_adj_p_value = stats::p.adjust(group_p, method = "BH"),
    stringsAsFactors = FALSE
  )
  mechanism_summary <- data.frame(
    mechanism = c("MCAR-compatible", "MAR-compatible", "MNAR/left-censoring-compatible"),
    evidence = c(
      paste0(
        "Weak intensity and group associations would be compatible with MCAR; observed intensity Spearman = ",
        if (is.finite(intensity_correlation)) signif(intensity_correlation, 3) else "not estimable", "."
      ),
      paste0(
        "Group-associated missingness fraction = ",
        if (is.finite(group_association_fraction)) sprintf("%.1f%%", 100 * group_association_fraction) else "not estimable", "."
      ),
      paste0(
        "A negative abundance-missingness association supports left-censoring evidence; Spearman = ",
        if (is.finite(intensity_correlation)) signif(intensity_correlation, 3) else "not estimable", "."
      )
    ),
    limitation = c(
      "Compatibility is not proof that values are missing completely at random.",
      "Group association can reflect biology, acquisition, batch, or other observed/unobserved covariates.",
      "Intensity dependence is suggestive but does not uniquely identify an MNAR data-generating process."
    ),
    stringsAsFactors = FALSE
  )

  list(
    classification = paste(classification, collapse = "; "),
    metrics = data.frame(
      metric = c(
        "overall_missing_fraction", "feature_mean_missing_spearman",
        "sample_median_missing_spearman", "group_associated_feature_fraction"
      ),
      value = c(
        mean(!is.finite(matrix)), intensity_correlation,
        sample_correlation, group_association_fraction
      ),
      stringsAsFactors = FALSE
    ),
    evidence = ps_bind_rows(evidence),
    group_p_values = data.frame(
      feature_id = rownames(matrix), p_value = group_p,
      adjusted_p_value = stats::p.adjust(group_p, method = "BH"),
      stringsAsFactors = FALSE
    ),
    sample_summary = sample_summary,
    feature_summary = feature_summary,
    mechanism_summary = mechanism_summary,
    assumptions = ps_missing_assumptions(),
    limitation = paste(
      "MCAR, MAR, and MNAR are properties of a data-generating process.",
      "These summaries identify patterns consistent with mechanisms; they cannot prove one from observed data alone."
    )
  )
}

# The canonical implementation is deliberately delegated to imputeLCMD.
# There is no Gaussian substitute if the optional package cannot be loaded.
ps_impute_minprob <- function(matrix, q = 0.01, tune.sigma = 1, seed = 1701L) {
  ps_require("imputeLCMD", "canonical MinProb imputation")
  if (!is.numeric(q) || length(q) != 1L || !is.finite(q) || q <= 0 || q >= 1) {
    stop("minprob_q must be a finite number strictly between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(tune.sigma) || length(tune.sigma) != 1L ||
      !is.finite(tune.sigma) || tune.sigma <= 0) {
    stop("minprob_tune_sigma must be a finite positive number.", call. = FALSE)
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("seed must be one non-negative integer.", call. = FALSE)
  }
  matrix[!is.finite(matrix)] <- NA_real_
  if (!anyNA(matrix)) return(matrix)
  if (any(colSums(!is.na(matrix)) < 2L)) {
    stop("MinProb needs at least two observed values in every sample; review empty or sparse samples.", call. = FALSE)
  }
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(as.integer(seed))
  out <- imputeLCMD::impute.MinProb(matrix, q = q, tune.sigma = tune.sigma)
  if (!is.matrix(out) || !identical(dim(out), dim(matrix)) || any(!is.finite(out))) {
    stop("imputeLCMD::impute.MinProb did not return a complete finite matrix; review the input and missingness.", call. = FALSE)
  }
  dimnames(out) <- dimnames(matrix)
  out
}

ps_impute_knn_fallback <- function(matrix, k = 10L, max_candidates = 700L) {
  out <- matrix
  variance <- apply(matrix, 1L, function(x) {
    if (sum(is.finite(x)) < 2L) 0 else stats::var(x, na.rm = TRUE)
  })
  candidate_order <- order(variance, decreasing = TRUE)
  for (feature in which(rowSums(!is.finite(matrix)) > 0L)) {
    missing_samples <- which(!is.finite(matrix[feature, ]))
    for (sample in missing_samples) {
      candidates <- which(is.finite(matrix[, sample]))
      candidates <- setdiff(candidates, feature)
      candidates <- intersect(candidate_order[seq_len(min(length(candidate_order), max_candidates))], candidates)
      if (length(candidates) == 0L) next
      distances <- vapply(candidates, function(candidate) {
        common <- is.finite(matrix[feature, ]) & is.finite(matrix[candidate, ])
        common[sample] <- FALSE
        if (sum(common) < 2L) return(Inf)
        sqrt(mean((matrix[feature, common] - matrix[candidate, common])^2))
      }, numeric(1))
      finite <- which(is.finite(distances))
      if (length(finite) == 0L) next
      selected <- finite[order(distances[finite])[seq_len(min(k, length(finite)))]]
      weights <- 1 / pmax(distances[selected], 1e-6)
      values <- matrix[candidates[selected], sample]
      out[feature, sample] <- stats::weighted.mean(values, weights, na.rm = TRUE)
    }
  }
  # Any isolated values are filled by the sample lower quartile only as a last resort.
  for (sample in seq_len(ncol(out))) {
    missing <- !is.finite(out[, sample])
    if (any(missing)) {
      fill <- stats::quantile(out[, sample], 0.25, na.rm = TRUE, names = FALSE)
      out[missing, sample] <- fill
    }
  }
  out
}

#' Apply a missing-data strategy
#'
#' @param matrix Log2 feature-by-sample matrix.
#' @param method Missing-data method.
#' @param seed Random seed for stochastic methods.
#' @param k Number of neighbours for KNN.
#' @param minprob_shift,minprob_width Retired legacy Gaussian parameters. Supplying either raises an error.
#' @param minprob_q Sample quantile for canonical MinProb (default 0.01).
#' @param minprob_tune_sigma Standard-deviation multiplier for canonical MinProb (default 1).
#' @return Matrix with method attributes. No-imputation methods return the input.
#' @export
impute_proteomics <- function(matrix,
                              method = c(
                                "none", "complete_case", "minprob", "knn",
                                "missforest", "qrilc", "proda_no_imputation"
                              ),
                              seed = 1701L,
                              k = 10L,
                              minprob_shift = NULL,
                              minprob_width = NULL,
                              minprob_q = 0.01,
                              minprob_tune_sigma = 1) {
  method <- match.arg(method)
  if (!is.null(minprob_shift) || !is.null(minprob_width)) {
    stop("Legacy Gaussian shift/width parameters are not canonical MinProb parameters. Use minprob_q and minprob_tune_sigma and rerun the analysis.", call. = FALSE)
  }
  matrix <- as.matrix(matrix)
  if (!is.numeric(matrix)) stop("The assay must be a numeric matrix.", call. = FALSE)
  out <- switch(
    method,
    none = matrix,
    proda_no_imputation = matrix,
    complete_case = matrix[rowSums(!is.finite(matrix)) == 0L, , drop = FALSE],
    minprob = ps_impute_minprob(
      matrix, q = minprob_q, tune.sigma = minprob_tune_sigma, seed = seed
    ),
    knn = {
      if (requireNamespace("impute", quietly = TRUE)) {
        result <- impute::impute.knn(matrix, k = k, rowmax = 1, colmax = 1)
        result$data
      } else {
        ps_impute_knn_fallback(matrix, k = k)
      }
    },
    missforest = {
      ps_require("missForest", "random-forest imputation")
      set.seed(seed)
      missForest::missForest(matrix, verbose = FALSE)$ximp
    },
    qrilc = {
      ps_require("imputeLCMD", "QRILC imputation")
      set.seed(seed)
      result <- imputeLCMD::impute.QRILC(matrix)
      result[[1L]]
    }
  )
  dimnames(out) <- list(rownames(out), colnames(matrix))
  attr(out, "missing_method") <- method
  if (identical(method, "minprob")) {
    attr(out, "imputation_parameters") <- list(
      implementation = "imputeLCMD::impute.MinProb", q = minprob_q,
      tune.sigma = minprob_tune_sigma, seed = as.integer(seed),
      package_version = as.character(utils::packageVersion("imputeLCMD")))
  }
  attr(out, "missing_note") <- switch(
    method,
    none = "No values were filled.",
    proda_no_imputation = "No values were filled; use the proDA engine for dropout-aware inference.",
    complete_case = "Only features observed in every sample were retained.",
    minprob = "Canonical imputeLCMD::impute.MinProb; sample quantile and tune.sigma recorded in imputation_parameters.",
    knn = "Missing entries were predicted from neighbouring feature profiles.",
    missforest = "Missing entries were predicted by missForest.",
    qrilc = "Missing entries were sampled using QRILC."
  )
  out
}

ps_quick_effects <- function(matrix, sample_data, group_var) {
  groups <- unique(as.character(sample_data[[group_var]]))
  if (length(groups) < 2L) {
    return(stats::setNames(rep(NA_real_, nrow(matrix)), rownames(matrix)))
  }
  a <- sample_data$sample_id[as.character(sample_data[[group_var]]) == groups[1L]]
  b <- sample_data$sample_id[as.character(sample_data[[group_var]]) == groups[2L]]
  effect <- apply(matrix[, b, drop = FALSE], 1L, ps_safe_mean) -
    apply(matrix[, a, drop = FALSE], 1L, ps_safe_mean)
  stats::setNames(effect, rownames(matrix))
}

#' Compare missing-data strategies
#' @param matrix Log2 feature-by-sample matrix.
#' @param sample_data Aligned sample metadata.
#' @param methods Methods passed to `impute_proteomics()`.
#' @param group_var Biological group column.
#' @param seed Random seed.
#' @return Matrices, sensitivity metrics, effects, assumptions, and errors.
#' @export
compare_missing_methods <- function(matrix,
                                    sample_data,
                                    methods = c("none", "complete_case", "minprob", "knn"),
                                    group_var = "group",
                                    seed = 1701L) {
  matrices <- list()
  effects <- list()
  rows <- list()
  errors <- list()
  baseline_effect <- ps_quick_effects(matrix, sample_data, group_var)
  observed <- as.numeric(matrix[is.finite(matrix)])
  observed_q10 <- stats::quantile(observed, 0.1, na.rm = TRUE, names = FALSE)

  method_results <- ps_missing_parallel_lapply(unique(methods), function(method) {
    result <- tryCatch(
      impute_proteomics(matrix, method = method, seed = seed),
      error = function(e) e
    )
    if (inherits(result, "error")) {
      return(list(
        method = method,
        error = conditionMessage(result),
        row = data.frame(
        method = method, status = "unavailable", retained_features = NA_integer_,
        remaining_missing_percent = NA_real_, imputed_median_minus_observed_q10 = NA_real_,
        differential_proteins = NA_integer_, effect_correlation_with_no_imputation = NA_real_,
        note = conditionMessage(result), stringsAsFactors = FALSE
        )
      ))
    }
    effect <- ps_quick_effects(result, sample_data, group_var)
    shared <- intersect(names(effect), names(baseline_effect))
    correlation <- suppressWarnings(stats::cor(
      effect[shared], baseline_effect[shared], use = "pairwise.complete.obs"
    ))
    original_sub <- matrix[rownames(result), , drop = FALSE]
    imputed_values <- result[!is.finite(original_sub)]
    imputed_shift <- if (length(imputed_values) == 0L) {
      NA_real_
    } else {
      stats::median(imputed_values, na.rm = TRUE) - observed_q10
    }
    list(
      method = method,
      result = result,
      effect = effect,
      row = data.frame(
        method = method,
        status = "ok",
        retained_features = nrow(result),
        remaining_missing_percent = 100 * mean(!is.finite(result)),
        imputed_median_minus_observed_q10 = imputed_shift,
        differential_proteins = ps_quick_da_count(result, sample_data, group_var),
        effect_correlation_with_no_imputation = correlation,
        note = attr(result, "missing_note") %||% "",
        stringsAsFactors = FALSE
      )
    )
  }, seed = TRUE)

  for (method_result in method_results) {
    method <- method_result$method
    if (!is.null(method_result$error)) {
      errors[[method]] <- method_result$error
    } else {
      matrices[[method]] <- method_result$result
      effects[[method]] <- method_result$effect
    }
    rows[[method]] <- method_result$row
  }
  list(
    matrices = matrices,
    effects = effects,
    metrics = ps_bind_rows(rows),
    errors = errors,
    settings = list(methods = unique(methods), group_var = group_var, seed = seed),
    assumptions = ps_missing_assumptions(),
    guidance = paste(
      "Treat agreement and disagreement as sensitivity evidence.",
      "Choose a strategy from the missingness mechanism and effect agreement.",
      "Do not choose a method because it produces more significant proteins."
    )
  )
}

ps_recommend_missing_method <- function(diagnostics,
                                        comparison = NULL,
                                        preferred_method = "none") {
  available <- if (is.null(comparison)) {
    c("none", "minprob")
  } else {
    names(comparison$matrices)
  }
  choose_available <- function(candidates) {
    selected <- candidates[candidates %in% available]
    if (length(selected) > 0L) {
      selected[1L]
    } else if (length(available) > 0L) {
      available[1L]
    } else {
      preferred_method
    }
  }

  metric_value <- function(name) {
    if (is.null(diagnostics) || is.null(diagnostics$metrics)) return(NA_real_)
    row <- diagnostics$metrics$metric == name
    if (!any(row)) return(NA_real_)
    as.numeric(diagnostics$metrics$value[which(row)[1L]])
  }

  overall <- metric_value("overall_missing_fraction")
  intensity <- metric_value("feature_mean_missing_spearman")
  group_specific <- metric_value("group_associated_feature_fraction")

  if (is.finite(overall) && overall <= 0.02) {
    method <- choose_available(c("none", preferred_method))
    rationale <- paste(
      "Very little data are missing (2% or less), so avoiding imputation",
      "usually introduces the fewest assumptions."
    )
  } else if (is.finite(intensity) && intensity < -0.3) {
    method <- choose_available(c("proda_no_imputation", "none", "minprob", "qrilc", preferred_method))
    rationale <- paste(
      "Missingness increases as abundance decreases, which is consistent with",
      "left-censored dropout. Use proDA on observed values and assess sensitivity to single low-intensity fills."
    )
  } else if (is.finite(group_specific) && group_specific > 0.1) {
    method <- choose_available(c("none", "proda_no_imputation", preferred_method))
    rationale <- paste(
      "Missingness is group-associated. Avoid filling potentially biological",
      "absence by default and prioritize a missingness-aware engine such as proDA."
    )
  } else if (is.finite(overall) && overall > 0.02) {
    method <- choose_available(c("knn", preferred_method, "none"))
    rationale <- paste(
      "Missingness is appreciable without strong left-censoring evidence;",
      "KNN is a sensitivity starting point under an MAR-like assumption."
    )
  } else {
    method <- choose_available(c(preferred_method, "none"))
    rationale <- paste(
      "The mechanism evidence is inconclusive. Begin with observed values",
      "and document sensitivity to the chosen missingness assumption."
    )
  }

  list(
    method = method,
    rationale = rationale,
    primary_evidence = paste(
      "Read Missingness vs intensity together with group-specific missingness.",
      "Then use the sensitivity table and effect-agreement heatmap to check whether",
      "biological conclusions depend strongly on the imputation assumption."
    ),
    engine_note = paste(
      "The selected matrix is used by conventional complete-data models.",
      "proDA, MSstats, and other missingness-aware engines should continue to use",
      "the normalized non-imputed matrix."
    )
  )
}

ps_group_missingness <- function(matrix, sample_data, group_var = "group") {
  if (group_var %notin% names(sample_data)) return(data.frame())
  groups <- unique(as.character(sample_data[[group_var]]))
  ps_bind_rows(lapply(groups, function(group) {
    samples <- sample_data$sample_id[as.character(sample_data[[group_var]]) == group]
    data.frame(
      feature_id = rownames(matrix),
      group = group,
      missing_fraction = rowMeans(!is.finite(matrix[, samples, drop = FALSE])),
      stringsAsFactors = FALSE
    )
  }))
}

ps_plot_missing_vs_intensity <- function(matrix) {
  data <- data.frame(
    feature_id = rownames(matrix),
    mean_intensity = apply(matrix, 1L, ps_safe_mean),
    missing_fraction = rowMeans(!is.finite(matrix)),
    stringsAsFactors = FALSE
  )
  ggplot2::ggplot(data, ggplot2::aes(x = mean_intensity, y = missing_fraction)) +
    ggplot2::geom_point(alpha = 0.4, size = 1.2, na.rm = TRUE) +
    ggplot2::geom_smooth(method = "loess", se = TRUE, color = "#A23B72", na.rm = TRUE) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(x = "Observed mean log2 intensity", y = "Missing fraction") +
    ggplot2::theme_minimal(base_size = 12)
}

ps_plot_group_missingness <- function(matrix, sample_data, group_var = "group") {
  data <- ps_group_missingness(matrix, sample_data, group_var)
  if (nrow(data) == 0L) stop("No group variable is available.", call. = FALSE)
  ggplot2::ggplot(data, ggplot2::aes(x = group, y = missing_fraction, fill = group)) +
    ggplot2::geom_violin(trim = TRUE, show.legend = FALSE) +
    ggplot2::geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
    ggplot2::scale_y_continuous(labels = function(x) paste0(round(100 * x), "%")) +
    ggplot2::labs(x = NULL, y = "Feature missing fraction within group") +
    ggplot2::theme_minimal(base_size = 12)
}

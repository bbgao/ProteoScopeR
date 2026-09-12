# =============================================================================
# File: comparison_plots.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Reusable method-comparison figures and contrast-specific summaries.
# =============================================================================

ps_comparison_labels <- function(x) {
  labels <- c(none = "None", median = "Median", global_scaling = "Global scaling",
    quantile = "Quantile", vsn = "VSN", cyclic_loess = "Cyclic loess",
    minprob = "MinProb", knn = "KNN", missforest = "missForest", qrilc = "QRILC",
    complete_case = "Complete case", linear_model = "Linear model")
  out <- base::unname(labels[x])
  out[base::is.na(out)] <- base::gsub("_", " ", x[base::is.na(out)])
  out
}

ps_comparison_matrices <- function(comparison) {
  matrices <- comparison$matrices
  if (!base::is.list(matrices) || !base::length(matrices)) {
    base::stop("No methods completed successfully. Inspect the comparison errors.", call. = FALSE)
  }
  ids <- base::names(matrices)
  if (base::is.null(ids) || base::anyNA(ids) || base::any(!base::nzchar(ids)) ||
      base::anyDuplicated(ids)) base::stop("Comparison matrices need unique method names.", call. = FALSE)
  for (m in matrices) {
    if (!base::is.matrix(m) || !base::is.numeric(m) ||
        (base::nrow(m) > 0L && base::is.null(base::rownames(m))) ||
        base::is.null(base::colnames(m)) || base::anyDuplicated(base::rownames(m)) ||
        base::anyDuplicated(base::colnames(m))) {
      base::stop("Comparison matrices need numeric values and unique feature/sample identifiers.", call. = FALSE)
    }
  }
  matrices
}

ps_comparison_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(
    legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(face = "bold"),
    plot.caption = ggplot2::element_text(hjust = 0, size = 9))
}

#' Plot all successfully compared normalization methods
#'
#' Exact boxplot summaries use all finite values, without random downsampling.
#' Variability is the within-group SD of transformed abundance, using the same
#' features and sample columns across methods. This is a diagnostic, not a score
#' of biological accuracy. VSN and ratio methods can change the abundance scale.
#' @param comparison Output of `compare_normalizations()`.
#' @param sample_data Sample metadata containing sample_id and the grouping column.
#' @param group_var Grouping column. Defaults to the comparison's recorded column.
#' @param type Distribution boxplots or within-group variability boxplots.
#' @param ncol Number of facet columns.
#' @param sample_labels Show sample identifiers rather than ordinal positions.
#' @return A ggplot object. Its data contains the plotted values or summaries.
#' @export
plot_normalization_comparison <- function(comparison, sample_data,
    group_var = NULL, type = c("distribution", "variability"), ncol = 2L,
    sample_labels = FALSE) {
  type <- base::match.arg(type)
  matrices <- ps_comparison_matrices(comparison)
  methods <- base::names(matrices)
  reference <- matrices[[1L]]
  group_var <- group_var %||% comparison$settings$group_var %||% "group"
  if (!base::all(c("sample_id", group_var) %in% base::names(sample_data)) ||
      base::anyDuplicated(sample_data$sample_id)) {
    base::stop("Provide unique sample_id values and the grouping column in sample_data.", call. = FALSE)
  }
  metadata <- sample_data[base::match(base::colnames(reference), sample_data$sample_id), , drop = FALSE]
  if (base::anyNA(metadata$sample_id) || base::anyNA(metadata[[group_var]])) {
    base::stop("Sample metadata is not aligned or has missing groups.", call. = FALSE)
  }
  groups <- base::as.character(metadata[[group_var]])
  rows <- base::lapply(methods, function(method) {
    matrix <- matrices[[method]]
    if (!base::setequal(base::rownames(matrix), base::rownames(reference)) ||
        !base::setequal(base::colnames(matrix), base::colnames(reference))) {
      base::stop("Normalization comparisons require the same features and samples.", call. = FALSE)
    }
    matrix <- matrix[base::rownames(reference), base::colnames(reference), drop = FALSE]
    if (type == "variability") {
      return(ps_bind_rows(base::lapply(base::unique(groups), function(group) {
        sub <- matrix[, groups == group, drop = FALSE]
        n <- base::rowSums(base::is.finite(sub))
        sd <- base::apply(sub, 1L, function(x) stats::sd(x[base::is.finite(x)]))
        base::data.frame(method = method, group = group,
          feature_id = base::rownames(matrix), observed_samples = n, sd = sd,
          stringsAsFactors = FALSE)
      })))
    }
    ps_bind_rows(base::lapply(base::seq_len(base::ncol(matrix)), function(j) {
      x <- matrix[, j]
      x <- x[base::is.finite(x)]
      q <- if (base::length(x)) stats::quantile(x, c(.25, .5, .75), names = FALSE) else
        base::rep(NA_real_, 3L)
      inner <- x[x >= q[1L] - 1.5 * (q[3L] - q[1L]) & x <= q[3L] + 1.5 * (q[3L] - q[1L])]
      base::data.frame(method = method, sample_id = base::colnames(matrix)[j],
        group = groups[j], observed = base::length(x),
        ymin = if (base::length(inner)) base::min(inner) else NA_real_,
        lower = q[1L], middle = q[2L], upper = q[3L],
        ymax = if (base::length(inner)) base::max(inner) else NA_real_, stringsAsFactors = FALSE)
    }))
  })
  data <- ps_bind_rows(rows)
  data$method <- base::factor(data$method, levels = methods, labels = ps_comparison_labels(methods))
  data$group <- base::factor(data$group, levels = base::unique(groups))
  caption <- "Shared axes; identical samples and features. Distribution alignment alone does not establish better normalization."
  if (type == "variability") {
    data <- data[base::is.finite(data$sd) & data$observed_samples >= 2L, , drop = FALSE]
    if (!base::nrow(data)) base::stop("Within-group SD requires at least two observed samples per feature/group.", call. = FALSE)
    return(ggplot2::ggplot(data, ggplot2::aes(x = method, y = sd, fill = group)) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::labs(x = NULL, y = "Within-group SD (transformed abundance)", fill = group_var,
        caption = "Each value is one feature/group with at least two observations. Lower SD alone is not evidence of accuracy.") +
      ps_comparison_theme() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)))
  }
  data$sample_id <- base::factor(data$sample_id, levels = base::colnames(reference))
  breaks <- if (base::isTRUE(sample_labels)) base::colnames(reference) else
    base::colnames(reference)[base::unique(base::round(base::seq(1, base::ncol(reference), length.out = base::min(8L, base::ncol(reference)))))]
  labels <- if (base::isTRUE(sample_labels)) breaks else base::match(breaks, base::colnames(reference))
  ggplot2::ggplot(data, ggplot2::aes(x = sample_id, fill = group,
      ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax)) +
    ggplot2::geom_boxplot(stat = "identity", width = .75, na.rm = TRUE) +
    ggplot2::facet_wrap(~method, ncol = ncol, scales = "fixed", drop = FALSE) +
    ggplot2::scale_x_discrete(breaks = breaks, labels = labels, drop = FALSE) +
    ggplot2::labs(x = if (base::isTRUE(sample_labels)) NULL else "Sample position (same order in every panel)",
      y = "Transformed abundance (log2 for standard methods)", fill = group_var, caption = caption) +
    ps_comparison_theme() + ggplot2::theme(axis.text.x = ggplot2::element_text(
      angle = if (base::isTRUE(sample_labels)) 60 else 0, hjust = if (base::isTRUE(sample_labels)) 1 else .5))
}

ps_missing_comparison_data <- function(comparison, original_matrix) {
  matrices <- ps_comparison_matrices(comparison)
  # proDA is an inferential model, not an imputation algorithm or an extra density.
  matrices <- matrices[base::setdiff(base::names(matrices), "proda_no_imputation")]
  if (!base::length(matrices)) base::stop("Select a missing-data strategy such as None, MinProb or KNN; proDA is compared under differential analysis.", call. = FALSE)
  original_matrix <- base::as.matrix(original_matrix)
  if (base::is.null(base::rownames(original_matrix)) || base::is.null(base::colnames(original_matrix)) ||
      base::anyDuplicated(base::rownames(original_matrix)) || base::anyDuplicated(base::colnames(original_matrix))) {
    base::stop("The pre-imputation matrix needs unique feature/sample identifiers.", call. = FALSE)
  }
  values <- base::list()
  counts <- base::list()
  for (method in base::names(matrices)) {
    m <- matrices[[method]]
    if (!base::all(base::rownames(m) %in% base::rownames(original_matrix)) ||
        !base::setequal(base::colnames(m), base::colnames(original_matrix))) {
      base::stop("Imputed matrices must match the pre-imputation sample IDs and retained feature IDs.", call. = FALSE)
    }
    original <- original_matrix[base::rownames(m), base::colnames(m), drop = FALSE]
    observed <- base::is.finite(original)
    filled <- !observed & base::is.finite(m)
    values[[method]] <- base::list(Observed = base::as.numeric(original[observed]),
      Imputed = base::as.numeric(m[filled]))
    counts[[method]] <- base::data.frame(method = method,
      input_features = base::nrow(original_matrix), retained_features = base::nrow(m),
      observed_values = base::sum(observed), imputed_values = base::sum(filled),
      remaining_missing = base::sum(!base::is.finite(m)), stringsAsFactors = FALSE)
  }
  base::list(values = values, counts = ps_bind_rows(counts))
}

#' Plot observed and imputed distributions across missing-data strategies
#'
#' All finite values are used with a shared kernel bandwidth and fixed axes.
#' Each observed/imputed density integrates to one independently; counts report
#' their different sizes. proDA is omitted because it does not impute values.
#' @param comparison Output of `compare_missing_methods()`.
#' @param original_matrix Normalized matrix immediately before imputation.
#' @param type Density comparison or retained-feature counts.
#' @param ncol Number of density facet columns.
#' @return A ggplot object with a `comparison_counts` attribute.
#' @export
plot_missing_comparison <- function(comparison, original_matrix,
    type = c("density", "retained"), ncol = 2L) {
  type <- base::match.arg(type)
  value <- ps_missing_comparison_data(comparison, original_matrix)
  counts <- value$counts
  methods <- counts$method
  if (type == "retained") {
    counts$method <- base::factor(counts$method, levels = methods, labels = ps_comparison_labels(methods))
    plot <- ggplot2::ggplot(counts, ggplot2::aes(x = method, y = retained_features)) +
      ggplot2::geom_col(fill = "#226E9C", width = .65) +
      ggplot2::geom_text(ggplot2::aes(label = retained_features), vjust = -.4) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .12))) +
      ggplot2::labs(x = NULL, y = "Retained protein groups",
        caption = "Retention does not measure imputation accuracy.") + ps_comparison_theme()
  } else {
    pooled <- base::as.numeric(original_matrix[base::is.finite(original_matrix)])
    if (!base::length(pooled)) base::stop("No observed abundances are available for density estimation.", call. = FALSE)
    bandwidth <- if (base::length(pooled) >= 2L) stats::bw.nrd0(pooled) else .1
    if (!base::is.finite(bandwidth) || bandwidth <= 0) bandwidth <- .1
    limits <- base::range(base::unlist(value$values, use.names = FALSE)) + c(-3, 3) * bandwidth
    grid <- base::seq(limits[1L], limits[2L], length.out = 512L)
    rows <- base::lapply(methods, function(method) {
      ps_bind_rows(base::lapply(c("Observed", "Imputed"), function(status) {
        x <- value$values[[method]][[status]]
        if (!base::length(x)) return(NULL)
        density <- if (base::length(x) == 1L) {
          base::list(x = grid, y = stats::dnorm(grid, mean = x, sd = bandwidth))
        } else stats::density(x, bw = bandwidth, from = limits[1L], to = limits[2L], n = 512L)
        base::data.frame(method = method, status = status, value = density$x,
          density = density$y, stringsAsFactors = FALSE)
      }))
    })
    data <- ps_bind_rows(rows)
    facet_labels <- base::paste0(ps_comparison_labels(methods), "\nRetained: ", counts$retained_features,
      " | imputed: ", counts$imputed_values, " | missing: ", counts$remaining_missing)
    data$method <- base::factor(data$method, levels = methods, labels = facet_labels)
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = value, y = density, color = status, fill = status)) +
      ggplot2::geom_area(position = "identity", alpha = .17) + ggplot2::geom_line(linewidth = .6) +
      ggplot2::facet_wrap(~method, ncol = ncol, scales = "fixed", drop = FALSE) +
      ggplot2::scale_color_manual(values = c(Observed = "#226E9C", Imputed = "#C56B27"), drop = FALSE) +
      ggplot2::scale_fill_manual(values = c(Observed = "#226E9C", Imputed = "#C56B27"), drop = FALSE) +
      ggplot2::labs(x = "Normalized log2 abundance", y = "Density", color = NULL, fill = NULL,
        caption = "Shared axes and bandwidth; each curve has unit area. Counts distinguish filling from feature removal.\nDistributions show method behavior, not accuracy. proDA does not impute and is compared under differential analysis.") +
      ps_comparison_theme()
  }
  base::attr(plot, "comparison_counts") <- value$counts
  plot
}

#' Compare differential engines for one contrast at explicit thresholds
#'
#' Adjusted P values are used as supplied; they are never recomputed on the
#' common feature subset. Duplicate feature/engine rows are rejected to prevent
#' ambiguous effect estimates. Agreement measures do not establish accuracy.
#' @param results A standardized results data frame or `run_differential()` output.
#' @param contrast Exactly one contrast identifier.
#' @param engines Engines to compare; defaults to all engines in that contrast.
#' @param fdr Adjusted P-value threshold (strictly less than).
#' @param fold_change Absolute log2 fold-change threshold (greater than or equal).
#' @param feature_scope Common testable proteins or all testable proteins per engine.
#' @return A comparison list with results, counts, pairwise agreement and intersections.
#' @export
compare_differential_methods <- function(results, contrast, engines = NULL,
    fdr = .05, fold_change = .5, feature_scope = c("common_tested", "all_tested")) {
  feature_scope <- base::match.arg(feature_scope)
  run <- if (!base::is.data.frame(results)) results else NULL
  if (!base::is.null(run)) results <- run$results
  required <- c("feature_id", "engine", "contrast", "estimate", "adj_p_value")
  if (!base::is.data.frame(results) || !base::all(required %in% base::names(results))) {
    base::stop("Differential results are missing required columns.", call. = FALSE)
  }
  if (base::length(contrast) != 1L || base::is.na(contrast) || !contrast %in% results$contrast) {
    base::stop("Select one available contrast.", call. = FALSE)
  }
  if (base::length(fdr) != 1L || !base::is.finite(fdr) || fdr <= 0 || fdr > 1 ||
      base::length(fold_change) != 1L || !base::is.finite(fold_change) || fold_change < 0) {
    base::stop("Use 0 < fdr <= 1 and a finite nonnegative fold_change.", call. = FALSE)
  }
  data <- results[!base::is.na(results$contrast) & results$contrast == contrast, , drop = FALSE]
  engines <- base::unique(engines %||% base::as.character(data$engine))
  if (!base::length(engines) || !base::all(engines %in% data$engine) || base::anyNA(engines)) {
    base::stop("Every selected engine must have results for this contrast.", call. = FALSE)
  }
  data <- data[data$engine %in% engines, , drop = FALSE]
  if (base::anyNA(data$feature_id) || base::any(!base::nzchar(data$feature_id)) ||
      base::anyDuplicated(data[c("feature_id", "engine")])) {
    base::stop("Require one nonempty feature_id per engine and contrast; duplicate rows are ambiguous.", call. = FALSE)
  }
  data$testable <- base::is.finite(data$estimate) & base::is.finite(data$adj_p_value) &
    data$adj_p_value >= 0 & data$adj_p_value <= 1
  sets <- stats::setNames(base::lapply(engines, function(engine) {
    base::as.character(data$feature_id[data$engine == engine & data$testable])
  }), engines)
  common <- base::Reduce(base::intersect, sets)
  data$included <- data$testable & (feature_scope == "all_tested" | data$feature_id %in% common)
  data$selected <- data$included & data$adj_p_value < fdr & base::abs(data$estimate) >= fold_change
  data$status <- "Not significant"
  data$status[data$selected & data$estimate > 0] <- "Higher"
  data$status[data$selected & data$estimate < 0] <- "Lower"
  counts <- ps_bind_rows(base::lapply(engines, function(engine) {
    d <- data[data$engine == engine, , drop = FALSE]
    base::data.frame(contrast = contrast, engine = engine, available = base::nrow(d),
      testable = base::sum(d$testable), included = base::sum(d$included),
      excluded = base::sum(!d$included), selected = base::sum(d$selected),
      higher = base::sum(d$status == "Higher"), lower = base::sum(d$status == "Lower"),
      stringsAsFactors = FALSE)
  }))
  plotted <- data[data$included, , drop = FALSE]
  selected_sets <- stats::setNames(base::lapply(engines, function(e) {
    base::as.character(plotted$feature_id[plotted$engine == e & plotted$selected])
  }), engines)
  pairs <- if (base::length(engines) >= 2L) utils::combn(engines, 2L, simplify = FALSE) else base::list()
  pair_data <- base::list()
  agreement <- base::list()
  for (pair in pairs) {
    a <- plotted[plotted$engine == pair[1L], c("feature_id", "estimate", "selected"), drop = FALSE]
    b <- plotted[plotted$engine == pair[2L], c("feature_id", "estimate", "selected"), drop = FALSE]
    d <- base::merge(a, b, by = "feature_id", suffixes = c("_a", "_b"), sort = FALSE)
    label <- base::paste(pair, collapse = " vs ")
    d$pair <- base::rep(label, base::nrow(d))
    d$agreement_status <- base::ifelse(d$selected_a & d$selected_b, "Both",
      base::ifelse(d$selected_a | d$selected_b, "One engine", "Neither"))
    pair_data[[label]] <- d
    union <- base::union(selected_sets[[pair[1L]]], selected_sets[[pair[2L]]])
    shared <- base::intersect(selected_sets[[pair[1L]]], selected_sets[[pair[2L]]])
    agreement[[label]] <- base::data.frame(contrast = contrast, engine_a = pair[1L], engine_b = pair[2L],
      shared_testable = base::nrow(d), selected_intersection = base::length(shared),
      selected_union = base::length(union),
      jaccard = if (base::length(union)) base::length(shared) / base::length(union) else NA_real_,
      estimate_pearson = if (base::nrow(d) >= 3L) base::suppressWarnings(stats::cor(d$estimate_a, d$estimate_b)) else NA_real_,
      sign_agreement = if (base::nrow(d)) base::mean(base::sign(d$estimate_a) == base::sign(d$estimate_b)) else NA_real_,
      stringsAsFactors = FALSE)
  }
  membership <- ps_membership_patterns(plotted, fdr, fold_change)
  base::structure(base::list(results = plotted, counts = counts,
    agreement = ps_bind_rows(agreement), pairs = ps_bind_rows(pair_data), membership = membership,
    engines = engines, contrast = contrast, fdr = fdr, fold_change = fold_change,
    feature_scope = feature_scope, common_testable = common,
    input_matrices = run$input_matrices %||% NULL), class = "ProteoScopeComparison")
}

#' Plot side-by-side differential results, effect agreement or set overlap
#' @param comparison Output of `compare_differential_methods()`.
#' @param type Volcano facets, pairwise effect scatterplots, or intersections.
#' @param ncol Number of facet columns.
#' @param label_features Optional common feature IDs to label across engines.
#' @return A ggplot object.
#' @export
plot_differential_comparison <- function(comparison,
    type = c("volcano", "agreement", "overlap"), ncol = 2L, label_features = NULL) {
  type <- base::match.arg(type)
  if (!base::inherits(comparison, "ProteoScopeComparison")) {
    base::stop("First call compare_differential_methods().", call. = FALSE)
  }
  scope <- if (comparison$feature_scope == "common_tested") "Common testable proteins" else "All testable proteins per engine"
  caption <- base::paste0(scope, "; adjusted P < ", comparison$fdr,
    " and |log2FC| >= ", comparison$fold_change, ".\nAdjusted P values retain the original testing families. Agreement does not establish accuracy.")
  if (type == "volcano") {
    data <- comparison$results
    counts <- comparison$counts
    if (!base::nrow(data)) {
      return(
        ggplot2::ggplot(
          base::data.frame(x = 0, y = 0),
          ggplot2::aes(x = x, y = y)
        ) +
          ggplot2::annotate(
            "text", x = 0, y = 0,
            label = "No proteins have finite effects and adjusted P values\nfor this contrast and feature scope."
          ) +
          ggplot2::labs(title = comparison$contrast, caption = caption) +
          ggplot2::theme_void()
      )
    }
    facet_labels <- base::paste0(counts$engine, "\nTestable: ", counts$testable,
      " | shown: ", counts$included, " | selected: ", counts$selected)
    data$panel <- base::factor(data$engine, levels = counts$engine, labels = facet_labels)
    data$minus_log10_fdr <- -base::log10(base::pmax(data$adj_p_value, .Machine$double.xmin))
    blank <- base::data.frame(panel = base::factor(facet_labels, levels = facet_labels), x = 0, y = 0)
    limit <- base::max(c(1, comparison$fold_change * 1.2, base::abs(data$estimate)), na.rm = TRUE) * 1.03
    plot <- ggplot2::ggplot(data, ggplot2::aes(x = estimate, y = minus_log10_fdr, color = status)) +
      ggplot2::geom_blank(data = blank, ggplot2::aes(x = x, y = y), inherit.aes = FALSE) +
      ggplot2::geom_point(size = 1.2, alpha = .65) +
      ggplot2::geom_vline(xintercept = c(-1, 1) * comparison$fold_change, linetype = 2, color = "grey45") +
      ggplot2::geom_hline(yintercept = -base::log10(comparison$fdr), linetype = 2, color = "grey45") +
      ggplot2::facet_wrap(~panel, ncol = ncol, scales = "fixed", drop = FALSE) +
      ggplot2::coord_cartesian(xlim = c(-limit, limit)) +
      ggplot2::scale_color_manual(values = c(Lower = "#226E9C", `Not significant` = "grey72", Higher = "#C56B27"), drop = FALSE) +
      ggplot2::labs(title = comparison$contrast, x = "Log2 fold change", y = "-log10 adjusted P", color = NULL, caption = caption) + ps_comparison_theme()
    labels <- data[data$feature_id %in% label_features, , drop = FALSE]
    if (base::nrow(labels)) plot <- plot + ggplot2::geom_text(data = labels,
      ggplot2::aes(label = feature_id), color = "black", size = 2.7, vjust = -.7, check_overlap = TRUE, show.legend = FALSE)
    return(plot)
  }
  if (type == "agreement") {
    data <- comparison$pairs
    if (!base::nrow(data)) base::stop("Effect agreement requires two engines with shared testable proteins.", call. = FALSE)
    return(ggplot2::ggplot(data, ggplot2::aes(x = estimate_a, y = estimate_b, color = agreement_status)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey45") +
      ggplot2::geom_point(alpha = .6, size = 1.2) + ggplot2::facet_wrap(~pair, ncol = ncol, scales = "fixed") +
      ggplot2::coord_equal() + ggplot2::scale_color_manual(values = c(Both = "#226E9C", `One engine` = "#C56B27", Neither = "grey72")) +
      ggplot2::labs(title = comparison$contrast, x = "Log2FC: first engine in panel title",
        y = "Log2FC: second engine in panel title", color = "Selected by", caption = caption) + ps_comparison_theme())
  }
  membership <- comparison$membership
  if (!base::nrow(membership)) {
    return(ggplot2::ggplot(base::data.frame(x = 0, y = 0), ggplot2::aes(x = x, y = y)) +
      ggplot2::annotate("text", x = 0, y = 0, label = "No proteins meet both thresholds in any selected engine.") +
      ggplot2::labs(title = comparison$contrast, caption = caption) + ggplot2::theme_void())
  }
  membership <- membership[base::order(membership$proteins, decreasing = TRUE), , drop = FALSE]
  membership <- utils::head(membership, 25L)
  membership$method_pattern <- base::factor(membership$method_pattern, levels = base::rev(membership$method_pattern))
  ggplot2::ggplot(membership, ggplot2::aes(x = method_pattern, y = proteins)) +
    ggplot2::geom_col(fill = "#226E9C", width = .65) +
    ggplot2::geom_text(ggplot2::aes(label = proteins), hjust = -.2) +
    ggplot2::coord_flip() + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .15))) +
    ggplot2::labs(title = comparison$contrast, x = "Exact engine intersection (top 25)", y = "Protein groups", caption = caption) + ps_comparison_theme()
}

# Internal shared download panel. One plot or table is shown per sub-tab.
ps_comparison_download_ui <- function(ns) {
  shiny::fluidRow(
    shiny::column(3, shiny::selectInput(ns("comparison_format"), "Figure format", c("PDF", "PNG"), "PDF")),
    shiny::column(3, shiny::numericInput(ns("comparison_width"), "Width (inches)", 12, min = 4, max = 30)),
    shiny::column(3, shiny::numericInput(ns("comparison_height"), "Height (inches)", 8, min = 3, max = 30)),
    shiny::column(3, shiny::br(), shiny::downloadButton(ns("download_comparison"), "Download figure")))
}

ps_comparison_download <- function(input, plot, prefix) {
  shiny::downloadHandler(
    filename = function() base::paste0(prefix, "_", base::format(base::Sys.time(), "%Y%m%d_%H%M%S"),
      ".", base::tolower(input$comparison_format %||% "PDF")),
    content = function(file) {
      format <- base::tolower(input$comparison_format %||% "PDF")
      if (!format %in% c("pdf", "png")) base::stop("Choose PDF or PNG.")
      width <- input$comparison_width %||% 12
      height <- input$comparison_height %||% 8
      if (!base::is.finite(width) || !base::is.finite(height) || width < 4 || width > 30 || height < 3 || height > 30) {
        base::stop("Use a width of 4-30 inches and height of 3-30 inches.")
      }
      ggplot2::ggsave(file, plot = plot(), device = format, width = width, height = height,
        units = "in", dpi = 300, bg = "white", limitsize = TRUE)
    })
}

utils::globalVariables(c("lower", "middle", "upper", "ymin", "ymax", "sd",
  "retained_features", "density", "panel", "agreement_status", "estimate_a", "estimate_b", "x"))

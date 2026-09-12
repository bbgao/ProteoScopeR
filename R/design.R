# =============================================================================
# File: design.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Metadata editing, design construction, contrasts, and diagnostics.
# =============================================================================

ps_replace_sample_metadata <- function(imported, sample_ids) {
  imported <- as.data.frame(imported, stringsAsFactors = FALSE, check.names = FALSE)
  sample_ids <- as.character(sample_ids)
  sample_col <- ps_match_column(
    names(imported),
    c("^sample[._ ]?id$", "^sample$", "^run$")
  )
  if (is.null(sample_col)) {
    stop("Metadata needs a sample_id, sample, or run column.", call. = FALSE)
  }
  if (!identical(sample_col, "sample_id") && "sample_id" %in% names(imported)) {
    stop("Metadata contains ambiguous sample identifier columns.", call. = FALSE)
  }
  names(imported)[names(imported) == sample_col] <- "sample_id"
  imported$sample_id <- trimws(as.character(imported$sample_id))
  if (anyNA(imported$sample_id) || any(!nzchar(imported$sample_id))) {
    stop("Metadata sample identifiers cannot be missing or blank.", call. = FALSE)
  }
  duplicated_ids <- unique(imported$sample_id[duplicated(imported$sample_id)])
  if (length(duplicated_ids) > 0L) {
    stop(
      "Metadata contains duplicate sample identifiers: ",
      paste(duplicated_ids, collapse = ", "),
      call. = FALSE
    )
  }
  missing_ids <- setdiff(sample_ids, imported$sample_id)
  extra_ids <- setdiff(imported$sample_id, sample_ids)
  if (length(missing_ids) > 0L || length(extra_ids) > 0L) {
    details <- c(
      if (length(missing_ids) > 0L) {
        paste("missing:", paste(missing_ids, collapse = ", "))
      },
      if (length(extra_ids) > 0L) {
        paste("not in assay:", paste(extra_ids, collapse = ", "))
      }
    )
    stop(
      "Uploaded metadata must contain exactly one row for every assay sample (",
      paste(details, collapse = "; "), ").",
      call. = FALSE
    )
  }

  imported <- imported[match(sample_ids, imported$sample_id), , drop = FALSE]
  replacement <- default_sample_metadata(sample_ids)
  for (column in setdiff(names(imported), "sample_id")) {
    replacement[[column]] <- imported[[column]]
  }
  replacement$sample_id <- sample_ids
  rownames(replacement) <- replacement$sample_id
  replacement
}

ps_add_metadata_column <- function(sample_data,
                                   column,
                                   type = c("character", "numeric", "logical"),
                                   default = NULL) {
  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE, check.names = FALSE)
  type <- match.arg(type)
  column <- trimws(as.character(column)[1L])
  if (is.na(column) || !nzchar(column)) {
    stop("Enter a name for the new metadata column.", call. = FALSE)
  }
  column <- make.names(column)
  if (identical(column, "sample_id")) {
    stop("sample_id is reserved and cannot be added or replaced.", call. = FALSE)
  }
  if (column %in% names(sample_data)) {
    stop("Metadata already contains a column named: ", column, call. = FALSE)
  }

  default <- as.character(default %||% "")[1L]
  value <- switch(
    type,
    character = if (is.na(default)) "" else default,
    numeric = {
      if (is.na(default) || !nzchar(trimws(default))) {
        NA_real_
      } else {
        parsed <- suppressWarnings(as.numeric(default))
        if (!is.finite(parsed)) {
          stop("The numeric default must be blank or a finite number.", call. = FALSE)
        }
        parsed
      }
    },
    logical = {
      if (is.na(default) || !nzchar(trimws(default))) FALSE else ps_truthy(default)[1L]
    }
  )
  sample_data[[column]] <- rep(value, nrow(sample_data))
  rownames(sample_data) <- sample_data$sample_id
  attr(sample_data, "added_column") <- column
  sample_data
}

ps_delete_metadata_columns <- function(sample_data, columns) {
  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE, check.names = FALSE)
  columns <- unique(as.character(columns))
  columns <- columns[!is.na(columns) & nzchar(trimws(columns))]
  if (length(columns) == 0L) {
    stop("Select at least one metadata column to delete.", call. = FALSE)
  }
  if ("sample_id" %in% columns) {
    stop("sample_id is required and cannot be deleted.", call. = FALSE)
  }
  unknown <- setdiff(columns, names(sample_data))
  if (length(unknown) > 0L) {
    stop("Unknown metadata columns: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  sample_data[columns] <- NULL
  rownames(sample_data) <- sample_data$sample_id
  sample_data
}

ps_bulk_update_metadata <- function(sample_data, sample_ids, field, value) {
  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE, check.names = FALSE)
  sample_ids <- unique(as.character(sample_ids))
  if (length(sample_ids) == 0L) {
    stop("Select at least one sample to update.", call. = FALSE)
  }
  if (is.null(field) || length(field) == 0L || field %notin% names(sample_data)) {
    stop("Select an existing metadata field to update.", call. = FALSE)
  }
  if (identical(field, "sample_id")) {
    stop("sample_id cannot be changed with bulk editing.", call. = FALSE)
  }
  unknown <- setdiff(sample_ids, as.character(sample_data$sample_id))
  if (length(unknown) > 0L) {
    stop("Unknown sample identifiers: ", paste(unknown, collapse = ", "), call. = FALSE)
  }

  if (is.numeric(sample_data[[field]]) || identical(field, "dose")) {
    value <- suppressWarnings(as.numeric(value)[1L])
    if (!is.finite(value)) {
      stop(field, " must be a finite numeric value.", call. = FALSE)
    }
  } else if (is.logical(sample_data[[field]]) || identical(field, "reference")) {
    value <- ps_truthy(value)[1L]
  } else {
    value <- trimws(as.character(value)[1L])
    if (is.na(value) || !nzchar(value)) {
      stop("The replacement value cannot be blank.", call. = FALSE)
    }
    sample_data[[field]] <- as.character(sample_data[[field]])
  }
  sample_data[sample_data$sample_id %in% sample_ids, field] <- value
  rownames(sample_data) <- sample_data$sample_id
  sample_data
}

ps_metadata_group_levels <- function(sample_data, group_var) {
  if (is.null(sample_data) || is.null(group_var) || group_var %notin% names(sample_data)) {
    return(character())
  }
  values <- as.character(sample_data[[group_var]])
  values[is.na(values) | !nzchar(trimws(values))] <- "Unassigned"
  unique(values)
}

ps_order_metadata_by_groups <- function(sample_data, group_var, group_order) {
  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE, check.names = FALSE)
  if (group_var %notin% names(sample_data)) {
    stop("Group-order variable is missing from metadata: ", group_var, call. = FALSE)
  }
  current <- ps_metadata_group_levels(sample_data, group_var)
  group_order <- unique(as.character(group_order))
  if (!setequal(current, group_order) || length(current) != length(group_order)) {
    stop("Group order must contain every current group exactly once.", call. = FALSE)
  }
  values <- as.character(sample_data[[group_var]])
  values[is.na(values) | !nzchar(trimws(values))] <- "Unassigned"
  index <- order(match(values, group_order), seq_len(nrow(sample_data)))
  sample_data <- sample_data[index, , drop = FALSE]
  rownames(sample_data) <- sample_data$sample_id
  attr(sample_data, "group_order") <- group_order
  attr(sample_data, "group_order_var") <- group_var
  sample_data
}

ps_prepare_design_metadata <- function(sample_data) {
  preferred_group_order <- attr(sample_data, "group_order", exact = TRUE)
  preferred_group_var <- attr(sample_data, "group_order_var", exact = TRUE)
  sample_data <- as.data.frame(sample_data, stringsAsFactors = FALSE)
  categorical <- intersect(
    c("group", "batch", "subject", "time", "treatment", "sex", "plex"),
    names(sample_data)
  )
  for (column in categorical) {
    values <- as.character(sample_data[[column]])
    values[is.na(values) | !nzchar(trimws(values))] <- "Unassigned"
    levels <- unique(values)
    if (identical(column, preferred_group_var) &&
        !is.null(preferred_group_order) &&
        setequal(levels, preferred_group_order)) {
      levels <- preferred_group_order
    }
    sample_data[[column]] <- factor(values, levels = levels)
  }
  numeric_columns <- intersect(c("age", "dose"), names(sample_data))
  for (column in numeric_columns) {
    sample_data[[column]] <- ps_numeric(sample_data[[column]])
  }
  sample_data
}

ps_strip_random_terms <- function(formula_text) {
  text <- gsub("[+]?[[:space:]]*[(][^()]*(\\|)[^()]*[)]", "", formula_text, perl = TRUE)
  text <- gsub("[+][[:space:]]*[+]", "+", text)
  text <- gsub("~[[:space:]]*[+]", "~", text)
  trimws(text)
}

ps_formula_text <- function(design_type,
                            group_var,
                            fixed_effects,
                            interactions,
                            covariates,
                            subject_var,
                            custom_formula) {
  fixed_effects <- unique(setdiff(fixed_effects, c(group_var, "sample_id")))
  covariates <- unique(setdiff(covariates, c(group_var, "sample_id")))
  extras <- unique(c(fixed_effects, covariates))
  extras <- extras[nzchar(extras)]

  if (identical(design_type, "custom")) {
    text <- trimws(custom_formula %||% "")
    if (!startsWith(text, "~")) {
      text <- paste("~", text)
    }
    return(list(fixed = ps_strip_random_terms(text), mixed = text))
  }

  if (identical(design_type, "independent")) {
    terms <- c(paste0("0 + ", group_var), extras)
    fixed <- paste("~", paste(terms, collapse = " + "))
    return(list(fixed = fixed, mixed = fixed))
  }
  if (identical(design_type, "paired")) {
    terms <- c(paste0("0 + ", group_var), subject_var, extras)
    fixed <- paste("~", paste(unique(terms), collapse = " + "))
    mixed <- paste0(
      "~ ", paste(c(group_var, extras), collapse = " + "),
      " + (1 | ", subject_var, ")"
    )
    return(list(fixed = fixed, mixed = mixed))
  }
  if (identical(design_type, "repeated")) {
    interaction_term <- if (length(interactions) > 0L) {
      paste(interactions, collapse = " * ")
    } else if (all(c("treatment", "time") %in% c(group_var, extras, interactions))) {
      "treatment * time"
    } else {
      group_var
    }
    terms <- unique(c(interaction_term, extras))
    fixed <- paste("~", paste(terms, collapse = " + "))
    mixed <- paste0(fixed, " + (1 | ", subject_var, ")")
    return(list(fixed = fixed, mixed = mixed))
  }
  if (identical(design_type, "factorial")) {
    interaction_term <- if (length(interactions) >= 2L) {
      paste(interactions, collapse = " * ")
    } else {
      group_var
    }
    terms <- unique(c(interaction_term, extras))
    fixed <- paste("~", paste(terms, collapse = " + "))
    return(list(fixed = fixed, mixed = fixed))
  }
  stop("Unknown design type: ", design_type, call. = FALSE)
}

ps_friendly_design_names <- function(design, metadata, group_var) {
  original <- colnames(design)
  friendly <- make.names(original, unique = TRUE)
  if (group_var %in% names(metadata) && is.factor(metadata[[group_var]])) {
    levels_group <- levels(metadata[[group_var]])
    candidates <- make.names(paste0(group_var, levels_group))
    replacement <- make.names(levels_group)
    for (i in seq_along(candidates)) {
      hit <- which(make.names(original) == candidates[i])
      if (length(hit) == 1L) {
        friendly[hit] <- replacement[i]
      }
    }
  }
  friendly <- make.unique(friendly)
  colnames(design) <- friendly
  attr(design, "original_colnames") <- original
  design
}

#' Build an experimental design
#'
#' @param sample_data Sample metadata aligned to the assay.
#' @param design_type independent, paired, repeated, factorial, or custom.
#' @param group_var Primary biological group variable.
#' @param fixed_effects Additional categorical fixed effects.
#' @param interactions Variables to combine with interaction terms.
#' @param covariates Continuous or categorical covariates.
#' @param subject_var Subject/block identifier.
#' @param custom_formula Formula text for a custom design.
#' @return A list containing fixed and mixed formulas and the model matrix.
#' @export
build_design <- function(sample_data,
                         design_type = c("independent", "paired", "repeated", "factorial", "custom"),
                         group_var = "group",
                         fixed_effects = character(),
                         interactions = character(),
                         covariates = character(),
                         subject_var = "subject",
                         custom_formula = "~ 0 + group") {
  design_type <- match.arg(design_type)
  metadata <- ps_prepare_design_metadata(sample_data)
  required <- unique(c(group_var, fixed_effects, interactions, covariates))
  if (design_type %in% c("paired", "repeated")) {
    required <- unique(c(required, subject_var))
  }
  missing_columns <- setdiff(required[nzchar(required)], names(metadata))
  if (length(missing_columns) > 0L) {
    stop(
      "Design variables are missing from sample metadata: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
  for (column in required[required %in% names(metadata)]) {
    if (is.character(metadata[[column]]) || is.logical(metadata[[column]])) {
      values <- as.character(metadata[[column]])
      metadata[[column]] <- factor(values, levels = unique(values))
    }
  }
  formulas <- ps_formula_text(
    design_type, group_var, fixed_effects, interactions, covariates,
    subject_var, custom_formula
  )
  fixed_formula <- stats::as.formula(formulas$fixed)
  design <- stats::model.matrix(fixed_formula, data = metadata)
  rownames(design) <- metadata$sample_id
  design <- ps_friendly_design_names(design, metadata, group_var)

  list(
    type = design_type,
    group_var = group_var,
    subject_var = subject_var,
    fixed_effects = fixed_effects,
    interactions = interactions,
    covariates = covariates,
    fixed_formula = fixed_formula,
    fixed_formula_text = formulas$fixed,
    mixed_formula_text = formulas$mixed,
    matrix = design,
    sample_data = metadata
  )
}

ps_confounding_pairs <- function(metadata, columns) {
  columns <- columns[columns %in% names(metadata)]
  columns <- columns[vapply(metadata[columns], function(x) {
    is.factor(x) || is.character(x) || is.logical(x)
  }, logical(1))]
  if (length(columns) < 2L) {
    return(character())
  }
  pairs <- utils::combn(columns, 2L, simplify = FALSE)
  out <- vapply(pairs, function(pair) {
    a <- as.character(metadata[[pair[1L]]])
    b <- as.character(metadata[[pair[2L]]])
    one_a_per_b <- all(vapply(split(a, b), function(x) length(unique(x)) == 1L, logical(1)))
    one_b_per_a <- all(vapply(split(b, a), function(x) length(unique(x)) == 1L, logical(1)))
    if (one_a_per_b && one_b_per_a && length(unique(a)) > 1L) {
      paste(pair, collapse = " and ")
    } else {
      NA_character_
    }
  }, character(1))
  out[!is.na(out)]
}

ps_estimable <- function(contrast, design, tolerance = 1e-7) {
  tryCatch({
    qr_rows <- qr(t(design))
    fitted <- qr.fitted(qr_rows, contrast)
    max(abs(contrast - fitted), na.rm = TRUE) < tolerance
  }, error = function(e) FALSE)
}

# Condition diagnostics use a separate matrix so the fitted model, coefficient
# names, reference rows, and contrasts keep their original parameterization.
ps_design_condition_metrics <- function(matrix) {
  exact_condition <- function(x) {
    base::tryCatch({
      if (base::ncol(x) == 0L || base::nrow(x) < base::ncol(x) ||
          base::any(!base::is.finite(x))) return(Inf)
      value <- base::kappa(x, exact = TRUE)
      if (base::is.finite(value)) value else Inf
    }, error = function(e) Inf)
  }

  raw <- exact_condition(matrix)
  diagnostic <- matrix
  changed <- base::character()
  if (base::nrow(matrix) < 2L || base::ncol(matrix) == 0L ||
      base::any(!base::is.finite(matrix))) {
    return(base::list(raw = raw, scaled = Inf, scaled_columns = changed))
  }

  # Normalize nonzero constant columns; keep zero columns for rank detection.
  for (j in base::seq_len(base::ncol(diagnostic))) {
    x <- diagnostic[, j]
    if (base::all(x == x[1L]) && x[1L] != 0 && x[1L] != 1) {
      diagnostic[, j] <- x / x[1L]
      changed <- base::c(changed, base::colnames(diagnostic)[j])
    }
  }
  indicators <- base::vapply(base::seq_len(base::ncol(diagnostic)), function(j) {
    base::all(diagnostic[, j] %in% base::c(0, 1))
  }, base::logical(1))

  # Center only when the untouched indicator columns already span a constant
  # (an intercept or a complete set of group indicators). This preserves the
  # column space, including for custom formulas that omit the intercept.
  can_center <- base::any(indicators) && base::tryCatch({
    residual <- base::qr.resid(
      base::qr(diagnostic[, indicators, drop = FALSE]),
      base::rep(1, base::nrow(diagnostic))
    )
    base::max(base::abs(residual)) < 1e-10
  }, error = function(e) FALSE)

  for (j in base::which(!indicators)) {
    x <- diagnostic[, j]
    spread <- stats::sd(x)
    if (base::is.finite(spread) && spread > 0) {
      center <- if (can_center) base::mean(x) else 0
      diagnostic[, j] <- (x - center) / spread
      changed <- base::c(changed, base::colnames(diagnostic)[j])
    }
  }
  scaled <- exact_condition(diagnostic)
  if (base::qr(diagnostic)$rank < base::ncol(diagnostic)) scaled <- Inf
  base::list(raw = raw, scaled = scaled, scaled_columns = base::unique(changed))
}

#' Diagnose an experimental design
#'
#' @param design Result from `build_design()`.
#' @param assay Optional log2 assay for variance and power warnings.
#' @param effect_size Target log2 fold change for an approximate power warning.
#' @param alpha Significance level for the approximate power warning.
#' @param contrasts Optional contrast matrix.
#' @return Diagnostics report and numeric metrics.
#' @export
diagnose_design <- function(design,
                            assay = NULL,
                            effect_size = 1,
                            alpha = 0.05,
                            contrasts = NULL) {
  matrix <- design$matrix
  metadata <- design$sample_data
  group <- as.character(metadata[[design$group_var]])
  rank <- qr(matrix)$rank
  residual_df <- nrow(matrix) - rank
  conditioning <- ps_design_condition_metrics(matrix)
  condition_number <- conditioning$scaled
  reports <- list()
  add <- function(severity, check, count, message, action = "") {
    reports[[length(reports) + 1L]] <<- ps_message_row(
      severity, check, count, message, action
    )
  }

  rank_deficit <- ncol(matrix) - rank
  add(
    if (rank_deficit > 0L) "error" else "pass",
    "model_matrix_rank", rank_deficit,
    if (rank_deficit > 0L) {
      paste0("The design matrix is rank deficient by ", rank_deficit, " column(s).")
    } else {
      "The design matrix has full column rank."
    },
    "Remove aliased terms or add samples that separate confounded factors."
  )

  add(
    if (residual_df <= 0L) "error" else if (residual_df < 3L) "warning" else "pass",
    "residual_degrees_of_freedom", residual_df,
    paste0("Estimated residual degrees of freedom: ", residual_df, "."),
    "Simplify the model or increase biological replication when residual degrees of freedom are low."
  )
  add(
    if (!base::is.finite(condition_number) || condition_number > 100) "error" else
      if (condition_number > 30) "warning" else "pass",
    "condition_number", condition_number,
    base::paste0(
      "Scaled design condition number: ", base::signif(condition_number, 4),
      "; raw condition number: ", base::signif(conditioning$raw, 4),
      ". Both use exact singular values. Scaling is for diagnostics only."
    ),
    "High scaled values indicate possible near-confounding. Review redundant terms and covariate overlap between groups."
  )

  counts <- table(group)
  min_replicates <- min(counts)
  add(
    if (min_replicates < 2L) "error" else if (min_replicates < 3L) "warning" else "pass",
    "biological_replicates", min_replicates,
    paste0(
      "Smallest group has ", min_replicates, " sample(s): ",
      paste(names(counts), counts, sep = "=", collapse = ", "), "."
    ),
    "Three or more biological replicates per group is a practical minimum; power depends on variance and effect size."
  )

  confounds <- ps_confounding_pairs(
    metadata,
    unique(c(
      design$group_var, design$fixed_effects, design$interactions,
      design$covariates, all.vars(design$fixed_formula)
    ))
  )
  add(
    if (length(confounds) > 0L) "error" else "pass",
    "exact_factor_confounding", length(confounds),
    if (length(confounds) > 0L) {
      paste("Exact one-to-one factor confounding detected:", paste(confounds, collapse = "; "))
    } else {
      "No exact one-to-one confounding was detected among selected factors."
    },
    "A model cannot separate effects that always occur together."
  )

  if (!is.null(contrasts)) {
    estimable <- vapply(seq_len(ncol(contrasts)), function(i) {
      ps_estimable(contrasts[, i], matrix)
    }, logical(1))
    add(
      if (any(!estimable)) "error" else "pass",
      "contrast_estimability", sum(!estimable),
      if (any(!estimable)) {
        paste("Non-estimable contrasts:", paste(colnames(contrasts)[!estimable], collapse = ", "))
      } else {
        "All requested contrasts are estimable from the design."
      },
      "Revise the contrast or experimental design."
    )
  }

  within_sd <- 1
  if (!is.null(assay)) {
    feature_sd <- apply(assay, 1L, ps_safe_sd)
    within_sd <- stats::median(feature_sd[is.finite(feature_sd)], na.rm = TRUE)
    if (!is.finite(within_sd) || within_sd <= 0) {
      within_sd <- 1
    }
  }
  approximate_power <- tryCatch(
    stats::power.t.test(
      n = min_replicates,
      delta = effect_size,
      sd = within_sd,
      sig.level = alpha,
      type = "two.sample",
      alternative = "two.sided"
    )$power,
    error = function(e) NA_real_
  )
  add(
    if (is.finite(approximate_power) && approximate_power < 0.6) "warning" else "info",
    "approximate_power", approximate_power,
    paste0(
      "Approximate unadjusted two-group power for |log2FC|=", effect_size,
      " is ", if (is.finite(approximate_power)) sprintf("%.0f%%", 100 * approximate_power) else "not estimable", "."
    ),
    "This is a screening warning, not a substitute for simulation under the final model and FDR procedure."
  )

  list(
    ok = !any(vapply(reports, function(x) x$severity == "error", logical(1))),
    report = ps_bind_rows(reports),
    metrics = list(
      samples = nrow(matrix), coefficients = ncol(matrix), rank = rank,
      residual_df = residual_df, condition_number = condition_number,
      condition_number_raw = conditioning$raw,
      condition_number_scaled = condition_number,
      condition_scaled_columns = conditioning$scaled_columns,
      replicate_counts = counts, approximate_power = approximate_power,
      assumed_within_sd = within_sd
    )
  )
}

# ProteoScopeR Experimental Design backend revision: 2026-07-25-later-minus-earlier
# Automatic pairwise contrasts are intentionally later ordered group minus earlier ordered group.
ps_pairwise_contrasts <- function(metadata, group_var, design_names) {
  levels_group <- levels(factor(metadata[[group_var]], levels = unique(metadata[[group_var]])))
  if (length(levels_group) < 2L) {
    return(character())
  }
  pairs <- utils::combn(levels_group, 2L, simplify = FALSE)
  vapply(pairs, function(pair) {
    left <- make.names(pair[2L])
    right <- make.names(pair[1L])
    if (left %notin% design_names || right %notin% design_names) {
      left <- make.names(paste0(group_var, pair[2L]))
      right <- make.names(paste0(group_var, pair[1L]))
    }
    paste(left, "-", right)
  }, character(1))
}

ps_group_reference_rows <- function(design) {
  metadata <- design$sample_data
  group_var <- design$group_var
  if (group_var %notin% names(metadata)) {
    stop("The primary group variable is not present in sample metadata.", call. = FALSE)
  }
  group <- metadata[[group_var]]
  if (!is.factor(group)) group <- factor(group, levels = unique(group))
  group_levels <- levels(group)
  if (length(group_levels) < 2L) {
    stop("At least two primary-group levels are required for pairwise contrasts.", call. = FALSE)
  }

  reference <- metadata[rep(1L, length(group_levels)), , drop = FALSE]
  for (column in names(reference)) {
    value <- metadata[[column]]
    if (is.factor(value)) {
      reference[[column]] <- factor(
        rep(levels(value)[1L], nrow(reference)),
        levels = levels(value)
      )
    } else if (is.numeric(value)) {
      center <- stats::median(value, na.rm = TRUE)
      if (!is.finite(center)) center <- 0
      reference[[column]] <- rep(center, nrow(reference))
    } else if (is.logical(value)) {
      reference[[column]] <- rep(FALSE, nrow(reference))
    } else {
      reference[[column]] <- rep(as.character(value[1L]), nrow(reference))
    }
  }
  reference[[group_var]] <- factor(group_levels, levels = group_levels)
  original <- stats::model.matrix(design$fixed_formula, data = reference)
  original_names <- attr(design$matrix, "original_colnames") %||% colnames(design$matrix)
  missing_coefficients <- setdiff(original_names, colnames(original))
  if (length(missing_coefficients) > 0L) {
    stop(
      "Pairwise group contrasts could not reconstruct design coefficient(s): ",
      paste(missing_coefficients, collapse = ", "),
      call. = FALSE
    )
  }
  original <- original[, original_names, drop = FALSE]
  colnames(original) <- colnames(design$matrix)
  list(levels = group_levels, matrix = original)
}

ps_pairwise_contrast_matrix <- function(design) {
  reference <- ps_group_reference_rows(design)
  group_levels <- reference$levels
  original <- reference$matrix
  pairs <- utils::combn(seq_along(group_levels), 2L, simplify = FALSE)
  contrast <- vapply(pairs, function(pair) {
    original[pair[2L], ] - original[pair[1L], ]
  }, numeric(ncol(original)))
  if (is.null(dim(contrast))) contrast <- base::matrix(contrast, ncol = 1L)
  rownames(contrast) <- colnames(design$matrix)
  colnames(contrast) <- make.unique(vapply(pairs, function(pair) {
    paste0(make.names(group_levels[pair[2L]]), "-", make.names(group_levels[pair[1L]]))
  }, character(1)))
  contrast
}

ps_default_contrast_strings <- function(ordered_groups) {
  ordered_groups <- unique(trimws(as.character(ordered_groups)))
  ordered_groups <- ordered_groups[
    !is.na(ordered_groups) & nzchar(ordered_groups)
  ]
  if (length(ordered_groups) < 2L) return(character())
  as.vector(utils::combn(
    ordered_groups,
    2L,
    FUN = function(x) paste(x[2L], x[1L], sep = "-"),
    simplify = TRUE
  ))
}

ps_parse_group_contrast <- function(expression, group_levels) {
  expression <- trimws(as.character(expression)[1L])
  if (length(group_levels) < 2L) return(NULL)
  compact <- function(x) gsub("[`[:space:]]", "", as.character(x))
  expression_key <- compact(expression)
  pairs <- utils::combn(group_levels, 2L, simplify = FALSE)
  pairs <- c(pairs, lapply(pairs, rev))
  matches <- Filter(function(pair) {
    dash <- paste0(compact(pair[1L]), "-", compact(pair[2L]))
    versus <- paste0(compact(pair[1L]), "vs", compact(pair[2L]))
    identical(expression_key, dash) ||
      identical(tolower(expression_key), tolower(versus))
  }, pairs)
  if (length(matches) == 0L) return(NULL)
  if (length(matches) > 1L) {
    stop("Ambiguous group contrast: ", expression, call. = FALSE)
  }
  matches[[1L]]
}

ps_group_contrast_vector <- function(design, pair) {
  reference <- ps_group_reference_rows(design)
  left <- match(pair[1L], reference$levels)
  right <- match(pair[2L], reference$levels)
  if (is.na(left) || is.na(right)) {
    stop("Unknown group in contrast: ", paste(pair, collapse = "-"), call. = FALSE)
  }
  stats::setNames(
    reference$matrix[left, ] - reference$matrix[right, ],
    colnames(design$matrix)
  )
}

ps_normalize_contrast_expression <- function(expression) {
  gsub(
    "[[:space:]]+vs[[:space:]]+",
    "-",
    trimws(as.character(expression)[1L]),
    ignore.case = TRUE
  )
}

ps_simple_contrast <- function(expression, design_names) {
  compact <- gsub("[`[:space:]]", "", expression)
  if (!grepl("^[A-Za-z0-9_.+-]+$", compact)) {
    stop(
      "This contrast needs limma::makeContrasts(). Install limma or use simple A-B syntax.",
      call. = FALSE
    )
  }
  signed <- gsub("-", "+-", compact, fixed = TRUE)
  terms <- strsplit(signed, "+", fixed = TRUE)[[1L]]
  terms <- terms[nzchar(terms)]
  out <- stats::setNames(rep(0, length(design_names)), design_names)
  for (term in terms) {
    sign <- if (startsWith(term, "-")) -1 else 1
    name <- sub("^-", "", term)
    if (name %notin% design_names) {
      stop("Unknown design coefficient in contrast: ", name, call. = FALSE)
    }
    out[name] <- out[name] + sign
  }
  out
}

#' Build a custom contrast matrix
#'
#' @param contrasts Character vector of contrast expressions. When `NULL`, all
#'   pairwise contrasts of the primary group are generated.
#' @param design Result from `build_design()`.
#' @return A coefficient-by-contrast numeric matrix.
#' @export
build_contrast_matrix <- function(contrasts = NULL, design) {
  pairwise <- is.null(contrasts) || length(contrasts) == 0L ||
    (length(contrasts) == 1L && tolower(trimws(contrasts)) == "pairwise")
  if (pairwise) {
    return(ps_pairwise_contrast_matrix(design))
  }
  contrasts <- trimws(as.character(contrasts))
  contrasts <- contrasts[nzchar(contrasts)]
  if (length(contrasts) == 0L) {
    stop("No valid contrasts were specified.", call. = FALSE)
  }
  group_levels <- levels(design$sample_data[[design$group_var]])
  if (is.null(group_levels)) {
    group_levels <- unique(as.character(design$sample_data[[design$group_var]]))
  }
  labels <- character(length(contrasts))
  vectors <- lapply(seq_along(contrasts), function(i) {
    pair <- ps_parse_group_contrast(contrasts[i], group_levels)
    if (!is.null(pair)) {
      labels[i] <<- paste(pair, collapse = "-")
      return(ps_group_contrast_vector(design, pair))
    }
    expression <- ps_normalize_contrast_expression(contrasts[i])
    labels[i] <<- gsub("[[:space:]]+", "", expression)
    if (requireNamespace("limma", quietly = TRUE)) {
      value <- limma::makeContrasts(
        contrasts = expression,
        levels = colnames(design$matrix)
      )
      return(stats::setNames(as.numeric(value[, 1L]), rownames(value)))
    }
    ps_simple_contrast(expression, colnames(design$matrix))
  })
  matrix <- do.call(cbind, vectors)
  if (is.null(dim(matrix))) {
    matrix <- base::matrix(matrix, ncol = 1L)
  }
  rownames(matrix) <- colnames(design$matrix)
  colnames(matrix) <- make.unique(labels)
  matrix
}

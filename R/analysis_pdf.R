# Render the same analysis state used by the native and ZIP exports.
ps_write_analysis_pdf <- function(state, file) {
  data <- state$data
  fit <- state$differential$result
  config <- state$final_config
  design <- state$design
  group <- design$group_var %||% "group"
  pre <- state$missing$no_imputation_matrix %||% state$normalization$selected_matrix %||%
    state$filtering$filtered_matrix %||% analysis_assay(data)
  stage <- if (isTRUE(config$locked) && !is.null(state$differential$execution))
    "Scientist-approved analysis" else "Screening analysis"
  # Cairo can be compiled into R but fail to load its runtime libraries.
  # In that case cairo_pdf() may only warn and leave the current device active.
  previous <- grDevices::dev.cur()
  if (isTRUE(capabilities("cairo"))) {
    tryCatch(
      suppressWarnings(grDevices::cairo_pdf(file, width = 8.27, height = 11.69, onefile = TRUE)),
      error = function(e) NULL
    )
  }
  if (grDevices::dev.cur() == previous) {
    grDevices::pdf(file, width = 8.27, height = 11.69, onefile = TRUE)
  }
  report_device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(report_device), add = TRUE)

  page <- 0L
  section <- function(title, lines) {
    lines <- unlist(lapply(as.character(lines), function(line) {
      if (!nzchar(line)) return("")
      strwrap(line, width = 87L)
    }), use.names = FALSE)
    if (!length(lines)) lines <- "No record available for this stage."
    for (start in seq.int(1L, length(lines), by = 43L)) {
      page <<- page + 1L
      graphics::par(mar = c(2, 2.8, 2, 2.8))
      graphics::plot.new()
      graphics::plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
      graphics::text(0, .978, "ProteoScopeR", adj = 0, col = "#195C7A", font = 2)
      graphics::text(0, .929, title, adj = 0, cex = 1.35, font = 2)
      graphics::segments(0, .90, 1, .90, col = "#88A5AF")
      end <- min(start + 42L, length(lines))
      graphics::text(0, .872 - .019 * seq.int(0, end - start), lines[start:end],
                     adj = 0, cex = .85)
      graphics::text(0, 0, stage, adj = 0, col = "#496474", cex = .8)
      graphics::text(1, 0, page, adj = 1, cex = .8)
    }
  }
  records <- function(title, table) {
    lines <- character()
    if (is.data.frame(table) && nrow(table)) {
      lines <- unlist(lapply(seq_len(nrow(table)), function(i) {
        values <- vapply(table, function(column) {
          x <- column[[i]]
          if (is.numeric(x)) x <- format(signif(x, 5), trim = TRUE)
          paste(x, collapse = ", ")
        }, character(1))
        c(paste(names(table), values, sep = " = ", collapse = "    "), "")
      }), use.names = FALSE)
    }
    section(title, lines)
  }
  section("Analysis summary", c(stage,
    paste("Input:", data$source$filename %||% "Generated data"),
    paste("Input MD5:", data$source$md5 %||% "Unavailable"),
    paste("Imported features:", nrow(data$assay), "    Runs in this export:", ncol(data$assay)),
    paste("Features before imputation:", nrow(pre)),
    paste("Design:", design$fixed_formula_text %||% "Pending"),
    paste("Contrasts:", paste(design$contrast_strings, collapse = ", ")),
    paste("Normalization:", state$normalization$selected_method %||% "No normalization recorded"),
    paste("Missing values:", state$missing$selected_method %||% "No strategy recorded"),
    paste("Imputation seed:", state$missing$seed %||% "Unrecorded"),
    paste("FDR threshold:", fit$thresholds$fdr %||% "Unrecorded",
          "   Absolute log2 fold-change threshold:", fit$thresholds$fold_change %||% "Unrecorded"),
    paste("Configuration checksum:", config$lock_checksum_md5 %||% "No lock recorded"),
    "The accompanying ZIP includes the numerical matrices and full per-feature results."))
  records("Import validation", data$source$validation %||% validate_proteomics_data(data)$report)
  records("Detection filtering", state$filtering$summary)
  records("Design diagnostics", design$diagnostics$report)
  qc <- state$differential$final_sample_qc
  if (is.null(qc)) qc <- compute_sample_qc(data$assay, data$sample_data, data$feature_data, group)
  records("Sample QC", qc[, intersect(c("sample_id", "group", "missing_percent",
    "median_correlation", "replicate_consistency", "outlier_flag"), names(qc)), drop = FALSE])
  records("Screening comparisons - normalization",
          state$differential$screening$normalization %||% state$normalization$comparison$metrics)
  records("Screening comparisons - missing data",
          state$differential$screening$missing %||% state$missing$comparison$metrics)
  intensity <- rowMeans(pre, na.rm = TRUE)
  missing_fraction <- rowMeans(!is.finite(pre))
  measured <- is.finite(intensity)
  if (any(measured)) {
    graphics::par(mfrow = c(2, 1), mar = c(4.4, 4.5, 3.5, 1.5))
    graphics::plot(intensity[measured], missing_fraction[measured], pch = 16, cex = .5,
      col = grDevices::adjustcolor("#195C7A", .35), ylim = c(0, 1),
      xlab = "Mean observed log2 intensity", ylab = "Fraction missing",
      main = "Missingness before imputation")
    metadata <- data$sample_data[match(colnames(pre), data$sample_data$sample_id), , drop = FALSE]
    groups <- as.character(metadata[[group]])
    if (length(groups) && any(!is.na(groups))) {
      indices <- split(seq_along(groups), groups)
      graphics::boxplot(lapply(indices, function(j) rowMeans(!is.finite(pre[, j, drop = FALSE]))),
        xlab = "Group", ylab = "Fraction missing per feature", ylim = c(0, 1),
        main = "Within-group detection", col = "#B7D8D3")
    } else graphics::plot.new()
    graphics::par(mfrow = c(1, 1))
    page <- page + 1L
  }
  audit <- config$decision_audit
  records("Scientist decisions and AI provenance", ps_bind_rows(lapply(audit, as.data.frame)))
  records("Model input matrices", fit$input_matrices)
  if (length(unique(fit$input_matrices$matrix_md5)) > 1L) {
    section("Interpreting the model results",
      "Different input checksums identify workflows with different preprocessing. Their differences reflect both preprocessing and modeling.")
  }
  records("Differential results by contrast and engine", fit$engine_comparison)
  if (length(fit$errors)) section("Engine errors", paste(names(fit$errors), unlist(fit$errors)))
  section("Software and session", utils::capture.output(utils::sessionInfo()))
  invisible(file)
}

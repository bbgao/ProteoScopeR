testthat::test_that("normalization panels use every candidate and exact finite summaries", {
  m <- base::matrix(c(1, 2, NA, 4, 5, 6, 10, 11, 12, 13, 14, 15), nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("s1", "s2", "s3", "s4")))
  meta <- base::data.frame(sample_id = colnames(m), group = c("A", "A", "B", "B"))
  cmp <- ProteoScopeR::compare_normalizations(m, meta, c("none", "median"))
  p <- ProteoScopeR::plot_normalization_comparison(cmp, meta[4:1, ])
  testthat::expect_equal(nrow(p$data), 8L)
  testthat::expect_equal(as.character(unique(p$data$method)), c("None", "Median"))
  testthat::expect_equal(p$data$middle[1], 1.5)
  testthat::expect_equal(p$data$observed[1], 2L)
  testthat::expect_equal(nrow(ggplot2::ggplot_build(p)$layout$layout), 2L)
  testthat::expect_silent(ggplot2::ggplotGrob(p))
  testthat::expect_silent(ggplot2::ggplotGrob(ProteoScopeR::plot_normalization_comparison(cmp, meta, type = "variability")))
})

testthat::test_that("imputation counts align reordered IDs and distinguish retention from filling", {
  m <- base::matrix(c(1, NA, 3, 4, 5, 6), nrow = 3,
    dimnames = list(c("p1", "p2", "p3"), c("s1", "s2")))
  fill <- m; fill[2, 1] <- .1
  cmp <- list(matrices = list(none = m, minprob = fill[3:1, 2:1],
    complete_case = m[c(1, 3), ], proda_no_imputation = m))
  p <- ProteoScopeR::plot_missing_comparison(cmp, m)
  counts <- attr(p, "comparison_counts")
  testthat::expect_equal(counts$imputed_values, c(0L, 1L, 0L))
  testthat::expect_equal(counts$retained_features, c(3L, 3L, 2L))
  testthat::expect_false("proda_no_imputation" %in% counts$method)
  testthat::expect_equal(nrow(ggplot2::ggplot_build(p)$layout$layout), 3L)
  testthat::expect_silent(ggplot2::ggplotGrob(p))
  testthat::expect_silent(ggplot2::ggplotGrob(ProteoScopeR::plot_missing_comparison(cmp, m, "retained")))
  empty <- list(matrices = list(none = m, complete_case = m[FALSE, , drop = FALSE]))
  testthat::expect_equal(nrow(ggplot2::ggplot_build(ProteoScopeR::plot_missing_comparison(empty, m))$layout$layout), 2L)
})

ps_test_comparison_results <- function() {
  base::data.frame(feature_id = rep(c("p1", "p2", "p3", "p4"), 2),
    engine = rep(c("A", "B"), each = 4), contrast = "X-Y",
    estimate = c(1, -1, .5, 1, 1, -1, .5, NA),
    adj_p_value = c(.01, .05, .01, .01, .02, .04, .2, NA))
}

testthat::test_that("comparison thresholds, common sets and contrast boundaries are explicit", {
  r <- ps_test_comparison_results()
  other <- r; other$contrast <- "Y-Z"; other$adj_p_value <- 0
  cmp <- ProteoScopeR::compare_differential_methods(rbind(r, other), "X-Y")
  testthat::expect_equal(cmp$counts$testable, c(4L, 3L))
  testthat::expect_equal(cmp$counts$included, c(3L, 3L))
  testthat::expect_equal(cmp$counts$selected, c(2L, 2L))
  testthat::expect_equal(cmp$agreement$selected_intersection, 1L)
  testthat::expect_equal(cmp$agreement$jaccard, 1/3)
  testthat::expect_equal(cmp$results$adj_p_value, c(.01, .05, .01, .02, .04, .2))
  all <- ProteoScopeR::compare_differential_methods(r, "X-Y", feature_scope = "all_tested")
  testthat::expect_equal(all$counts$selected, c(3L, 2L))
  testthat::expect_equal(sum(all$membership$proteins), 4L)
  testthat::expect_error(ProteoScopeR::compare_differential_methods(rbind(r, r[1, ]), "X-Y"), "duplicate")
  testthat::expect_error(ProteoScopeR::compare_differential_methods(r, "X-Y", engines = "missing"), "Every selected engine")
  for (type in c("volcano", "agreement", "overlap")) {
    testthat::expect_silent(ggplot2::ggplotGrob(ProteoScopeR::plot_differential_comparison(cmp, type)))
  }
  empty <- ProteoScopeR::compare_differential_methods(r, "X-Y", fdr = .0001)
  testthat::expect_true(is.na(empty$agreement$jaccard))
  testthat::expect_silent(ggplot2::ggplotGrob(ProteoScopeR::plot_differential_comparison(empty, "overlap")))
  r$adj_p_value <- NA_real_
  empty <- ProteoScopeR::compare_differential_methods(r, "X-Y")
  testthat::expect_equal(empty$counts$included, c(0L, 0L))
  testthat::expect_silent(ggplot2::ggplotGrob(ProteoScopeR::plot_differential_comparison(empty)))
})

testthat::test_that("engine input provenance preserves missingness routing and error isolation", {
  testthat::skip_if_not_installed("imputeLCMD")
  d <- ProteoScopeR::simulate_proteomics_data(n_proteins = 40, replicates = 4)
  m <- ProteoScopeR::analysis_assay(d)
  design <- ProteoScopeR::build_design(d$sample_data)
  filled <- ProteoScopeR::impute_proteomics(m, "minprob")
  r <- suppressWarnings(ProteoScopeR::run_differential(filled, design, "Treatment-Control",
    engines = c("linear_model", "limma"), engine_matrices = list(limma = m), workers = 1))
  testthat::expect_equal(r$input_matrices$missing_values[r$input_matrices$engine == "linear_model"], 0L)
  if (requireNamespace("limma", quietly = TRUE)) {
    testthat::expect_equal(length(unique(r$input_matrices$matrix_md5)), 2L)
  }
  bad <- ProteoScopeR::run_differential(m, design, "Treatment-Control",
    engines = c("linear_model", "limma"), engine_matrices = list(limma = m[, -1]), workers = 1)
  testthat::expect_true("linear_model" %in% names(bad$by_engine))
  testthat::expect_true("limma" %in% names(bad$errors))
})

testthat::test_that("normalization comparison renders without applying a selected method", {
  d <- ProteoScopeR::simulate_proteomics_data(n_proteins = 40, replicates = 4)
  rv <- shiny::reactiveValues(data = d, normalization = NULL, filtering = NULL,
    active_matrix = NULL, missing = NULL, differential = NULL, analysis_events = list())
  shiny::testServer(ProteoScopeR:::mod_normalization_server, args = list(rv = rv), {
    suppressWarnings(session$flushReact())
    session$setInputs(methods = c("none", "median"), group_var = "group", batch_var = "",
      comparison_type = "distribution")
    session$setInputs(run_comparison = 1)
    testthat::expect_null(rv$normalization$selected_matrix)
    testthat::expect_equal(length(unique(normalization_comparison_plot()$data$method)), 2L)
    testthat::expect_true(is.list(output$method_comparison))
  })
})

testthat::test_that("Shiny engine comparison reacts to contrast and threshold changes", {
  d <- ProteoScopeR::simulate_proteomics_data(n_proteins = 40, replicates = 4)
  r <- ps_test_comparison_results()
  other <- r; other$contrast <- "Y-Z"; other$adj_p_value <- .9
  rv <- shiny::reactiveValues(data = d, design = NULL, normalization = NULL, filtering = NULL,
    active_matrix = NULL, missing = NULL, differential = list(result = list(results = rbind(r, other))))
  shiny::testServer(ProteoScopeR:::mod_differential_server, args = list(rv = rv), {
    suppressWarnings(session$flushReact())
    session$setInputs(selected_contrast = "X-Y", comparison_engines = c("A", "B"),
      comparison_scope = "common_tested", comparison_type = "volcano", fdr = .05, fold_change = .5)
    testthat::expect_equal(differential_comparison()$counts$selected, c(2L, 2L))
    testthat::expect_true(is.list(output$method_comparison))
    session$setInputs(fdr = .015)
    testthat::expect_equal(differential_comparison()$counts$selected, c(2L, 0L))
    session$setInputs(selected_contrast = "Y-Z")
    testthat::expect_equal(differential_comparison()$counts$selected, c(0L, 0L))
  })
})

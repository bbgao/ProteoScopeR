testthat::test_that("canonical MinProb exactly delegates to imputeLCMD", {
  testthat::skip_if_not_installed("imputeLCMD")
  set.seed(18)
  x <- matrix(stats::rnorm(600, 20, 2), 100, 6,
    dimnames = list(paste0("p", 1:100), paste0("s", 1:6)))
  x[cbind(1:25, rep(1:5, 5))] <- NA_real_
  set.seed(1701)
  expected <- imputeLCMD::impute.MinProb(x, q = .01, tune.sigma = 1)
  set.seed(90); before <- .Random.seed
  actual <- ProteoScopeR::impute_proteomics(x, "minprob", seed = 1701)
  testthat::expect_identical(.Random.seed, before)
  testthat::expect_equal(as.numeric(actual), as.numeric(expected), tolerance = 0)
  testthat::expect_identical(dimnames(actual), dimnames(x))
  testthat::expect_identical(actual[is.finite(x)], x[is.finite(x)])
  testthat::expect_identical(attr(actual, "imputation_parameters")$implementation, "imputeLCMD::impute.MinProb")
  testthat::expect_error(ProteoScopeR::impute_proteomics(x, "minprob", minprob_shift = 1.8), "Legacy Gaussian")
  testthat::expect_error(ProteoScopeR::impute_proteomics(x, "minprob", minprob_q = 0), "minprob_q")
  testthat::expect_error(ProteoScopeR::impute_proteomics(x, "minprob", minprob_tune_sigma = -1), "minprob_tune_sigma")
  x[, 1] <- NA_real_
  testthat::expect_error(ProteoScopeR::impute_proteomics(x, "minprob"), "two observed")
})

testthat::test_that("agreement uses zero as white regardless of the title", {
  m <- matrix(c(-1, 0, 0, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  plot <- ProteoScopeR:::ps_plot_matrix_heatmap(m, "Log2 fold-change agreement", limits = c(-1, 1), midpoint = 0)
  scale <- plot$scales$get_scales("fill")
  testthat::expect_identical(toupper(scale$map(0)), "#FFFFFF")
  testthat::expect_identical(toupper(scale$map(c(-1, 1))), c("#3B4CC0", "#B40426"))
})

testthat::test_that("schema and example preserve singleton arrays and scoped choices", {
  fixture <- ps_test_final_fixture(); cfg <- fixture$config
  schema <- ProteoScopeR:::ps_workflow_recommendation_schema(cfg)
  text <- jsonlite::toJSON(schema, auto_unbox = TRUE)
  parsed <- jsonlite::fromJSON(text, simplifyVector = FALSE)
  testthat::expect_type(parsed$properties$recommendations$properties$differential_engines$items$enum, "list")
  response <- ProteoScopeR:::ps_example_ai_response(cfg)
  parsed_response <- jsonlite::fromJSON(jsonlite::toJSON(response, auto_unbox = TRUE), simplifyVector = FALSE)
  testthat::expect_true(ProteoScopeR::validate_ai_recommendations(parsed_response, fixture$data, cfg)$valid)
  bad <- response; bad$recommendations$differential_engines <- "linear_model"
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(bad, fixture$data, cfg)$valid)
  bad <- response; bad$recommendations$differential_engines <- list("limma")
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(bad, fixture$data, cfg)$valid)
  bad <- response; bad$recommendations$normalization_evidence <- list("not a scalar")
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(bad, fixture$data, cfg)$valid)
  bad <- response; bad$warnings <- list(list(code = "stop()"))
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(bad, fixture$data, cfg)$valid)
  bad <- response; bad$unresolved_questions <- as.list(letters[1:4])
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(bad, fixture$data, cfg)$valid)
  bad <- response; bad$review_id <- "stale"
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(bad, fixture$data, cfg)$valid)
  old <- response; old$review_id <- NULL
  check <- ProteoScopeR::validate_ai_recommendations(old, fixture$data, cfg)
  testthat::expect_true(check$valid); testthat::expect_true(any(grepl("Legacy", check$warnings)))
})

testthat::test_that("pseudonymized recommendations map back before scientist approval", {
  fixture <- ps_test_final_fixture(); cfg <- fixture$config
  response <- ProteoScopeR:::ps_example_ai_response(cfg)
  response$flagged_samples <- list(list(sample_id = "sample_001", action = "investigate",
    evidence = list("Review QC"), confidence = "high"))
  path <- tempfile(fileext = ".json"); on.exit(unlink(path), add = TRUE)
  ProteoScopeR:::ps_write_json(response, path)
  imported <- ProteoScopeR::import_ai_recommendations(path, fixture$data, cfg)
  testthat::expect_true(attr(imported, "validation")$valid)
  testthat::expect_identical(imported$flagged_samples[[1]]$sample_id, colnames(fixture$data$assay)[1])
  duplicate <- response; duplicate$flagged_samples[[2]] <- duplicate$flagged_samples[[1]]
  duplicate$flagged_samples[[2]]$sample_id <- colnames(fixture$data$assay)[1]
  testthat::expect_false(ProteoScopeR::validate_ai_recommendations(duplicate, fixture$data, cfg)$valid)
})

testthat::test_that("scientist rationale survives collection and is required for changes", {
  rows <- data.frame(decision = "missing_data_method", pass1_value = "none",
    ai_recommendation = "none", final_value = "none", status = "accepted",
    evidence = "QC", ai_confidence = "high", scientist_rationale = "")
  input <- list(decision_value_1 = "complete_case", decision_rationale_1 = "Sensitivity analysis only")
  collected <- ProteoScopeR:::ps_ai_collect_decisions(input, rows)
  testthat::expect_identical(collected$scientist_rationale, "Sensitivity analysis only")
  testthat::expect_true(ProteoScopeR:::ps_validate_scientist_decisions(collected)$valid)
  collected$scientist_rationale <- ""
  testthat::expect_false(ProteoScopeR:::ps_validate_scientist_decisions(collected)$valid)
  html <- as.character(ProteoScopeR:::ps_ai_decision_card(shiny::NS("test"), rows, 1))
  testthat::expect_match(html, "confidence: high", fixed = TRUE)
})

testthat::test_that("legacy MinProb is never silently reinterpreted in approved execution", {
  fixture <- ps_test_final_fixture(); cfg <- fixture$config
  cfg$locked <- cfg$locked_at <- cfg$lock_checksum_md5 <- NULL
  cfg$missing_data$selected_method <- "minprob"
  cfg$missing_data$minprob_implementation <- NULL
  cfg <- ProteoScopeR::lock_final_config(cfg, data.frame(decision=character(), final_value=character(), status=character()))
  testthat::expect_error(ProteoScopeR::run_final_analysis(fixture$data, cfg, workers=1L), "does not identify canonical MinProb")
})

testthat::test_that("About exposes author version and license", {
  html <- paste(as.character(ProteoScopeR:::app_about_ui()), collapse = "")
  testthat::expect_match(html, "Benbo Gao", fixed = TRUE)
  testthat::expect_match(html, paste0("v", ProteoScopeR:::ps_proteoscope_version()), fixed = TRUE)
  testthat::expect_match(html, "MIT License", fixed = TRUE)
})

testthat::test_that("privacy copy minimizes metadata in both AI packages", {
  fixture <- ps_test_final_fixture(); data <- fixture$data
  data$sample_data$private_clinical_note <- "private-field-marker"
  data$sample_data$ColName <- paste0("identifiable-file-", seq_len(ncol(data$assay)))
  design <- ProteoScopeR::build_design(data$sample_data)
  design$contrast_strings <- "Treatment-Control"
  cfg <- ProteoScopeR:::ps_config_from_state(data, design,
    normalization=list(selected_method="median"), missing=list(selected_method="none"),
    differential=list(engines="linear_model"))
  cfg <- ProteoScopeR::lock_final_config(cfg, data.frame(decision=character(), final_value=character(), status=character()))
  state <- ProteoScopeR::run_final_analysis(data, cfg, workers=1L)
  for (phase in c("review", "interpretation")) {
    target <- tempfile(fileext=".zip"); dest <- tempfile(); dir.create(dest)
    if (phase == "review") {
      ProteoScopeR::export_ai_review_package(data, cfg, state$design, state$filtering,
        state$normalization, state$missing, state$differential, target, redact_sample_labels=TRUE)
    } else ProteoScopeR::export_ai_interpretation_package(data, cfg, state$differential, target, redact_sample_labels=TRUE)
    utils::unzip(target, exdir=dest)
    qc_file <- if (phase == "review") "sample_qc.csv" else "final_sample_qc.csv"
    qc <- utils::read.csv(file.path(dest, qc_file))
    testthat::expect_false(any(c("private_clinical_note", "ColName") %in% names(qc)))
    testthat::expect_true(all(grepl("^sample_", qc$sample_id)))
    testthat::expect_true(file.exists(file.path(dest, "PRIVACY.md")))
    unlink(target); unlink(dest, recursive=TRUE)
  }
})


testthat::test_that("YAML recommendations preserve arrays and never evaluate expressions", {
  testthat::skip_if_not_installed("yaml")
  fixture <- ps_test_final_fixture(); cfg <- fixture$config
  response <- ProteoScopeR:::ps_example_ai_response(cfg)
  path <- tempfile(fileext = ".yaml"); on.exit(unlink(path), add = TRUE)
  yaml::write_yaml(response, path)
  imported <- ProteoScopeR::import_ai_recommendations(path, fixture$data, cfg)
  testthat::expect_true(attr(imported, "validation")$valid)
  testthat::expect_type(imported$recommendations$differential_engines, "list")
  response$recommendations$differential_engines <- "linear_model"
  yaml::write_yaml(response, path)
  bad <- ProteoScopeR::import_ai_recommendations(path, fixture$data, cfg)
  testthat::expect_false(attr(bad, "validation")$valid)
  old <- options(yaml.eval.expr = TRUE, proteoscope_yaml_executed = FALSE)
  on.exit(options(old), add = TRUE)
  writeLines('unexpected: !expr options(proteoscope_yaml_executed = TRUE)', path)
  bad <- suppressWarnings(ProteoScopeR::import_ai_recommendations(path, fixture$data, cfg))
  testthat::expect_false(getOption("proteoscope_yaml_executed"))
  testthat::expect_false(attr(bad, "validation")$valid)
})

testthat::test_that("sample pseudonyms do not corrupt method names or numeric metrics", {
  map <- c(A = "sample_001", `1` = "sample_002", pmCNV1 = "sample_003", pmCNV10 = "sample_004")
  text <- c("proDA", "A is flagged", "1.25", "1", "pmCNV10 and pmCNV1")
  testthat::expect_identical(ProteoScopeR:::ps_ai_redact_text(text, map),
    c("proDA", "sample_001 is flagged", "1.25", "sample_002", "sample_004 and sample_003"))
})

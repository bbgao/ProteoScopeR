testthat::test_that('approval recalculates matrices and results from original observations', {
  fixture <- ps_test_final_fixture()
  state <- ProteoScopeR::run_final_analysis(fixture$data, fixture$config, workers = 1L)
  expected <- ProteoScopeR::normalize_proteomics(ProteoScopeR::analysis_assay(fixture$data),
    'median', fixture$data$sample_data)
  testthat::expect_equal(state$normalization$selected_matrix, expected)
  testthat::expect_identical(is.na(state$missing$selected_matrix), is.na(expected))
  testthat::expect_true(any(state$differential$result$results$n_obs < ncol(expected)))
  testthat::expect_identical(state$differential$execution$config_checksum_md5, fixture$config$lock_checksum_md5)
  testthat::expect_equal(nrow(state$differential$result$engine_comparison), 1L)
})

testthat::test_that('screening, tampered and stale results cannot be exported as final', {
  fixture <- ps_test_final_fixture()
  state <- ProteoScopeR::run_final_analysis(fixture$data, fixture$config, workers = 1L)
  target <- tempfile(fileext = '.zip')
  on.exit(unlink(target), add = TRUE)
  screening <- state$differential; screening$execution <- NULL
  testthat::expect_error(ProteoScopeR::export_ai_interpretation_package(fixture$data, fixture$config, screening, target), 'Run the approved analysis')
  changed <- state$differential
  changed$result$results$estimate[1] <- 100
  testthat::expect_error(ProteoScopeR::export_ai_interpretation_package(fixture$data, fixture$config, changed, target), 'Run the approved analysis')
  changed_data <- fixture$data; changed_data$sample_data$group[1] <- 'Treatment'
  testthat::expect_error(ProteoScopeR::run_final_analysis(changed_data, fixture$config), 'changed')
  testthat::expect_false(ProteoScopeR:::ps_final_state_current(state, changed_data, fixture$config))
  ProteoScopeR::export_ai_interpretation_package(fixture$data, fixture$config, state$differential, target)
  directory <- tempfile(); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE), add = TRUE)
  utils::unzip(target, exdir = directory)
  summary <- jsonlite::read_json(file.path(directory, 'final_result_summary.json'), simplifyVector = TRUE)
  tab <- state$differential$result$results
  expected <- sum(is.finite(tab$adj_p_value) & tab$adj_p_value < .05 & is.finite(tab$estimate) & abs(tab$estimate) >= .5)
  testthat::expect_equal(summary$significant_by_engine$linear_model, expected)
  testthat::expect_true(file.exists(file.path(directory, 'execution_receipt.json')))
})

testthat::test_that('configuration locks survive JSON round trips and detect edits', {
  fixture <- ps_test_final_fixture()
  path <- tempfile(fileext = '.json'); on.exit(unlink(path), add = TRUE)
  ProteoScopeR:::ps_write_json(fixture$config, path)
  imported <- ProteoScopeR::import_proteoscope_config(path, fixture$data)
  # The validation attribute is outside the configuration payload.
  testthat::expect_true(ProteoScopeR:::ps_verify_lock_checksum(imported))
  imported$normalization$selected_method <- 'none'
  testthat::expect_false(ProteoScopeR:::ps_verify_lock_checksum(imported))
})

testthat::test_that('approved sample exclusion is applied before model fitting', {
  fixture <- ps_test_final_fixture()
  cfg <- fixture$config; cfg$locked <- cfg$locked_at <- cfg$lock_checksum_md5 <- NULL
  cfg$sample_decisions <- NULL
  cfg <- ProteoScopeR::lock_final_config(cfg, data.frame(
    decision = paste0('sample:', colnames(fixture$data$assay)[1]), final_value = 'exclude', status = 'manual', scientist_rationale = 'Predefined exclusion in test fixture'))
  state <- ProteoScopeR::run_final_analysis(fixture$data, cfg, workers = 1L)
  testthat::expect_equal(ncol(state$data$assay), 7L)
  testthat::expect_equal(nrow(state$design$matrix), 7L)
  testthat::expect_false(colnames(fixture$data$assay)[1] %in% state$differential$final_sample_qc$sample_id)
})

testthat::test_that('filtering and complete-case selection are recomputed', {
  fixture <- ps_test_final_fixture()
  cfg <- fixture$config; cfg$locked <- cfg$locked_at <- cfg$lock_checksum_md5 <- NULL
  cfg$filtering <- list(applied = TRUE, retained_features = 40L, rule = 'overall',
    overall_min = .75, group_min = .7, group_variable = 'group')
  cfg$missing_data$candidate_methods <- c('none', 'complete_case')
  cfg$missing_data$selected_method <- 'complete_case'
  cfg <- ProteoScopeR::lock_final_config(cfg, data.frame(decision = character(), final_value = character(), status = character()))
  state <- ProteoScopeR::run_final_analysis(fixture$data, cfg, workers = 1L)
  matrix <- ProteoScopeR::analysis_assay(fixture$data)
  testthat::expect_equal(rownames(state$filtering$filtered_matrix), rownames(matrix)[rowMeans(is.finite(matrix)) >= .75])
  testthat::expect_equal(rownames(state$missing$selected_matrix), rownames(matrix)[rowSums(!is.finite(matrix)) == 0L])
})

testthat::test_that('final summary honors nondefault FDR and effect cutoffs', {
  fixture <- ps_test_final_fixture()
  cfg <- fixture$config
  cfg$locked <- cfg$locked_at <- cfg$lock_checksum_md5 <- NULL
  cfg$differential$fdr_threshold <- .2
  cfg$differential$absolute_log2fc_threshold <- 0
  cfg <- ProteoScopeR::lock_final_config(cfg, data.frame(decision=character(), final_value=character(), status=character()))
  state <- ProteoScopeR::run_final_analysis(fixture$data, cfg, workers=1L)
  target <- tempfile(fileext='.zip'); directory<-tempfile();dir.create(directory)
  on.exit({unlink(target);unlink(directory,recursive=TRUE)},add=TRUE)
  ProteoScopeR::export_ai_interpretation_package(fixture$data,cfg,state$differential,target)
  utils::unzip(target,exdir=directory)
  summary<-jsonlite::read_json(file.path(directory,'final_result_summary.json'),simplifyVector=TRUE)
  tab<-state$differential$result$results
  testthat::expect_equal(summary$significance_thresholds$adjusted_p_less_than,.2)
  testthat::expect_equal(summary$significant_by_engine$linear_model,sum(is.finite(tab$adj_p_value)&tab$adj_p_value<.2))
})

testthat::test_that('near-identical medians do not inflate QC scores', {
  z <- ProteoScopeR:::ps_robust_z
  x <- c(rep(14.82, 30L), rep(14.82 + 1e-9, 30L), 14.95)
  testthat::expect_equal(z(x), as.numeric(scale(x)), tolerance = 1e-8)
  testthat::expect_identical(z(c(1, 1, NA_real_, Inf)), c(0, 0, NA_real_, NA_real_))
  testthat::expect_true(all(is.na(z(c(NA_real_, Inf)))))
  testthat::expect_equal(z(1:10), ((1:10) - median(1:10)) / stats::mad(1:10))
})

testthat::test_that('log files use the log folder without an MSstats prefix', {
  directory <- tempfile('logs with spaces ')
  old <- options(ProteoScopeR.log_dir = directory)
  on.exit({options(old); unlink(directory, recursive = TRUE)}, add = TRUE)
  a <- ProteoScopeR:::ps_msstats_log_path('dataProcess')
  b <- ProteoScopeR:::ps_msstats_log_path('groupComparison')
  c <- ProteoScopeR:::ps_msstats_log_path('dataProcess')
  testthat::expect_true(all(file.exists(c(a, b, c))))
  # Compare canonical paths using the same separators on every platform.
  testthat::expect_identical(
    normalizePath(dirname(a), winslash = "/", mustWork = TRUE),
    normalizePath(directory, winslash = "/", mustWork = TRUE)
  )
  testthat::expect_match(basename(a), '^dataProcess_log_.*\\.log$')
  testthat::expect_match(basename(b), '^groupComparison_log_.*\\.log$')
  testthat::expect_length(unique(c(a, b, c)), 3L)
  testthat::expect_false(any(grepl('^MSstats_', basename(c(a, b, c)))))
})

testthat::test_that('QRILC returns a named matrix and preserves observed cells', {
  testthat::skip_if_not_installed('imputeLCMD')
  set.seed(23)
  x <- matrix(rnorm(600, 20, 2), 100, 6,
    dimnames = list(paste0('p', 1:100), paste0('s', 1:6)))
  x[sample(length(x), 60)] <- NA_real_
  y <- ProteoScopeR::impute_proteomics(x, 'qrilc', seed = 17L)
  testthat::expect_identical(dimnames(y), dimnames(x))
  testthat::expect_true(all(is.finite(y)))
  testthat::expect_equal(y[!is.na(x)], x[!is.na(x)])
  testthat::expect_identical(y, ProteoScopeR::impute_proteomics(x, 'qrilc', seed = 17L))
})

testthat::test_that('native exports preserve actual preprocessing and results', {
  fixture <- ps_test_final_fixture()
  final <- ProteoScopeR::run_final_analysis(fixture$data, fixture$config, workers = 1L)
  rv <- list(data = fixture$data, analysis_events = list(),
    ai_workflow = list(final_config = fixture$config, final_analysis = final))
  snapshot <- ProteoScopeR:::ps_native_export_snapshot(rv)
  testthat::expect_s3_class(snapshot, 'ProteoScopeData')
  testthat::expect_identical(snapshot$analysis_state$differential$result$results, final$differential$result$results)
  testthat::expect_null(snapshot$analysis_state$ai_workflow$final_analysis)
  testthat::expect_true('export_xomics_rdata' %in% getNamespaceExports('ProteoScopeR'))
})

testthat::test_that('ZIP export accepts relative destination paths', {
  directory <- tempfile(); dir.create(directory)
  old <- getwd(); on.exit({setwd(old);unlink(directory,recursive=TRUE)},add=TRUE)
  setwd(directory);dir.create('input');dir.create('output');writeLines('example','input/evidence.txt')
  ProteoScopeR:::ps_zip_dir(normalizePath('input'),'output/evidence.zip')
  testthat::expect_true(file.exists('output/evidence.zip'))
  testthat::expect_true('evidence.txt' %in% utils::unzip('output/evidence.zip',list=TRUE)$Name)
})

testthat::test_that('MSstats writes both real processing logs to the selected folder', {
  testthat::skip_if_not_installed('MSstats')
  directory<-tempfile();dir.create(directory)
  old<-options(ProteoScopeR.log_dir=file.path(directory,'log'))
  on.exit({options(old);unlink(directory,recursive=TRUE)},add=TRUE)
  set.seed(17)
  x<-matrix(stats::rnorm(180,20,1),30,6,dimnames=list(paste0('p',1:30),paste0('s',1:6)))
  metadata<-data.frame(sample_id=colnames(x),group=rep(c('Control','Treatment'),each=3),subject=colnames(x))
  design<-ProteoScopeR::build_design(metadata)
  ignored<-utils::capture.output(result<-ProteoScopeR::run_differential(x,design,'Treatment-Control',engines='MSstats',workers=1L))
  testthat::expect_length(result$errors,0L)
  testthat::expect_equal(nrow(result$results),30L)
  files<-list.files(directory,recursive=TRUE)
  testthat::expect_length(files,2L)
  testthat::expect_true(all(grepl('^log/(dataProcess|groupComparison)_log_.*\\.log$',files)))
})

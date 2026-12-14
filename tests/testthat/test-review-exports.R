testthat::test_that("zero replacement affects only the requested exported values", {
  data <- simulate_proteomics_data(n_proteins = 40L)
  data$assay[1, 1] <- NA_real_
  for (replace in c(FALSE, TRUE)) {
    file <- tempfile(fileext = ".RData")
    on.exit(unlink(file), add = TRUE)
    export_xomics_rdata(data, missing = list(selected_matrix = data$assay),
                        output_file = file, zero_nonfinite = replace)
    obj <- new.env(parent = emptyenv())
    load(file, envir = obj)
    expected <- if (replace) 0 else NA_real_
    testthat::expect_equal(obj$data_wide[1, 1], expected)
    testthat::expect_equal(obj$data_long$expr[1], expected)
    testthat::expect_true(is.na(obj$data_long$rawexpr[1]))
    testthat::expect_identical(attr(obj$MetaData, "zero_nonfinite"), replace)
  }
})

testthat::test_that("an approved bundle includes a combined PDF in the checksum manifest", {
  fixture <- ps_test_final_fixture()
  run <- run_final_analysis(fixture$data, fixture$config, workers = 1L)
  folder <- tempfile()
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  args <- run[c("data", "design", "filtering", "normalization", "missing", "differential", "final_config")]
  file <- do.call(export_analysis_bundle, c(args, list(output_file = file.path(folder, "bundle.zip"))))
  utils::unzip(file, files = c("analysis_report.pdf", "checksums.csv"), exdir = folder)
  pdf <- file.path(folder, "analysis_report.pdf")
  testthat::expect_identical(rawToChar(readBin(pdf, "raw", 4L)), "%PDF")
  sums <- utils::read.csv(file.path(folder, "checksums.csv"))
  testthat::expect_equal(sums$md5[sums$file == "analysis_report.pdf"], unname(tools::md5sum(pdf)))
})

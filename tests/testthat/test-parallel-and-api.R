# =============================================================================
# File: test-parallel-and-api.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test parallel worker handling and the public import API boundary.
# =============================================================================

testthat::test_that("worker counts are validated and capped by task count", {
  worker_count <- getFromNamespace(
    "ps_differential_worker_count",
    "ProteoScopeR"
  )

  testthat::expect_equal(worker_count(1L, 8L), 1L)
  testthat::expect_equal(worker_count(3L, 8L), 3L)
  testthat::expect_equal(worker_count(4L, 2L), 2L)
  testthat::expect_error(worker_count(2L, 0L), "positive")
})

testthat::test_that("the retired MSstatsConvert import API is absent", {
  namespace <- asNamespace("ProteoScopeR")
  testthat::expect_false(
    exists("import_msstats_platform", envir = namespace, inherits = FALSE)
  )
  testthat::expect_false(
    exists("ps_msstats_file_roles", envir = namespace, inherits = FALSE)
  )
})

testthat::test_that("explicit platform registries remain available", {
  platforms <- ProteoScopeR::proteomics_platforms()
  testthat::expect_true(all(c("DDA", "DIA", "Affinity-based") %in% names(platforms)))
  testthat::expect_true("maxquant" %in% unname(platforms$DDA))
  testthat::expect_true("diann" %in% unname(platforms$DIA))
  testthat::expect_true("somascan" %in% unname(platforms[["Affinity-based"]]))
})

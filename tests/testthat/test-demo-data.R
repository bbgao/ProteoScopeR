# =============================================================================
# File: test-demo-data.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test independent-group demonstration-data invariants.
# =============================================================================

testthat::test_that("the realistic demo is an independent-groups design", {
  object <- ProteoScopeR::simulate_proteomics_data(
    n_proteins = 60L,
    replicates = 3L,
    seed = 1701L
  )

  testthat::expect_s3_class(object, "ProteoScopeData")
  testthat::expect_equal(ncol(object$assay), 6L)
  testthat::expect_equal(anyDuplicated(object$sample_data$subject), 0L)
  testthat::expect_equal(
    length(unique(object$sample_data$subject)),
    nrow(object$sample_data)
  )
  testthat::expect_identical(object$source$design_type, "independent")
  testthat::expect_false(isTRUE(object$source$repeated_measures))
  testthat::expect_true(all(object$sample_data$time == "Endpoint"))
})

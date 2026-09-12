# =============================================================================
# File: test-engine-comparison.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test statistical-engine threshold comparison behavior.
# =============================================================================

testthat::test_that("engine comparison counts unique proteins at fixed cutoffs", {
  results <- data.frame(
    feature_id = c("P1", "P2", "P3", "P1", "P1", "P2", "P3"),
    contrast = rep("Treatment-Control", 7L),
    engine = c(rep("limma", 4L), rep("linear_model", 3L)),
    p_value = c(0.004, 0.03, 0.20, 0.004, 0.008, 0.06, NA_real_),
    adj_p_value = c(0.008, 0.06, 0.30, 0.008, 0.02, 0.09, NA_real_),
    stringsAsFactors = FALSE
  )

  comparison <- ProteoScopeR::ps_statistical_engine_comparison(results)
  limma <- comparison[comparison$engine == "limma", , drop = FALSE]
  linear <- comparison[comparison$engine == "linear_model", , drop = FALSE]

  testthat::expect_equal(limma$proteins_tested, 3L)
  testthat::expect_equal(limma$p_value_lt_0_05, 2L)
  testthat::expect_equal(limma$p_value_lt_0_01, 1L)
  testthat::expect_equal(limma$adjusted_p_value_lt_0_05, 1L)
  testthat::expect_equal(limma$adjusted_p_value_lt_0_01, 1L)
  testthat::expect_equal(linear$proteins_tested, 3L)
  testthat::expect_equal(linear$p_value_lt_0_05, 1L)
  testthat::expect_equal(linear$adjusted_p_value_lt_0_05, 1L)
})

testthat::test_that("engine comparison rejects incomplete result schemas", {
  testthat::expect_error(
    ProteoScopeR::ps_statistical_engine_comparison(
      data.frame(feature_id = "P1", stringsAsFactors = FALSE)
    ),
    "missing required column"
  )
})

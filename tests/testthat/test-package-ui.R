# =============================================================================
# File: test-package-ui.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Test application pages and module Help-tab coverage.
# =============================================================================

testthat::test_that("the application exposes all workflow pages and Help tabs", {
  html <- paste(as.character(ProteoScopeR::app_ui()), collapse = "")
  expected_pages <- c(
    "Import",
    "Experimental design",
    "QC and filtering",
    "Normalization",
    "Missing data",
    "Differential abundance",
    "AI workflow",
    "Reproducible export"
  )

  for (page in expected_pages) {
    testthat::expect_true(grepl(page, html, fixed = TRUE))
  }
  help_matches <- gregexpr("Help", html, fixed = TRUE)[[1L]]
  testthat::expect_gte(sum(help_matches > 0L), 8L)
})

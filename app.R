# =============================================================================
# File: app.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Launch ProteoScopeR from a source checkout or installed package.
# =============================================================================

# Apply the same upload limit when this project-root app.R is launched directly
# from RStudio's "Run App" button.
options(shiny.maxRequestSize = 4 * 1024^3)

if (file.exists("DESCRIPTION") && requireNamespace("pkgload", quietly = TRUE)) {
  pkgload::load_all(".", quiet = TRUE)
}

if (!requireNamespace("ProteoScopeR", quietly = TRUE)) {
  stop(
    "Install ProteoScopeR or install the optional pkgload package before running app.R.",
    call. = FALSE
  )
}

shiny::shinyApp(
  ui = ProteoScopeR::app_ui(),
  server = ProteoScopeR::app_server
)

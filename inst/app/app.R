# =============================================================================
# File: app.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Installed Shiny application entry point.
# =============================================================================

shiny::shinyApp(
  ui = ProteoScopeR::app_ui(),
  server = ProteoScopeR::app_server
)

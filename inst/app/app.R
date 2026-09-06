# =============================================================================
# File: app.R
# Project: ProteoScopeR
# Version: 0.2.3
# Date: 2026-09-05
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. All rights reserved.
# Purpose: Installed Shiny application entry point.
# =============================================================================

shiny::shinyApp(
  ui = ProteoScopeR::app_ui(),
  server = ProteoScopeR::app_server
)

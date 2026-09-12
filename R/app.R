# =============================================================================
# File: app.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Top-level Shiny application UI, server, and launcher.
# =============================================================================

app_about_ui <- function() {
  bslib::layout_columns(
    col_widths = c(7, 5),
    bslib::card(
      bslib::card_header("Scientific position"),
      shiny::p(
        "ProteoScopeR is a format-flexible and statistically transparent platform for quantitative proteomics.",
        "A companion package to xOmicsShiny for preprocessing and statistical analysis."
      ),
      shiny::p(shiny::strong(paste0("Version v", ps_proteoscope_version()))),
      shiny::p("Author and maintainer: Benbo Gao", " <gaobenbo@gmail.com>"),
      shiny::p(shiny::a("MIT License", href = "https://opensource.org/license/mit", target = "_blank")),
      shiny::p(
        "Canonical MinProb uses imputeLCMD::impute.MinProb. Record exact package versions with each analysis."
      ),
      shiny::tags$ul(
        shiny::tags$li("No automatic 'best normalization' claim from a single score."),
        shiny::tags$li("No causal MCAR/MAR/MNAR claim from observed summaries alone."),
        shiny::tags$li("No silent fallback when an optional statistical engine is unavailable."),
        shiny::tags$li("No proDA/MSstats/msqrob2 analysis on an imputed matrix in the app workflow.")
      )
    ),
    bslib::card(
      bslib::card_header("Core method ecosystems"),
      shiny::tags$ul(
        shiny::tags$li(shiny::a("MSstats", href = "https://bioconductor.org/packages/MSstats/", target = "_blank")),
        shiny::tags$li(shiny::a("QFeatures", href = "https://bioconductor.org/packages/QFeatures/", target = "_blank")),
        shiny::tags$li(shiny::a("MatrixQCvis", href = "https://bioconductor.org/packages/MatrixQCvis/", target = "_blank")),
        shiny::tags$li(shiny::a("proDA", href = "https://bioconductor.org/packages/proDA/", target = "_blank")),
        shiny::tags$li(shiny::a("msqrob2", href = "https://bioconductor.org/packages/msqrob2/", target = "_blank"))
      ),
      shiny::p("Cite the exact packages and versions used in each exported analysis.")
    )
  )
}

#' ProteoScopeR application user interface
#' @export
app_ui <- function() {
  css <- system.file("app/www/styles.css", package = "ProteoScopeR")
  if (!nzchar(css) && file.exists(file.path("inst", "app", "www", "styles.css"))) {
    css <- file.path("inst", "app", "www", "styles.css")
  }
  head_content <- if (nzchar(css) && file.exists(css)) shiny::includeCSS(css) else NULL
  theme <- bslib::bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#195C7A",
    secondary = "#67727A",
    success = "#2B7A78",
    warning = "#E0A52B",
    danger = "#B63A3A"
  )
  bslib::page_navbar(
    title = shiny::tags$span(class = "brand-title", "ProteoScopeR", shiny::tags$small(" quantitative proteomics")),
    theme = theme,
    fillable = TRUE,
    header = shiny::tags$head(head_content),
    bslib::nav_panel("1 Import & clean", mod_import_ui("import"), icon = shiny::icon("file-arrow-up")),
    bslib::nav_panel("2 Experimental design", mod_design_ui("design"), icon = shiny::icon("diagram-project")),
    bslib::nav_panel("3 QC and filtering", mod_qc_ui("qc"), icon = shiny::icon("filter")),
    bslib::nav_panel("4 Normalization", mod_normalization_ui("normalization"), icon = shiny::icon("sliders")),
    bslib::nav_panel("5 Missing data", mod_missing_ui("missing"), icon = shiny::icon("table-cells-large")),
    bslib::nav_panel("6 Differential abundance", mod_differential_ui("differential"), icon = shiny::icon("chart-line")),
    bslib::nav_panel("7 AI workflow", mod_ai_workflow_ui("ai_workflow"), icon = shiny::icon("wand-magic-sparkles")),
    bslib::nav_panel("8 Reproducible export", mod_export_ui("export"), icon = shiny::icon("box-archive")),
    bslib::nav_panel("About", app_about_ui(), icon = shiny::icon("circle-info"))
  )
}

#' ProteoScopeR application server
#' @export
app_server <- function(input, output, session) {
  rv <- shiny::reactiveValues(
    data = NULL,
    design = NULL,
    filtering = NULL,
    normalization = NULL,
    missing = NULL,
    differential = NULL,
    active_matrix = NULL,
    display_digits = 3L,
    analysis_events = list(),
    ai_workflow = list(state = "data_imported", decisions = NULL)
  )
  mod_import_server("import", rv)
  mod_design_server("design", rv)
  mod_qc_server("qc", rv)
  mod_normalization_server("normalization", rv)
  mod_missing_server("missing", rv)
  mod_differential_server("differential", rv)
  mod_ai_workflow_server("ai_workflow", rv)
  mod_export_server("export", rv)
  invisible(rv)
}

#' Launch ProteoScopeR
#' @param host Host passed to `shiny::runApp()`.
#' @param port Optional port.
#' @param launch.browser Open a browser.
#' @param ... Additional arguments passed to `shiny::runApp()`.
#' @export
run_app <- function(host = "127.0.0.1", port = NULL, launch.browser = interactive(), ...) {
  # Apply the same 4 GiB upload limit for ProteoScopeR::run_app().
  options(shiny.maxRequestSize = 4 * 1024^3)

  shiny::runApp(
    shiny::shinyApp(ui = app_ui(), server = app_server),
    host = host, port = port, launch.browser = launch.browser, ...
  )
}

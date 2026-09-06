# =============================================================================
# File: mod_missing.R
# Project: ProteoScopeR
# Version: 0.2.3
# Date: 2026-09-05
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. All rights reserved.
# Purpose: Shiny module for missing-data diagnosis and sensitivity analysis.
# =============================================================================

mod_missing_ui <- function(id) {
  ns <- shiny::NS(id)
  method_choices <- c(
    "No imputation" = "none",
    "Complete case" = "complete_case",
    "MinProb / left-censored" = "minprob",
    "KNN" = "knn",
    "Random forest (missForest)" = "missforest",
    "QRILC" = "qrilc",
    "No imputation + proDA" = "proda_no_imputation"
  )

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::selectInput(
        ns("selected_method"),
        "Strategy for downstream models",
        choices = method_choices,
        selected = "minprob"
      ),
      shiny::uiOutput(ns("group_control")),
      shiny::numericInput(
        ns("seed"),
        "Random seed",
        value = 1701L,
        min = 1,
        step = 1
      ),
      shiny::actionButton(
        ns("run_selected"),
        "Run selected strategy",
        class = "btn-primary",
        width = "100%"
      ),
      shiny::uiOutput(ns("run_status")),
      shiny::hr(),
      shiny::checkboxGroupInput(
        ns("methods"),
        "Methods shown in sensitivity analysis",
        choices = method_choices,
        selected = c(
          "none",
          "complete_case",
          "minprob",
          "knn",
          "proda_no_imputation"
        )
      ),
      shiny::actionButton(
        ns("run_sensitivity"),
        "Run sensitivity analysis",
        width = "100%"
      ),
      shiny::uiOutput(ns("recommendation_summary")),
      shiny::helpText(
        "Strategies are never run automatically. MinProb is preselected as the",
        "common starting strategy. Missingness-aware engines continue to receive",
        "the normalized matrix before imputation. Sensitivity methods run in",
        "parallel using the active differential-analysis future plan."
      )
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel(
          "Imputed data",
          DT::DTOutput(ns("imputed_data"))
        ),
        shiny::tabPanel(
          "Missingness heatmap",
          shiny::plotOutput(ns("heatmap"), height = 650)
        ),
        shiny::tabPanel(
          "Missingness vs intensity",
          shiny::plotOutput(ns("intensity_plot"), height = 600)
        ),
        shiny::tabPanel(
          "Group-specific missingness",
          shiny::plotOutput(ns("group_plot"), height = 600)
        ),
        shiny::tabPanel(
          "Mechanism diagnostics",
          shiny::h4(shiny::textOutput(ns("classification"))),
          DT::DTOutput(ns("mechanism_summary")),
          DT::DTOutput(ns("diagnostic_metrics")),
          DT::DTOutput(ns("diagnostic_evidence")),
          shiny::verbatimTextOutput(ns("diagnostic_limit"))
        ),
        shiny::tabPanel(
          "Sample & protein summaries",
          shiny::h4("Sample missingness"),
          DT::DTOutput(ns("sample_summary")),
          shiny::h4("Feature missingness"),
          DT::DTOutput(ns("feature_summary"))
        ),
        shiny::tabPanel(
          "Sensitivity report",
          DT::DTOutput(ns("sensitivity_metrics")),
          shiny::verbatimTextOutput(ns("errors"))
        ),
        shiny::tabPanel(
          "Effect agreement",
          shiny::plotOutput(ns("effect_agreement"), height = 600)
        ),
        shiny::tabPanel(
          "Differential sensitivity",
          shiny::plotOutput(ns("differential_plot"), height = 520)
        ),
        shiny::tabPanel(
          "Imputed-value distributions",
          shiny::plotOutput(ns("imputed_plot"), height = 620)
        ),
        shiny::tabPanel(
          "Method assumptions",
          DT::DTOutput(ns("assumptions"))
        ),
        shiny::tabPanel(
          "How to choose",
          shiny::uiOutput(ns("choice_help"))
        ),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("Missing data: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Select the biological group used for missingness summaries and review the heatmap, intensity relationship, and group-specific patterns."),
              shiny::tags$li("Inspect Mechanism diagnostics as evidence summaries; observed data cannot prove MCAR, MAR, or MNAR."),
              shiny::tags$li("Choose a downstream strategy and record the seed for stochastic imputation."),
              shiny::tags$li("Run sensitivity analysis across scientifically plausible methods and compare effects, discovery counts, and imputed-value distributions."),
              shiny::tags$li("Retain the normalized non-imputed matrix for proDA and other missingness-aware engines.")
            ),
            shiny::h4("Interpretation notes"),
            shiny::tags$ul(
              shiny::tags$li("Do not choose an imputation method because it produces more significant proteins."),
              shiny::tags$li("Report conclusions that change across plausible missing-data assumptions."),
              shiny::tags$li("Complete-case analysis may substantially reduce proteins or samples.")
            )
          )
        )
      )
    )
  )
}

mod_missing_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    display_table <- function(data, ...) {
      ps_datatable(
        data,
        digits = rv$display_digits %||% 3L,
        ...
      )
    }
    base_matrix <- shiny::reactive({
      shiny::req(rv$data)
      rv$normalization$selected_matrix %||%
        rv$filtering$filtered_matrix %||%
        analysis_assay(rv$data)
    })

    output$group_control <- shiny::renderUI({
      shiny::req(rv$data)
      choices <- setdiff(names(rv$data$sample_data), c("sample_id", "reference"))
      selected <- if ("group" %in% choices) {
        "group"
      } else if (length(choices) > 0L) {
        choices[1L]
      } else {
        character()
      }
      shiny::selectInput(
        session$ns("group_var"),
        "Group for missingness summaries",
        choices = choices,
        selected = selected
      )
    })

    current_diagnostics <- shiny::reactive({
      shiny::req(rv$data, input$group_var)
      diagnose_missingness(
        base_matrix(),
        rv$data$sample_data,
        input$group_var
      )
    })

    selection_signature <- function(method) {
      paste(
        method,
        as.integer(input$seed %||% 1701L),
        nrow(base_matrix()),
        ncol(base_matrix()),
        rv$normalization$selected_method %||% "none",
        sep = "|"
      )
    }

    apply_selected_method <- function(method) {
      shiny::req(rv$data, method)
      signature <- selection_signature(method)
      state <- rv$missing %||% list()
      if (identical(state$selection_signature, signature) &&
          !is.null(state$selected_matrix)) {
        return(invisible(state$selected_matrix))
      }

      matrix <- tryCatch(
        impute_proteomics(
          base_matrix(),
          method = method,
          seed = as.integer(input$seed %||% 1701L)
        ),
        error = function(e) e
      )
      if (inherits(matrix, "error")) {
        state$selection_error <- conditionMessage(matrix)
        rv$missing <- state
        shiny::showNotification(
          paste("Missing-data strategy could not be applied:", conditionMessage(matrix)),
          type = "error",
          duration = 8
        )
        return(invisible(NULL))
      }

      state$selected_method <- method
      state$selected_matrix <- matrix
      state$no_imputation_matrix <- base_matrix()
      state$group_var <- input$group_var %||% "group"
      state$seed <- as.integer(input$seed %||% 1701L)
      state$selection_signature <- signature
      state$selection_error <- NULL
      rv$missing <- state
      rv$active_matrix <- matrix
      rv$differential <- NULL
      rv$analysis_events <- list()
      invisible(matrix)
    }

    shiny::observeEvent(base_matrix(), {
      rv$missing <- NULL
      rv$active_matrix <- base_matrix()
      rv$differential <- NULL
      rv$analysis_events <- list()
    }, ignoreInit = FALSE)

    comparison_signature <- function(methods) {
      paste(
        paste(sort(methods), collapse = ","),
        as.integer(input$seed %||% 1701L),
        input$group_var %||% "",
        nrow(base_matrix()),
        ncol(base_matrix()),
        rv$normalization$selected_method %||% "none",
        sep = "|"
      )
    }

    shiny::observeEvent(
      list(input$methods, input$seed, input$group_var),
      {
        state <- rv$missing %||% list()
        methods <- unique(input$methods %||% character())
        if (!is.null(state$comparison) &&
            !identical(
              state$comparison_signature,
              comparison_signature(methods)
            )) {
          state$diagnostics <- NULL
          state$comparison <- NULL
          state$comparison_signature <- NULL
          state$recommendation <- NULL
          rv$missing <- state
        }
      },
      ignoreInit = TRUE
    )

    shiny::observeEvent(input$run_selected, {
      shiny::req(rv$data, input$selected_method)
      shiny::withProgress(
        message = "Applying selected missing-data strategy",
        value = 0,
        {
          shiny::incProgress(
            0.15,
            detail = paste("Running", gsub("_", " ", input$selected_method))
          )
          apply_selected_method(input$selected_method)
          shiny::incProgress(0.85, detail = "Updating downstream data")
        }
      )
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$run_sensitivity, {
      shiny::req(rv$data, input$group_var)
      methods <- unique(input$methods %||% character())
      if (length(methods) == 0L) {
        shiny::showNotification(
          "Select at least one method for the missing-data sensitivity analysis.",
          type = "warning",
          duration = 6
        )
        return()
      }
      signature <- comparison_signature(methods)
      state <- rv$missing %||% list()
      if (identical(state$comparison_signature, signature) &&
          !is.null(state$comparison) &&
          !is.null(state$diagnostics)) {
        shiny::showNotification(
          "The selected missing-data sensitivity analysis is already current.",
          type = "message",
          duration = 4
        )
        return()
      }

      result <- shiny::withProgress(
        message = "Running missing-data sensitivity analysis",
        value = 0,
        {
          diagnostics <- current_diagnostics()
          shiny::incProgress(0.2, detail = "Diagnosing missingness patterns")
          comparison <- compare_missing_methods(
            base_matrix(),
            rv$data$sample_data,
            methods = methods,
            group_var = input$group_var,
            seed = as.integer(input$seed %||% 1701L)
          )
          shiny::incProgress(0.8, detail = "Combining parallel method results")
          list(diagnostics = diagnostics, comparison = comparison)
        }
      )

      state <- rv$missing %||% list()
      state$diagnostics <- result$diagnostics
      state$comparison <- result$comparison
      state$comparison_signature <- signature
      state$recommendation <- ps_recommend_missing_method(
        result$diagnostics,
        result$comparison
      )
      rv$missing <- state
    }, ignoreInit = TRUE)

    selected_matrix <- shiny::reactive({
      shiny::req(rv$missing$selected_matrix)
      rv$missing$selected_matrix
    })

    diagnostics_for_output <- shiny::reactive({
      shiny::req(rv$missing$diagnostics)
      rv$missing$diagnostics
    })

    output$run_status <- shiny::renderUI({
      shiny::req(rv$data)
      state <- rv$missing %||% list()
      requested <- input$selected_method %||% "minprob"
      current <- state$selected_method %||% NULL
      current_signature <- selection_signature(requested)
      is_current <- !is.null(current) &&
        identical(current, requested) &&
        identical(state$selection_signature, current_signature) &&
        !is.null(state$selected_matrix)

      if (isTRUE(is_current)) {
        return(shiny::div(
          class = "text-success",
          style = "margin-top: 8px;",
          shiny::icon("check-circle"),
          paste("Applied:", gsub("_", " ", current))
        ))
      }

      message <- if (is.null(current)) {
        "Not run yet. Select a strategy and click Run."
      } else {
        paste0(
          "Pending: ", gsub("_", " ", requested),
          ". Downstream analysis still uses the last applied strategy: ",
          gsub("_", " ", current), "."
        )
      }
      shiny::div(
        class = "text-warning",
        style = "margin-top: 8px;",
        shiny::icon("clock"),
        message
      )
    })

    output$imputed_data <- DT::renderDT({
      shiny::validate(
        shiny::need(
          !is.null(rv$missing$selected_matrix),
          "No missing-data strategy has run. Select a strategy and click 'Run selected strategy'."
        )
      )
      matrix <- selected_matrix()
      table <- cbind(
        feature_id = rownames(matrix),
        as.data.frame(matrix, check.names = FALSE)
      )
      display_table(
        utils::head(table, 100L),
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$recommendation_summary <- shiny::renderUI({
      recommendation <- rv$missing$recommendation %||%
        ps_recommend_missing_method(NULL)
      shiny::wellPanel(
        shiny::strong("Recommended starting strategy"),
        shiny::div(
          style = "font-size: 1.1em; margin-top: 4px;",
          gsub("_", " ", recommendation$method)
        ),
        shiny::p(recommendation$rationale)
      )
    })

    output$heatmap <- shiny::renderPlot({
      ps_plot_missing_heatmap(base_matrix())
    })

    output$intensity_plot <- shiny::renderPlot({
      ps_plot_missing_vs_intensity(base_matrix())
    })

    output$group_plot <- shiny::renderPlot({
      shiny::req(input$group_var)
      ps_plot_group_missingness(
        base_matrix(),
        rv$data$sample_data,
        input$group_var
      )
    })

    output$classification <- shiny::renderText({
      diagnostics <- diagnostics_for_output()
      paste("Evidence summary:", diagnostics$classification)
    })

    output$diagnostic_metrics <- DT::renderDT({
      diagnostics <- diagnostics_for_output()
      display_table(
        diagnostics$metrics,
        rownames = FALSE,
        options = list(dom = "t")
      )
    })

    output$mechanism_summary <- DT::renderDT({
      diagnostics <- diagnostics_for_output()
      display_table(
        diagnostics$mechanism_summary,
        rownames = FALSE,
        options = list(scrollX = TRUE, dom = "t")
      )
    })

    output$diagnostic_evidence <- DT::renderDT({
      diagnostics <- diagnostics_for_output()
      display_table(
        diagnostics$evidence,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 10)
      )
    })

    output$diagnostic_limit <- shiny::renderText({
      diagnostics_for_output()$limitation
    })

    output$sample_summary <- DT::renderDT({
      diagnostics <- diagnostics_for_output()
      display_table(
        diagnostics$sample_summary,
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$feature_summary <- DT::renderDT({
      diagnostics <- diagnostics_for_output()
      display_table(
        diagnostics$feature_summary,
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 20)
      )
    })

    output$sensitivity_metrics <- DT::renderDT({
      shiny::req(rv$missing$comparison)
      display_table(
        rv$missing$comparison$metrics,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$errors <- shiny::renderText({
      if (is.null(rv$missing$comparison)) {
        return(
          paste(
            "No sensitivity analysis has run.",
            "Select the methods to compare and click 'Run sensitivity analysis'."
          )
        )
      }
      errors <- rv$missing$comparison$errors
      selection_error <- rv$missing$selection_error
      text <- rv$missing$comparison$guidance
      if (length(errors) > 0L) {
        text <- paste(
          text,
          "\n\nUnavailable methods:\n",
          paste(names(errors), unlist(errors), sep = ": ", collapse = "\n")
        )
      }
      if (!is.null(selection_error)) {
        text <- paste(text, "\n\nSelected-strategy error:\n", selection_error)
      }
      text
    })

    output$effect_agreement <- shiny::renderPlot({
      shiny::req(rv$missing$comparison)
      effects <- rv$missing$comparison$effects
      shiny::validate(
        shiny::need(
          length(effects) >= 2L,
          "At least two methods must complete."
        )
      )
      features <- Reduce(intersect, lapply(effects, names))
      matrix <- do.call(
        cbind,
        lapply(effects, function(x) x[features])
      )
      colnames(matrix) <- names(effects)
      correlation <- suppressWarnings(
        stats::cor(matrix, use = "pairwise.complete.obs")
      )
      ps_plot_matrix_heatmap(
        correlation,
        "Log2 fold-change agreement",
        limits = c(-1, 1)
      )
    })

    output$differential_plot <- shiny::renderPlot({
      shiny::req(rv$missing$comparison)
      data <- rv$missing$comparison$metrics
      data <- data[data$status == "ok", , drop = FALSE]
      ggplot2::ggplot(
        data,
        ggplot2::aes(x = method, y = differential_proteins, fill = method)
      ) +
        ggplot2::geom_col(show.legend = FALSE) +
        ggplot2::labs(
          x = NULL,
          y = "Quick-screen differential proteins"
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
        )
    })

    output$imputed_plot <- shiny::renderPlot({
      shiny::req(rv$missing$comparison)
      methods <- names(rv$missing$comparison$matrices)
      rows <- lapply(methods, function(method) {
        result <- rv$missing$comparison$matrices[[method]]
        original <- base_matrix()[rownames(result), , drop = FALSE]
        data.frame(
          value = as.numeric(result),
          status = ifelse(
            as.vector(is.finite(original)),
            "Observed",
            "Filled / previously missing"
          ),
          method = method,
          stringsAsFactors = FALSE
        )
      })
      data <- ps_bind_rows(rows)
      data <- data[is.finite(data$value), , drop = FALSE]
      if (nrow(data) > 100000L) {
        indices <- unique(round(seq(1, nrow(data), length.out = 100000L)))
        data <- data[indices, , drop = FALSE]
      }
      ggplot2::ggplot(
        data,
        ggplot2::aes(x = value, color = status, fill = status)
      ) +
        ggplot2::geom_density(alpha = 0.2) +
        ggplot2::facet_wrap(~method, scales = "free_y") +
        ggplot2::labs(
          x = "Log2 intensity",
          y = "Density",
          color = NULL,
          fill = NULL
        ) +
        ggplot2::theme_minimal(base_size = 11)
    })

    output$assumptions <- DT::renderDT({
      display_table(
        ps_missing_assumptions(),
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 10)
      )
    })

    output$choice_help <- shiny::renderUI({
      recommendation <- rv$missing$recommendation %||%
        ps_recommend_missing_method(NULL)
      shiny::tagList(
        shiny::h3("How to choose a missing-data strategy"),
        shiny::h4("Most important result"),
        shiny::p(
          "The Missingness vs intensity plot is the first diagnostic because it",
          "shows whether missing values concentrate among low-abundance proteins.",
          "Read it together with group-specific missingness; neither plot proves",
          "MCAR, MAR, or MNAR by itself."
        ),
        shiny::h4("Read the evidence in this order"),
        shiny::tags$ol(
          shiny::tags$li(
            shiny::strong("Missingness vs intensity: "),
            "a strong increase in missingness at low intensity supports a",
            "left-censored method such as MinProb or QRILC."
          ),
          shiny::tags$li(
            shiny::strong("Group-specific missingness: "),
            "large differences may represent biology. Aggressive imputation can",
            "turn biological absence into artificial low values."
          ),
          shiny::tags$li(
            shiny::strong("Mechanism diagnostics: "),
            "use the evidence summary as a description of observed patterns, not",
            "as proof of the missingness mechanism."
          ),
          shiny::tags$li(
            shiny::strong("Sensitivity report and effect agreement: "),
            "prefer conclusions that remain stable across plausible methods.",
            "A method producing more significant proteins is not automatically better."
          ),
          shiny::tags$li(
            shiny::strong("Imputed-value distributions: "),
            "filled values should match the method's stated assumption and should",
            "not overwhelm the observed distribution."
          )
        ),
        shiny::h4("Current recommendation"),
        shiny::p(shiny::strong(gsub("_", " ", recommendation$method))),
        shiny::p(recommendation$rationale),
        shiny::p(recommendation$primary_evidence),
        shiny::p(recommendation$engine_note),
        shiny::h4("Practical defaults"),
        shiny::tags$ul(
          shiny::tags$li(
            "Low-abundance left-censoring: start with MinProb and compare with",
            "no imputation or QRILC."
          ),
          shiny::tags$li(
            "MAR-like missingness with informative neighbours: KNN can be used",
            "as a sensitivity method."
          ),
          shiny::tags$li(
            "Group-specific or extensive missingness: prioritize proDA/MSstats or",
            "another missingness-aware model using non-imputed normalized data."
          ),
          shiny::tags$li(
            "Complete case is usually a sensitivity analysis because it can discard",
            "many proteins and enrich for high-abundance features."
          )
        )
      )
    })
  })
}

# =============================================================================
# File: mod_normalization.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for normalization selection and comparison.
# =============================================================================

mod_normalization_ui <- function(id) {
  ns <- shiny::NS(id)
  method_choices <- c(
    "None" = "none",
    "Median" = "median",
    "Global scaling" = "global_scaling",
    "Quantile" = "quantile",
    "Variance stabilizing (vsn)" = "vsn",
    "Cyclic loess" = "cyclic_loess",
    "Internal reference scaling (TMT)" = "internal_reference_scaling",
    "Reference-channel ratios" = "reference_channel",
    "Batch-aware adjustment" = "batch_aware"
  )

  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::selectInput(
        ns("selected_method"),
        "Normalization to apply",
        choices = method_choices,
        selected = "median"
      ),
      shiny::uiOutput(ns("metadata_controls")),
      shiny::actionButton(
        ns("run_selected"),
        "Run selected normalization",
        class = "btn-primary",
        width = "100%"
      ),
      shiny::uiOutput(ns("run_status")),
      shiny::hr(),
      shiny::checkboxGroupInput(
        ns("methods"),
        "Methods shown in comparison",
        choices = method_choices,
        selected = c("none", "median", "global_scaling", "quantile")
      ),
      shiny::actionButton(
        ns("run_comparison"),
        "Run normalization comparison",
        width = "100%"
      ),
      shiny::uiOutput(ns("recommendation_summary")),
      shiny::helpText(
        "Methods are never run automatically. Median is preselected as the",
        "common starting method; click a Run button to perform the requested work."
      )
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel(
          "Normalized data",
          DT::DTOutput(ns("normalized_data"))
        ),
        shiny::tabPanel(
          "Comparison report",
          DT::DTOutput(ns("metrics")),
          shiny::verbatimTextOutput(ns("errors"))
        ),
        shiny::tabPanel(
          "Method comparison",
          shiny::p("Run normalization comparison to show every successful candidate on the same axes."),
          shiny::selectInput(ns("comparison_type"), "Figure", c(
            "Sample distributions" = "distribution", "Within-group variability" = "variability")),
          ps_comparison_download_ui(ns),
          shiny::plotOutput(ns("method_comparison"), height = 720)
        ),
        shiny::tabPanel(
          "Distribution changes",
          shiny::plotOutput(ns("distribution"), height = 650)
        ),
        shiny::tabPanel(
          "Within-group CV",
          shiny::plotOutput(ns("cv_plot"), height = 550)
        ),
        shiny::tabPanel(
          "PCA and batch",
          shiny::plotOutput(ns("pca_plot"), height = 650)
        ),
        shiny::tabPanel(
          "Mean-variance",
          shiny::plotOutput(ns("mean_variance"), height = 600)
        ),
        shiny::tabPanel(
          "Correlation",
          shiny::plotOutput(ns("correlation_plot"), height = 520)
        ),
        shiny::tabPanel(
          "Differential sensitivity",
          shiny::plotOutput(ns("differential_count"), height = 520)
        ),
        shiny::tabPanel(
          "Method assumptions",
          DT::DTOutput(ns("method_notes"))
        ),
        shiny::tabPanel(
          "How to choose",
          shiny::uiOutput(ns("choice_help"))
        ),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("Normalization: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Choose the biological group and, when relevant, batch, plex, or reference channels."),
              shiny::tags$li("Run one selected method to set the downstream matrix."),
              shiny::tags$li("Run a comparison to inspect distribution alignment, within-group CV, PCA/batch structure, mean-variance behavior, correlation, and differential sensitivity."),
              shiny::tags$li("Review assumptions and choose a method that reduces technical variation while preserving credible biological differences.")
            ),
            shiny::h4("Interpretation notes"),
            shiny::tags$ul(
              shiny::tags$li("No single score identifies a universally best normalization method."),
              shiny::tags$li("Reference-channel and batch-aware methods require correct metadata."),
              shiny::tags$li("Changing filtering or normalization invalidates downstream missing-data and differential results.")
            )
          )
        )
      )
    )
  )
}

mod_normalization_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    display_table <- function(data, ...) {
      ps_datatable(
        data,
        digits = rv$display_digits %||% 3L,
        ...
      )
    }
    imported_matrix <- shiny::reactive({
      shiny::req(rv$data)
      rv$filtering$filtered_matrix %||% analysis_assay(rv$data)
    })

    output$metadata_controls <- shiny::renderUI({
      shiny::req(rv$data)
      metadata <- rv$data$sample_data
      choices <- setdiff(names(metadata), c("sample_id", "reference"))
      group_selected <- if ("group" %in% choices) {
        "group"
      } else if (length(choices) > 0L) {
        choices[1L]
      } else {
        character()
      }
      batch_choices <- c("None" = "", stats::setNames(choices, choices))
      batch_selected <- if ("batch" %in% choices &&
                            length(unique(metadata$batch)) > 1L) {
        "batch"
      } else {
        ""
      }
      references <- metadata$sample_id[
        if ("reference" %in% names(metadata)) ps_truthy(metadata$reference) else FALSE
      ]

      shiny::tagList(
        shiny::selectInput(
          session$ns("group_var"),
          "Biological group",
          choices = choices,
          selected = group_selected
        ),
        shiny::selectInput(
          session$ns("batch_var"),
          "Batch / plex",
          choices = batch_choices,
          selected = batch_selected
        ),
        shiny::selectizeInput(
          session$ns("reference_samples"),
          "Reference / bridge channels",
          choices = metadata$sample_id,
          selected = references,
          multiple = TRUE,
          options = list(plugins = list("remove_button"))
        )
      )
    })

    selection_signature <- function(method) {
      paste(
        method,
        input$group_var %||% "",
        input$batch_var %||% "",
        paste(sort(input$reference_samples %||% character()), collapse = ","),
        nrow(imported_matrix()),
        ncol(imported_matrix()),
        sep = "|"
      )
    }

    apply_selected_method <- function(method) {
      shiny::req(rv$data, method)
      signature <- selection_signature(method)
      state <- rv$normalization %||% list()
      if (identical(state$selection_signature, signature) &&
          !is.null(state$selected_matrix)) {
        return(invisible(state$selected_matrix))
      }

      matrix <- tryCatch(
        normalize_proteomics(
          imported_matrix(),
          method = method,
          sample_data = rv$data$sample_data,
          group_var = input$group_var %||% "group",
          batch_var = input$batch_var %||% "",
          reference_samples = input$reference_samples
        ),
        error = function(e) e
      )
      if (inherits(matrix, "error")) {
        state$selection_error <- conditionMessage(matrix)
        rv$normalization <- state
        shiny::showNotification(
          paste("Normalization could not be applied:", conditionMessage(matrix)),
          type = "error",
          duration = 8
        )
        return(invisible(NULL))
      }

      state$selected_method <- method
      state$selected_matrix <- matrix
      state$group_var <- input$group_var %||% "group"
      state$batch_var <- input$batch_var %||% ""
      state$reference_samples <- input$reference_samples %||% character()
      state$selection_signature <- signature
      state$selection_error <- NULL
      rv$normalization <- state
      rv$active_matrix <- matrix
      rv$missing <- NULL
      rv$differential <- NULL
      rv$analysis_events <- list()
      invisible(matrix)
    }

    shiny::observeEvent(rv$data$assay, {
      rv$normalization <- NULL
      rv$active_matrix <- imported_matrix()
      rv$missing <- NULL
      rv$differential <- NULL
      rv$analysis_events <- list()
    }, ignoreInit = FALSE)

    comparison_signature <- function(methods) {
      paste(
        paste(sort(methods), collapse = ","),
        input$group_var %||% "",
        input$batch_var %||% "",
        paste(sort(input$reference_samples %||% character()), collapse = ","),
        nrow(imported_matrix()),
        ncol(imported_matrix()),
        sep = "|"
      )
    }

    shiny::observeEvent(
      list(
        input$methods,
        input$group_var,
        input$batch_var,
        input$reference_samples
      ),
      {
        state <- rv$normalization %||% list()
        methods <- unique(input$methods %||% character())
        if (!is.null(state$comparison) &&
            !identical(
              state$comparison_signature,
              comparison_signature(methods)
            )) {
          state$comparison <- NULL
          state$comparison_signature <- NULL
          state$recommendation <- NULL
          rv$normalization <- state
        }
      },
      ignoreInit = TRUE
    )

    shiny::observeEvent(input$run_selected, {
      shiny::req(rv$data, input$selected_method)
      shiny::withProgress(
        message = "Applying selected normalization",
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

    shiny::observeEvent(input$run_comparison, {
      shiny::req(rv$data)
      methods <- unique(input$methods %||% character())
      if (length(methods) == 0L) {
        shiny::showNotification(
          "Select at least one method for the normalization comparison.",
          type = "warning",
          duration = 6
        )
        return()
      }
      signature <- comparison_signature(methods)
      state <- rv$normalization %||% list()
      if (identical(state$comparison_signature, signature) &&
          !is.null(state$comparison)) {
        shiny::showNotification(
          "The selected normalization comparison is already current.",
          type = "message",
          duration = 4
        )
        return()
      }

      result <- shiny::withProgress(
        message = "Running normalization comparison",
        value = 0,
        {
          shiny::incProgress(0.15, detail = "Fitting requested methods")
          value <- compare_normalizations(
            imported_matrix(),
            rv$data$sample_data,
            methods = methods,
            group_var = input$group_var %||% "group",
            batch_var = input$batch_var %||% "",
            reference_samples = input$reference_samples
          )
          shiny::incProgress(0.85, detail = "Calculating diagnostic metrics")
          value
        }
      )

      state <- rv$normalization %||% list()
      state$comparison <- result
      state$comparison_signature <- signature
      state$recommendation <- ps_recommend_normalization(result)
      rv$normalization <- state
    }, ignoreInit = TRUE)

    selected_matrix <- shiny::reactive({
      shiny::req(rv$normalization$selected_matrix)
      rv$normalization$selected_matrix
    })

    output$run_status <- shiny::renderUI({
      shiny::req(rv$data)
      state <- rv$normalization %||% list()
      requested <- input$selected_method %||% "median"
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
        "Not run yet. Select a method and click Run."
      } else {
        paste0(
          "Pending: ", gsub("_", " ", requested),
          ". Downstream analysis still uses the last applied method: ",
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

    output$normalized_data <- DT::renderDT({
      shiny::validate(
        shiny::need(
          !is.null(rv$normalization$selected_matrix),
          "No normalization has run. Select a method and click 'Run selected normalization'."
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
      recommendation <- rv$normalization$recommendation %||%
        ps_recommend_normalization(NULL)
      shiny::wellPanel(
        shiny::strong("Recommended starting method"),
        shiny::div(
          style = "font-size: 1.1em; margin-top: 4px;",
          gsub("_", " ", recommendation$method)
        ),
        shiny::p(recommendation$rationale)
      )
    })

    output$metrics <- DT::renderDT({
      shiny::req(rv$normalization$comparison)
      display_table(
        rv$normalization$comparison$metrics,
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$errors <- shiny::renderText({
      if (is.null(rv$normalization$comparison)) {
        return(
          paste(
            "No normalization comparison has run.",
            "Select the methods to compare and click 'Run normalization comparison'."
          )
        )
      }
      errors <- rv$normalization$comparison$errors
      selection_error <- rv$normalization$selection_error
      text <- rv$normalization$comparison$guidance
      if (length(errors) > 0L) {
        text <- paste(
          text,
          "\n\nUnavailable methods:\n",
          paste(names(errors), unlist(errors), sep = ": ", collapse = "\n")
        )
      }
      if (!is.null(selection_error)) {
        text <- paste(text, "\n\nSelected-method error:\n", selection_error)
      }
      text
    })

    normalization_comparison_plot <- shiny::reactive({
      shiny::req(rv$normalization$comparison, rv$data)
      shiny::validate(shiny::need(length(rv$normalization$comparison$matrices) > 0L,
        "No normalization methods completed. Inspect Comparison report."))
      plot_normalization_comparison(rv$normalization$comparison, rv$data$sample_data,
        type = input$comparison_type %||% "distribution")
    })
    output$method_comparison <- shiny::renderPlot({ normalization_comparison_plot() })
    output$download_comparison <- ps_comparison_download(input,
      normalization_comparison_plot, "ProteoScopeR_normalization_comparison")

    output$distribution <- shiny::renderPlot({
      shiny::req(rv$normalization$comparison)
      before <- ps_qc_long_sample(imported_matrix(), max_points = 40000L)
      before$stage <- "Before"
      after <- ps_qc_long_sample(selected_matrix(), max_points = 40000L)
      after$stage <- paste("After:", rv$normalization$selected_method %||% "median")
      data <- rbind(before, after)
      data$sample_id <- factor(data$sample_id, levels = colnames(imported_matrix()))
      ggplot2::ggplot(
        data,
        ggplot2::aes(x = sample_id, y = intensity, fill = sample_id)
      ) +
        ggplot2::geom_boxplot(outlier.shape = NA, show.legend = FALSE) +
        ggplot2::facet_wrap(~stage, ncol = 1) +
        ggplot2::labs(x = NULL, y = "Log2 intensity") +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        )
    })

    output$cv_plot <- shiny::renderPlot({
      shiny::req(rv$normalization$comparison)
      group_var <- rv$normalization$group_var %||% "group"
      metrics <- rv$normalization$comparison$metrics
      data <- metrics[
        metrics$status == "ok",
        c("method", "median_within_group_cv"),
        drop = FALSE
      ]
      ggplot2::ggplot(
        data,
        ggplot2::aes(x = method, y = median_within_group_cv, fill = method)
      ) +
        ggplot2::geom_col(show.legend = FALSE) +
        ggplot2::labs(
          x = NULL,
          y = paste("Median within-", group_var, " CV (raw scale)")
        ) +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
        )
    })

    pca_frame <- function(matrix, stage) {
      pca <- ps_pca(matrix)
      data.frame(
        sample_id = rownames(pca$x),
        PC1 = pca$x[, 1L],
        PC2 = pca$x[, 2L],
        stage = stage,
        stringsAsFactors = FALSE
      )
    }

    output$pca_plot <- shiny::renderPlot({
      shiny::req(rv$normalization$comparison)
      data <- rbind(
        pca_frame(imported_matrix(), "Before"),
        pca_frame(
          selected_matrix(),
          paste("After:", rv$normalization$selected_method %||% "median")
        )
      )
      metadata <- rv$data$sample_data[
        match(data$sample_id, rv$data$sample_data$sample_id),
        ,
        drop = FALSE
      ]
      group_var <- rv$normalization$group_var %||% "group"
      batch_var <- rv$normalization$batch_var %||% ""
      data$group <- if (group_var %in% names(metadata)) {
        as.character(metadata[[group_var]])
      } else {
        "All samples"
      }
      data$batch <- if (nzchar(batch_var) && batch_var %in% names(metadata)) {
        as.character(metadata[[batch_var]])
      } else {
        "No batch"
      }
      ggplot2::ggplot(
        data,
        ggplot2::aes(x = PC1, y = PC2, color = group, shape = batch)
      ) +
        ggplot2::geom_point(size = 3) +
        ggplot2::geom_text(
          ggplot2::aes(label = sample_id),
          vjust = -0.7,
          size = 3,
          show.legend = FALSE
        ) +
        ggplot2::facet_wrap(~stage, scales = "free") +
        ggplot2::theme_minimal(base_size = 11)
    })

    mean_variance_frame <- function(matrix, stage) {
      data.frame(
        mean = apply(matrix, 1L, ps_safe_mean),
        variance = apply(
          matrix,
          1L,
          function(x) {
            if (sum(is.finite(x)) < 2L) {
              NA_real_
            } else {
              stats::var(x, na.rm = TRUE)
            }
          }
        ),
        stage = stage,
        stringsAsFactors = FALSE
      )
    }

    output$mean_variance <- shiny::renderPlot({
      shiny::req(rv$normalization$comparison)
      data <- rbind(
        mean_variance_frame(imported_matrix(), "Before"),
        mean_variance_frame(
          selected_matrix(),
          paste("After:", rv$normalization$selected_method %||% "median")
        )
      )
      ggplot2::ggplot(data, ggplot2::aes(x = mean, y = sqrt(variance))) +
        ggplot2::geom_point(alpha = 0.35, size = 1, na.rm = TRUE) +
        ggplot2::geom_smooth(
          method = "loess",
          se = FALSE,
          color = "#A23B72",
          na.rm = TRUE
        ) +
        ggplot2::facet_wrap(~stage) +
        ggplot2::labs(x = "Mean log2 intensity", y = "Standard deviation") +
        ggplot2::theme_minimal(base_size = 11)
    })

    output$correlation_plot <- shiny::renderPlot({
      shiny::req(rv$normalization$comparison)
      data <- rv$normalization$comparison$metrics
      data <- data[data$status == "ok", , drop = FALSE]
      finite <- is.finite(data$median_sample_correlation)
      shiny::validate(
        shiny::need(
          any(finite),
          "No finite sample-correlation metric is available."
        )
      )
      lower <- min(0.5, min(data$median_sample_correlation[finite]))
      ggplot2::ggplot(
        data,
        ggplot2::aes(
          x = method,
          y = median_sample_correlation,
          fill = method
        )
      ) +
        ggplot2::geom_col(show.legend = FALSE) +
        ggplot2::coord_cartesian(ylim = c(lower, 1)) +
        ggplot2::labs(x = NULL, y = "Median pairwise sample correlation") +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)
        )
    })

    output$differential_count <- shiny::renderPlot({
      shiny::req(rv$normalization$comparison)
      data <- rv$normalization$comparison$metrics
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

    output$method_notes <- DT::renderDT({
      notes <- data.frame(
        method = c(
          "none",
          "median",
          "global_scaling",
          "quantile",
          "vsn",
          "cyclic_loess",
          "internal_reference_scaling",
          "reference_channel",
          "batch_aware"
        ),
        assumption = c(
          "No global technical shift requires correction.",
          "Most proteins do not change in one direction and sample medians should align.",
          "Total protein signal should be comparable across samples.",
          "The full observed abundance distributions should be identical.",
          "A fitted mean-variance transformation is appropriate for the measurement process.",
          "Most features provide a stable reference for pairwise loess curves.",
          "Bridge/reference channels are comparable across TMT plexes.",
          "Within-plex reference ratios are the scientific target.",
          "Batch is separable from biology; group structure must be retained."
        ),
        caution = c(
          "Technical scale differences remain.",
          "Can remove true global biological shifts.",
          "Sensitive to a few highly abundant proteins.",
          "Can distort intensity-dependent missingness and real distribution shifts.",
          "Requires optional vsn/Biobase packages and adequate observations.",
          "Computationally heavier and requires limma.",
          "Requires at least one valid reference per plex.",
          "Produces ratios rather than absolute log2 abundance.",
          "Use for visualization/sensitivity; model batch for formal inference."
        ),
        stringsAsFactors = FALSE
      )
      display_table(
        notes,
        rownames = FALSE,
        options = list(scrollX = TRUE, pageLength = 12)
      )
    })

    output$choice_help <- shiny::renderUI({
      recommendation <- rv$normalization$recommendation %||%
        ps_recommend_normalization(NULL)
      shiny::tagList(
        shiny::h3("How to choose a normalization method"),
        shiny::h4("Most important result"),
        shiny::p(
          "Start with the Comparison report, especially median within-group CV.",
          "A useful normalization should reduce technical variation among biological",
          "replicates without erasing the biological structure expected from the design."
        ),
        shiny::h4("Read the evidence in this order"),
        shiny::tags$ol(
          shiny::tags$li(
            shiny::strong("Distribution changes: "),
            "sample medians and spreads should become comparable. Large forced",
            "changes are suspicious when global biological shifts are plausible."
          ),
          shiny::tags$li(
            shiny::strong("Within-group CV: "),
            "lower is generally better for replicate precision, but do not use it alone."
          ),
          shiny::tags$li(
            shiny::strong("PCA and batch: "),
            "replicates should become more coherent while known biological groups remain.",
            "Never remove batch when batch is confounded with group."
          ),
          shiny::tags$li(
            shiny::strong("Mean-variance and correlation: "),
            "prefer weaker mean-variance dependence and stable or improved replicate",
            "correlation."
          ),
          shiny::tags$li(
            shiny::strong("Differential sensitivity: "),
            "large changes in hit counts indicate method dependence; more hits do not",
            "mean a better normalization."
          )
        ),
        shiny::h4("Current recommendation"),
        shiny::p(shiny::strong(gsub("_", " ", recommendation$method))),
        shiny::p(recommendation$rationale),
        shiny::p(recommendation$primary_evidence),
        shiny::h4("Practical defaults"),
        shiny::tags$ul(
          shiny::tags$li(
            "Label-free log2 data: Median is usually the safest starting point."
          ),
          shiny::tags$li(
            "TMT with bridge channels: use internal-reference scaling only when each",
            "plex has a valid comparable bridge/reference."
          ),
          shiny::tags$li(
            "Quantile normalization: use only when identical full distributions are",
            "scientifically plausible."
          ),
          shiny::tags$li(
            "Batch-aware adjustment: use for visualization or sensitivity; include",
            "batch in the statistical model for formal inference."
          )
        )
      )
    })
  })
}

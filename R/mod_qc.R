# =============================================================================
# File: mod_qc.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for quality control, filtering, and diagnostics.
# =============================================================================

mod_qc_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::h4("QC view"),
      shiny::radioButtons(
        ns("qc_view"),
        label = NULL,
        choices = c(
          "Before filtering" = "before",
          "After filtering" = "after"
        ),
        selected = "before"
      ),
      shiny::hr(),
      shiny::h4("Protein detection filtering"),
      shiny::radioButtons(
        ns("filter_rule"),
        "Keep a protein when it is detected:",
        choices = c(
          "In a percentage of all samples" = "overall",
          "In a percentage of samples in at least one biological group" = "any_group"
        ),
        selected = "overall"
      ),
      shiny::uiOutput(ns("filter_group_control")),
      shiny::uiOutput(ns("filter_threshold_control")),
      shiny::fluidRow(
        shiny::column(
          7,
          shiny::actionButton(
            ns("apply_filter"),
            "Apply filtering",
            icon = shiny::icon("filter"),
            class = "btn-primary"
          )
        ),
        shiny::column(
          5,
          shiny::actionButton(
            ns("remove_filter"),
            "Remove",
            icon = shiny::icon("rotate-left")
          )
        )
      ),
      shiny::br(),
      shiny::uiOutput(ns("filter_status")),
      shiny::helpText(
        "Detection is calculated from the original observed-value assay before",
        "normalization or imputation. Applying a filter resets downstream results."
      ),
      shiny::hr(),
      shiny::uiOutput(ns("aesthetic_controls")),
      shiny::uiOutput(ns("ma_controls")),
      shiny::helpText(
        "Outlier scores combine missingness, median intensity, sample correlation,",
        "and robust PCA distance. They are flags for review, not automatic exclusions."
      )
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel(
          "Filtering summary",
          shiny::uiOutput(ns("filter_summary_boxes")),
          DT::DTOutput(ns("filter_summary_table")),
          shiny::h5("Feature detection decisions"),
          DT::DTOutput(ns("filter_feature_table"))
        ),
        shiny::tabPanel(
          "Overview",
          shiny::uiOutput(ns("overview_boxes")),
          DT::DTOutput(ns("overview_table"))
        ),
        shiny::tabPanel(
          "Sample QC",
          shiny::tabsetPanel(
            shiny::tabPanel("Metrics", DT::DTOutput(ns("sample_metrics"))),
            shiny::tabPanel(
              "Identifications",
              shiny::plotOutput(ns("identified_plot"), height = 500)
            ),
            shiny::tabPanel(
              "Missingness",
              shiny::plotOutput(ns("sample_missing_plot"), height = 500)
            ),
            shiny::tabPanel(
              "Outliers",
              shiny::plotOutput(ns("outlier_plot"), height = 500)
            ),
            shiny::tabPanel(
              "Replicate consistency",
              shiny::plotOutput(ns("replicate_consistency_plot"), height = 500)
            )
          )
        ),
        shiny::tabPanel(
          "Distributions",
          shiny::plotOutput(ns("distribution_plot"), height = 650)
        ),
        shiny::tabPanel(
          "Missingness heatmap",
          shiny::plotOutput(ns("missing_heatmap"), height = 650)
        ),
        shiny::tabPanel(
          "Similarity",
          shiny::tabsetPanel(
            shiny::tabPanel(
              "Correlation",
              shiny::plotOutput(ns("correlation_plot"), height = 650)
            ),
            shiny::tabPanel(
              "Sample distance",
              shiny::plotOutput(ns("distance_plot"), height = 650)
            ),
            shiny::tabPanel(
              "Hierarchical clustering",
              shiny::plotOutput(ns("hclust_plot"), height = 600)
            )
          )
        ),
        shiny::tabPanel(
          "Dimension reduction",
          shiny::tabsetPanel(
            shiny::tabPanel(
              "PCA",
              shiny::plotOutput(ns("pca_plot"), height = 600)
            ),
            shiny::tabPanel(
              "UMAP",
              shiny::plotOutput(ns("umap_plot"), height = 600)
            ),
            shiny::tabPanel(
              "Batch view",
              shiny::plotOutput(ns("batch_plot"), height = 600)
            )
          )
        ),
        shiny::tabPanel(
          "Protein QC",
          shiny::tabsetPanel(
            shiny::tabPanel(
              "Feature metrics",
              DT::DTOutput(ns("feature_metrics"))
            ),
            shiny::tabPanel(
              "Mean-variance",
              shiny::plotOutput(ns("mean_variance_plot"), height = 600)
            ),
            shiny::tabPanel(
              "Detection frequency",
              shiny::plotOutput(ns("detection_plot"), height = 550)
            ),
            shiny::tabPanel(
              "Coefficient of variation",
              shiny::plotOutput(ns("cv_plot"), height = 550)
            )
          )
        ),
        shiny::tabPanel(
          "MA plot",
          shiny::plotOutput(ns("ma_plot"), height = 600)
        ),
        shiny::tabPanel(
          "Proteomics-specific",
          shiny::tabsetPanel(
            shiny::tabPanel(
              "Peptide-to-protein consistency",
              shiny::plotOutput(ns("peptide_plot"), height = 600),
              DT::DTOutput(ns("peptide_table"))
            ),
            shiny::tabPanel(
              "TMT channel balance",
              shiny::plotOutput(ns("tmt_plot"), height = 550)
            )
          )
        ),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("QC and filtering: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Start with Before filtering and review overview, sample metrics, distributions, missingness, similarity, and dimension reduction."),
              shiny::tags$li("Choose whether detection is required across all samples or within at least one biological group."),
              shiny::tags$li("Set the detection threshold, inspect the feature decisions, and apply filtering only after scientific review."),
              shiny::tags$li("Switch to After filtering and confirm that the retained assay improves data quality without removing the expected biology."),
              shiny::tags$li("Inspect peptide-to-protein consistency or TMT balance when those data are available.")
            ),
            shiny::h4("Important checks"),
            shiny::tags$ul(
              shiny::tags$li("Detection is evaluated on observed imported values before normalization or imputation."),
              shiny::tags$li("Outlier scores are review flags and never delete samples automatically."),
              shiny::tags$li("Applying or removing a filter resets downstream normalization, missing-data, and differential results.")
            )
          )
        )
      )
    )
  )
}

mod_qc_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    display_table <- function(data, ...) {
      ps_datatable(
        data,
        digits = rv$display_digits %||% 3L,
        ...
      )
    }
    before_matrix <- shiny::reactive({
      shiny::req(rv$data)
      analysis_assay(rv$data)
    })

    matrix_value <- shiny::reactive({
      if (identical(input$qc_view %||% "before", "after")) {
        shiny::validate(shiny::need(
          !is.null(rv$filtering$filtered_matrix),
          "Apply protein detection filtering to view after-filtering QC."
        ))
        return(rv$filtering$filtered_matrix)
      }
      before_matrix()
    })

    feature_data_value <- shiny::reactive({
      shiny::req(rv$data)
      feature_data <- rv$data$feature_data
      feature_data[
        match(rownames(matrix_value()), feature_data$feature_id),
        ,
        drop = FALSE
      ]
    })

    sample_data <- shiny::reactive({
      shiny::req(rv$data)
      data <- rv$data$sample_data
      matrix <- matrix_value()
      data[match(colnames(matrix), data$sample_id), , drop = FALSE]
    })

    output$filter_group_control <- shiny::renderUI({
      shiny::req(rv$data)
      if (!identical(input$filter_rule %||% "overall", "any_group")) {
        return(NULL)
      }
      metadata <- rv$data$sample_data
      choices <- setdiff(names(metadata), c("sample_id", "reference"))
      default_group <- rv$design$group_var %||%
        if ("group" %in% choices) "group" else choices[1L]
      shiny::selectInput(
        session$ns("filter_group_var"),
        "Biological group column",
        choices = choices,
        selected = default_group
      )
    })

    output$filter_threshold_control <- shiny::renderUI({
      if (identical(input$filter_rule %||% "overall", "any_group")) {
        shiny::numericInput(
          session$ns("group_detection_percent"),
          "Minimum detection within at least one group (%)",
          value = 70,
          min = 0,
          max = 100,
          step = 5
        )
      } else {
        shiny::numericInput(
          session$ns("overall_detection_percent"),
          "Minimum detection across all samples (%)",
          value = 20,
          min = 0,
          max = 100,
          step = 5
        )
      }
    })

    shiny::observeEvent(input$apply_filter, {
      shiny::req(rv$data, input$filter_rule)
      result <- tryCatch(
        ps_filter_by_detection(
          before_matrix(),
          rv$data$sample_data,
          rule = input$filter_rule,
          overall_min = (input$overall_detection_percent %||% 20) / 100,
          group_min = (input$group_detection_percent %||% 70) / 100,
          group_var = input$filter_group_var %||% "group"
        ),
        error = function(e) e
      )
      if (inherits(result, "error")) {
        shiny::showNotification(
          paste("Protein filtering could not be applied:", conditionMessage(result)),
          type = "error",
          duration = 10
        )
        return()
      }
      if (nrow(result$matrix) == 0L) {
        shiny::showNotification(
          "The selected rule removes every feature. Lower the detection threshold.",
          type = "error",
          duration = 10
        )
        return()
      }

      rv$filtering <- list(
        filtered_matrix = result$matrix,
        keep = result$keep,
        feature_metrics = result$feature_metrics,
        group_detection_rates = result$group_detection_rates,
        summary = result$summary,
        rule = result$rule,
        overall_min = result$overall_min,
        group_min = result$group_min,
        group_var = result$group_var
      )
      rv$active_matrix <- result$matrix
      rv$normalization <- NULL
      rv$missing <- NULL
      rv$differential <- NULL
      rv$analysis_events <- list()
      shiny::updateRadioButtons(session, "qc_view", selected = "after")
      shiny::showNotification(
        paste0(
          "Filtering retained ", format(nrow(result$matrix), big.mark = ","),
          " of ", format(nrow(before_matrix()), big.mark = ","), " features."
        ),
        type = "message",
        duration = 7
      )
    })

    shiny::observeEvent(input$remove_filter, {
      shiny::req(rv$data)
      rv$filtering <- NULL
      rv$active_matrix <- before_matrix()
      rv$normalization <- NULL
      rv$missing <- NULL
      rv$differential <- NULL
      rv$analysis_events <- list()
      shiny::updateRadioButtons(session, "qc_view", selected = "before")
      shiny::showNotification(
        "Protein filtering was removed and downstream results were reset.",
        type = "message",
        duration = 6
      )
    })

    output$filter_status <- shiny::renderUI({
      if (is.null(rv$filtering$summary)) {
        return(shiny::tags$div(
          class = "alert alert-secondary py-2",
          "No protein filter has been applied."
        ))
      }
      summary <- rv$filtering$summary
      label <- if (identical(summary$rule, "overall")) {
        paste(
          ps_format_decimal(
            summary$threshold_percent,
            digits = rv$display_digits %||% 3L,
            suffix = "%"
          ),
          "across all samples"
        )
      } else {
        paste(
          ps_format_decimal(
            summary$threshold_percent,
            digits = rv$display_digits %||% 3L,
            suffix = "%"
          ),
          "within at least one",
          summary$group_variable,
          "group"
        )
      }
      shiny::tags$div(
        class = "alert alert-success py-2",
        shiny::strong("Applied: "),
        label,
        shiny::br(),
        paste(
          format(summary$features_retained, big.mark = ","),
          "of",
          format(summary$features_before, big.mark = ","),
          "features retained."
        )
      )
    })

    output$filter_summary_boxes <- shiny::renderUI({
      shiny::validate(shiny::need(
        !is.null(rv$filtering$summary),
        "Apply a protein detection filter to see its retention summary."
      ))
      summary <- rv$filtering$summary
      bslib::layout_column_wrap(
        width = 1 / 4,
        bslib::value_box(
          "Before filtering",
          format(summary$features_before, big.mark = ","),
          showcase = shiny::icon("database"),
          theme = "primary"
        ),
        bslib::value_box(
          "After filtering",
          format(summary$features_retained, big.mark = ","),
          showcase = shiny::icon("filter"),
          theme = "success"
        ),
        bslib::value_box(
          "Removed",
          format(summary$features_removed, big.mark = ","),
          showcase = shiny::icon("trash-can"),
          theme = "warning"
        ),
        bslib::value_box(
          "Retained",
          ps_format_decimal(
            summary$retained_percent,
            digits = rv$display_digits %||% 3L,
            suffix = "%"
          ),
          showcase = shiny::icon("percent"),
          theme = "secondary"
        )
      )
    })

    output$filter_summary_table <- DT::renderDT({
      shiny::req(rv$filtering$summary)
      table <- rv$filtering$summary
      table$rule <- ifelse(
        table$rule == "overall",
        "Detected across all samples",
        "Detected within at least one biological group"
      )
      names(table) <- gsub("_", " ", names(table), fixed = TRUE)
      display_table(table, rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
    })

    output$filter_feature_table <- DT::renderDT({
      shiny::req(rv$filtering$feature_metrics)
      table <- rv$filtering$feature_metrics
      rates <- rv$filtering$group_detection_rates
      if (!is.null(rates) && ncol(rates) > 0L) {
        rates <- 100 * rates
        colnames(rates) <- paste0("detection_percent_", colnames(rates))
        table <- cbind(table, as.data.frame(rates, check.names = FALSE))
      }
      table$overall_detection_rate <- 100 * table$overall_detection_rate
      table$maximum_group_detection_rate <-
        100 * table$maximum_group_detection_rate
      names(table)[names(table) == "overall_detection_rate"] <-
        "overall_detection_percent"
      names(table)[names(table) == "maximum_group_detection_rate"] <-
        "maximum_group_detection_percent"
      display_table(
        table,
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$aesthetic_controls <- shiny::renderUI({
      shiny::req(rv$data)
      choices <- setdiff(names(rv$data$sample_data), c("sample_id", "reference"))
      shiny::tagList(
        shiny::selectInput(
          session$ns("color_var"),
          "Color samples by",
          choices = choices,
          selected = if ("group" %in% choices) "group" else choices[1L]
        ),
        shiny::selectInput(
          session$ns("shape_var"),
          "Shape samples by",
          choices = choices,
          selected = if ("batch" %in% choices) "batch" else choices[1L]
        )
      )
    })

    output$ma_controls <- shiny::renderUI({
      matrix <- matrix_value()
      shiny::tagList(
        shiny::selectInput(
          session$ns("ma_a"),
          "MA reference sample",
          choices = colnames(matrix),
          selected = colnames(matrix)[1L]
        ),
        shiny::selectInput(
          session$ns("ma_b"),
          "MA comparison sample",
          choices = colnames(matrix),
          selected = colnames(matrix)[min(2L, ncol(matrix))]
        )
      )
    })

    group_variable <- shiny::reactive({
      data <- sample_data()
      rv$design$group_var %||%
        if ("group" %in% names(data)) "group" else names(data)[2L]
    })

    sample_metrics <- shiny::reactive({
      compute_sample_qc(
        matrix_value(),
        sample_data(),
        feature_data_value(),
        group_var = group_variable()
      )
    })

    feature_metrics <- shiny::reactive({
      compute_feature_qc(
        matrix_value(),
        sample_data(),
        feature_data_value(),
        group_var = group_variable()
      )
    })

    peptide_consistency <- shiny::reactive({
      consistency <- ps_peptide_protein_consistency(rv$data)
      if (identical(input$qc_view %||% "before", "after") &&
          nrow(consistency) > 0L && "protein_id" %in% names(consistency)) {
        consistency <- consistency[
          consistency$protein_id %in% rownames(matrix_value()),
          ,
          drop = FALSE
        ]
      }
      consistency
    })

    output$overview_boxes <- shiny::renderUI({
      matrix <- matrix_value()
      metrics <- sample_metrics()
      bslib::layout_column_wrap(
        width = 1 / 4,
        bslib::value_box(
          "Proteins / features",
          format(nrow(matrix), big.mark = ","),
          showcase = shiny::icon("database"),
          theme = "primary"
        ),
        bslib::value_box(
          "Samples",
          ncol(matrix),
          showcase = shiny::icon("vials"),
          theme = "success"
        ),
        bslib::value_box(
          "Overall missing",
          ps_format_decimal(
            100 * mean(!is.finite(matrix)),
            digits = rv$display_digits %||% 3L,
            suffix = "%"
          ),
          showcase = shiny::icon("circle-half-stroke"),
          theme = "warning"
        ),
        bslib::value_box(
          "Outlier flags",
          sum(metrics$outlier_flag),
          showcase = shiny::icon("triangle-exclamation"),
          theme = "danger"
        )
      )
    })

    output$overview_table <- DT::renderDT({
      matrix <- matrix_value()
      metrics <- sample_metrics()
      peptide_matrix <- rv$data$peptide_data$assay %||% NULL
      peptide_features <- if (is.null(peptide_matrix)) NA_integer_ else nrow(peptide_matrix)
      median_identified_peptides <- if (is.null(peptide_matrix)) {
        NA_real_
      } else {
        stats::median(colSums(is.finite(peptide_matrix)))
      }
      table <- data.frame(
        metric = c(
          "Feature level",
          "QC view",
          "Protein / selected-level features",
          "Linked peptide features",
          "Samples",
          "Finite measurements",
          "Overall missing percent",
          "Median proteins / selected features identified per sample",
          "Median linked peptides identified per sample",
          "Median sample correlation",
          "Outlier flags",
          "Contaminant signal (median percent)"
        ),
        value = c(
          rv$data$level,
          if (identical(input$qc_view, "after")) "After filtering" else "Before filtering",
          nrow(matrix),
          peptide_features,
          ncol(matrix),
          sum(is.finite(matrix)),
          ps_format_decimal(
            100 * mean(!is.finite(matrix)),
            digits = rv$display_digits %||% 3L
          ),
          ps_format_decimal(
            stats::median(metrics$identified_features),
            digits = rv$display_digits %||% 3L
          ),
          ps_format_decimal(
            median_identified_peptides,
            digits = rv$display_digits %||% 3L
          ),
          ps_format_decimal(
            stats::median(metrics$median_correlation, na.rm = TRUE),
            digits = rv$display_digits %||% 3L
          ),
          sum(metrics$outlier_flag),
          ps_format_decimal(
            stats::median(metrics$contaminant_percent, na.rm = TRUE),
            digits = rv$display_digits %||% 3L
          )
        ),
        stringsAsFactors = FALSE
      )
      display_table(table, rownames = FALSE, options = list(dom = "t"))
    })

    output$sample_metrics <- DT::renderDT({
      display_table(
        sample_metrics(),
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    output$feature_metrics <- DT::renderDT({
      display_table(
        feature_metrics(),
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    metric_bar <- function(column, y_label, threshold = NULL) {
      data <- sample_metrics()
      data$value <- data[[column]]
      data$group_display <- if ("group" %in% names(data)) {
        as.character(data$group)
      } else {
        "All"
      }
      plot <- ggplot2::ggplot(
        data,
        ggplot2::aes(x = sample_id, y = value, fill = group_display)
      ) +
        ggplot2::geom_col() +
        ggplot2::labs(x = NULL, y = y_label, fill = "Group") +
        ggplot2::theme_minimal(base_size = 12) +
        ggplot2::theme(
          axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
        )
      if (!is.null(threshold)) {
        plot <- plot + ggplot2::geom_hline(
          yintercept = threshold,
          linetype = 2,
          color = "#A23B72"
        )
      }
      plot
    }

    output$identified_plot <- shiny::renderPlot(
      metric_bar("identified_features", "Identified features")
    )
    output$sample_missing_plot <- shiny::renderPlot(
      metric_bar(
        "missing_percent",
        "Missing measurements (%)",
        threshold = 50
      )
    )
    output$outlier_plot <- shiny::renderPlot(
      metric_bar(
        "outlier_score",
        "Composite robust outlier score",
        threshold = 2.5
      )
    )
    output$replicate_consistency_plot <- shiny::renderPlot(
      metric_bar(
        "replicate_consistency",
        "Median within-group sample correlation",
        threshold = 0.8
      )
    )
    output$distribution_plot <- shiny::renderPlot(
      ps_plot_distributions(matrix_value(), sample_data(), group_variable())
    )
    output$missing_heatmap <- shiny::renderPlot(
      ps_plot_missing_heatmap(matrix_value())
    )
    output$correlation_plot <- shiny::renderPlot(
      ps_plot_correlation(matrix_value())
    )
    output$distance_plot <- shiny::renderPlot(
      ps_plot_distance(matrix_value())
    )
    output$pca_plot <- shiny::renderPlot(
      ps_plot_pca(
        matrix_value(),
        sample_data(),
        input$color_var %||% "group",
        input$shape_var %||% "batch"
      )
    )
    output$batch_plot <- shiny::renderPlot(
      ps_plot_pca(matrix_value(), sample_data(), "batch", "group")
    )
    output$umap_plot <- shiny::renderPlot({
      shiny::validate(shiny::need(
        requireNamespace("uwot", quietly = TRUE),
        "Install the optional uwot package to calculate UMAP."
      ))
      ps_plot_umap(
        matrix_value(),
        sample_data(),
        input$color_var %||% "group"
      )
    })
    output$hclust_plot <- shiny::renderPlot({
      distance <- ps_pairwise_sample_distance(matrix_value())
      if (anyNA(distance)) {
        replacement <- max(distance, na.rm = TRUE)
        if (!is.finite(replacement)) replacement <- 0
        distance[is.na(distance)] <- replacement
      }
      clustering <- stats::hclust(
        stats::as.dist(distance),
        method = "average"
      )
      graphics::plot(
        clustering,
        main = "Hierarchical clustering of samples",
        xlab = "",
        sub = ""
      )
    })
    output$mean_variance_plot <- shiny::renderPlot(
      ps_plot_mean_variance(feature_metrics())
    )
    output$detection_plot <- shiny::renderPlot({
      data <- feature_metrics()
      digits <- rv$display_digits %||% 3L
      ggplot2::ggplot(data, ggplot2::aes(x = detection_frequency)) +
        ggplot2::geom_histogram(
          binwidth = 0.05,
          boundary = 0,
          fill = "#226E9C",
          color = "white"
        ) +
        ggplot2::scale_x_continuous(
          labels = function(x) ps_format_decimal(
            100 * x,
            digits = digits,
            suffix = "%"
          )
        ) +
        ggplot2::labs(x = "Detection frequency", y = "Features") +
        ggplot2::theme_minimal(base_size = 12)
    })
    output$cv_plot <- shiny::renderPlot({
      data <- feature_metrics()
      finite_cv <- data$median_within_group_cv[
        is.finite(data$median_within_group_cv)
      ]
      upper <- if (length(finite_cv) == 0L) {
        1
      } else {
        as.numeric(stats::quantile(finite_cv, 0.98, na.rm = TRUE))
      }
      ggplot2::ggplot(data, ggplot2::aes(x = median_within_group_cv)) +
        ggplot2::geom_histogram(
          bins = 50,
          fill = "#A23B72",
          color = "white",
          na.rm = TRUE
        ) +
        ggplot2::coord_cartesian(xlim = c(0, upper)) +
        ggplot2::labs(
          x = "Median within-group CV (raw scale)",
          y = "Features"
        ) +
        ggplot2::theme_minimal(base_size = 12)
    })
    output$ma_plot <- shiny::renderPlot({
      shiny::req(input$ma_a, input$ma_b)
      ps_plot_ma_samples(matrix_value(), input$ma_a, input$ma_b)
    })
    output$peptide_plot <- shiny::renderPlot({
      consistency <- peptide_consistency()
      shiny::validate(shiny::need(
        nrow(consistency) > 0L,
        "No linked peptide-level assay is available for this QC view."
      ))
      ps_plot_peptide_consistency(consistency)
    })
    output$peptide_table <- DT::renderDT({
      consistency <- peptide_consistency()
      display_table(
        consistency,
        rownames = FALSE,
        filter = "top",
        options = list(pageLength = 15)
      )
    })
    output$tmt_plot <- shiny::renderPlot(
      ps_plot_tmt_balance(matrix_value(), sample_data())
    )
  })
}

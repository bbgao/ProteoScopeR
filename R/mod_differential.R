# =============================================================================
# File: mod_differential.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for parallel differential analysis and result review.
# =============================================================================

mod_differential_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::checkboxGroupInput(
        ns("engines"), "Statistical engines",
        choices = c(
          "limma" = "limma", "proDA (no imputation)" = "proDA",
          "MSstats" = "MSstats", "msqrob2" = "msqrob2",
          "Standard linear model" = "linear_model",
          "Mixed-effects model" = "mixed_effects",
          "Paired t-tests" = "paired_test",
          "ANOVA / interaction tests" = "ANOVA_interaction"
        ),
        selected = c("limma")
      ),
      shiny::helpText("Contrasts are defined and validated in Experimental Design."),
      shiny::numericInput(ns("fdr"), "FDR threshold", 0.05, min = 0.001, max = 0.5, step = 0.01),
      shiny::numericInput(ns("fold_change"), "Absolute log2FC threshold", 0.5, min = 0, step = 0.1),
      shiny::numericInput(ns("confidence"), "Confidence level", 0.95, min = 0.8, max = 0.999, step = 0.01),
      shiny::numericInput(
        ns("workers"), "Parallel workers (0 = automatic)",
        value = 0L, min = 0L, max = 8L, step = 1L
      ),
      shiny::actionButton(ns("run"), "Run differential analysis", class = "btn-primary"),
      shiny::hr(),
      shiny::uiOutput(ns("result_selectors")),
      shiny::downloadButton(ns("download_results"), "Download all results"),
      shiny::helpText(
        "proDA, MSstats, and msqrob2 automatically receive the normalized, non-imputed matrix.",
        "Other engines receive the selected downstream matrix."
      )
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel("Engine availability", DT::DTOutput(ns("availability")), shiny::verbatimTextOutput(ns("design_status"))),
        shiny::tabPanel(
          "Results table",
          shiny::tabsetPanel(
            shiny::tabPanel("All results", DT::DTOutput(ns("results_table"))),
            shiny::tabPanel(
              "Statistical-engine comparison",
              shiny::p(
                "Counts are shown separately for every contrast and engine.",
                "Each protein is counted once at raw p-value and adjusted p-value cutoffs of 0.05 and 0.01."
              ),
              DT::DTOutput(ns("engine_comparison_table"))
            )
          )
        ),
        shiny::tabPanel("Method comparison",
          shiny::p("Uses the display contrast and current FDR/log2FC thresholds. Select at least two successful engines to compare methods."),
          shiny::textOutput(ns("comparison_input_note")),
          shiny::uiOutput(ns("comparison_engines_ui")),
          shiny::selectInput(ns("comparison_scope"), "Proteins shown",
            c("Testable by every selected engine" = "common_tested",
              "All testable proteins per engine" = "all_tested")),
          shiny::selectInput(ns("comparison_type"), "Figure",
            c("Side-by-side volcano plots" = "volcano", "Fold-change agreement" = "agreement",
              "Exact significant-set intersections" = "overlap")),
          shiny::tabsetPanel(
            shiny::tabPanel("Figure", ps_comparison_download_ui(ns),
              shiny::plotOutput(ns("method_comparison"), height = 720)),
            shiny::tabPanel("Counts", DT::DTOutput(ns("comparison_counts")),
              shiny::downloadButton(ns("download_comparison_counts"), "Download counts CSV")),
            shiny::tabPanel("Pairwise agreement", DT::DTOutput(ns("comparison_agreement"))),
            shiny::tabPanel("Engine inputs", DT::DTOutput(ns("comparison_inputs")),
              shiny::p("Equal matrix checksums indicate identical values and identifiers. Different inputs make this a workflow comparison; check preprocessing before interpreting engine differences."))
          )
        ),
        shiny::tabPanel("Volcano", shiny::plotOutput(ns("volcano"), height = 620)),
        shiny::tabPanel("MA", shiny::plotOutput(ns("ma"), height = 600)),
        shiny::tabPanel("Fold change and CI", shiny::plotOutput(ns("confidence_plot"), height = 720)),
        shiny::tabPanel("P-value histogram", shiny::plotOutput(ns("pvalue_plot"), height = 520)),
        shiny::tabPanel(
          "Per-protein diagnostics",
          shiny::h4("Observed abundance"),
          shiny::plotOutput(ns("protein_plot"), height = 480),
          shiny::h4("Model residuals and influence"),
          shiny::plotOutput(ns("protein_residual_plot"), height = 480)
        ),
        shiny::tabPanel("Contrast comparison", shiny::plotOutput(ns("contrast_heatmap"), height = 720)),
        shiny::tabPanel(
          "Multi-engine consensus",
          shiny::tabsetPanel(
            shiny::tabPanel("Consensus table", DT::DTOutput(ns("consensus_table"))),
            shiny::tabPanel("Method agreement", DT::DTOutput(ns("agreement_table")), shiny::plotOutput(ns("agreement_plot"), height = 600)),
            shiny::tabPanel("UpSet-style membership", shiny::plotOutput(ns("membership_plot"), height = 620))
          )
        ),
        shiny::tabPanel("Run messages", shiny::verbatimTextOutput(ns("errors"))),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("Differential abundance: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Build an estimable design and at least one contrast in Experimental Design."),
              shiny::tags$li("Select engines appropriate for the design. Missingness-aware engines use the normalized non-imputed matrix."),
              shiny::tags$li("Choose automatic parallelism or set a worker limit; use one worker for sequential troubleshooting."),
              shiny::tags$li("Run the analysis, then select an engine, contrast, and protein for plots and diagnostics."),
              shiny::tags$li("Use Results table > Statistical-engine comparison to compare threshold counts without treating the engine with the most discoveries as automatically best."),
              shiny::tags$li("Review Run messages, confidence intervals, p-value shapes, and multi-engine agreement before exporting conclusions.")
            ),
            shiny::h4("Interpretation notes"),
            shiny::tags$ul(
              shiny::tags$li("Raw p-values do not control the false-discovery rate; adjusted p-values should usually drive discovery claims."),
              shiny::tags$li("Counts are reported per contrast because pooling contrasts would count the same protein multiple times."),
              shiny::tags$li("A model error is reported explicitly; ProteoScopeR does not silently substitute another engine.")
            )
          )
        )
      )
    )
  )
}

mod_differential_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    display_table <- function(data, ...) {
      ps_datatable(
        data,
        digits = rv$display_digits %||% 3L,
        ...
      )
    }
    current_matrix <- shiny::reactive({
      shiny::req(rv$data)
      rv$active_matrix %||%
        rv$normalization$selected_matrix %||%
        rv$filtering$filtered_matrix %||%
        analysis_assay(rv$data)
    })
    no_imputation_matrix <- shiny::reactive({
      shiny::req(rv$data)
      rv$missing$no_imputation_matrix %||%
        rv$normalization$selected_matrix %||%
        rv$filtering$filtered_matrix %||%
        analysis_assay(rv$data)
    })

    output$availability <- DT::renderDT({
      packages <- c(
        limma = "limma", proDA = "proDA", MSstats = "MSstats", msqrob2 = "msqrob2",
        linear_model = NA, mixed_effects = "lmerTest + emmeans",
        paired_test = NA, ANOVA_interaction = NA
      )
      available <- vapply(names(packages), function(engine) {
        package <- packages[[engine]]
        if (is.na(package)) return(TRUE)
        required <- strsplit(package, " [+] ")[[1L]]
        all(vapply(required, requireNamespace, logical(1), quietly = TRUE))
      }, logical(1))
      notes <- c(
        "Empirical-Bayes linear models; supports complex design matrices.",
        "Probabilistic dropout model; uses non-imputed input.",
        "Proteomics mixed-model workflow; uses non-imputed input.",
        "Robust proteomics models on SummarizedExperiment; uses non-imputed input.",
        "Dependency-free per-protein linear model.",
        "Random-intercept/mixed models with emmeans group contrasts.",
        "Two-group, subject-matched paired tests.",
        "Omnibus fixed-effect and interaction tests."
      )
      table <- data.frame(
        engine = names(packages), package = ifelse(is.na(packages), "base R", packages),
        available = available, notes = notes, stringsAsFactors = FALSE
      )
      display_table(table, rownames = FALSE, options = list(scrollX = TRUE, dom = "t"))
    })

    output$design_status <- shiny::renderText({
      if (is.null(rv$design)) {
        return("Build and diagnose an experimental design before running differential analysis.")
      }
      paste0(
        "Fixed formula: ", rv$design$fixed_formula_text, "\n",
        "Mixed formula: ", rv$design$mixed_formula_text, "\n",
        "Contrasts: ", paste(rv$design$contrast_strings %||% colnames(rv$design$contrasts), collapse = ", "), "\n",
        "Design diagnostics: ", if (rv$design$diagnostics$ok) "PASS" else "ERRORS PRESENT", "\n",
        "Current downstream matrix: ", nrow(current_matrix()), " features x ", ncol(current_matrix()), " samples\n",
        "Selected missing-data strategy: ", rv$missing$selected_method %||% "none"
      )
    })

    shiny::observeEvent(input$run, {
      shiny::req(rv$data, rv$design, input$engines)
      if (is.null(rv$design$contrasts) || ncol(rv$design$contrasts) == 0L) {
        shiny::showNotification(
          "Build at least one contrast in Experimental Design before running differential analysis.",
          type = "error", duration = 10
        )
        return()
      }
      if (!isTRUE(rv$design$diagnostics$ok)) {
        shiny::showNotification(
          "Resolve design errors before statistical modeling. Warnings may remain after scientific review.",
          type = "error", duration = 10
        )
        return()
      }
      contrast_strings <- rv$design$contrast_strings %||% colnames(rv$design$contrasts)
      result <- tryCatch(
        shiny::withProgress(message = "Running differential-abundance engines", value = 0, {
          shiny::incProgress(0.1, detail = "Validating contrasts")
          value <- run_differential(
            matrix = current_matrix(),
            design = rv$design,
            contrasts = rv$design$contrasts,
            engines = input$engines,
            fdr = input$fdr,
            fold_change = input$fold_change,
            confidence = input$confidence,
            engine_matrices = list(
              proDA = no_imputation_matrix(),
              MSstats = no_imputation_matrix(),
              msqrob2 = no_imputation_matrix()
            ),
            workers = if (as.integer(input$workers %||% 0L) > 0L) {
              as.integer(input$workers)
            } else {
              NULL
            }
          )
          shiny::incProgress(0.9, detail = "Combining engine results")
          value
        }),
        error = function(e) e
      )
      if (inherits(result, "error")) {
        shiny::showNotification(conditionMessage(result), type = "error", duration = 12)
        return()
      }
      rv$differential <- list(
        result = result,
        engines = input$engines,
        contrast_strings = contrast_strings,
        matrix = current_matrix(),
        no_imputation_matrix = no_imputation_matrix()
      )
      rv$analysis_events <- c(
        rv$analysis_events %||% list(),
        list(ps_event("differential_analysis_completed", list(
          engines = input$engines,
          contrasts = contrast_strings,
          successful_engines = names(result$by_engine),
          errors = result$errors,
          parallel = result$parallel
        )))
      )
      shiny::showNotification(
        paste0(
          length(result$by_engine), " engine(s) completed; ",
          length(result$errors), " reported errors. Execution: ",
          result$parallel$strategy, " (", result$parallel$workers, " worker(s))."
        ),
        type = if (length(result$by_engine) > 0L) "message" else "error", duration = 10
      )
    })

    output$result_selectors <- shiny::renderUI({
      if (is.null(rv$differential$result) || nrow(rv$differential$result$results) == 0L) {
        return(shiny::helpText("Run at least one engine first."))
      }
      results <- rv$differential$result$results
      selected_engine <- shiny::isolate(input$selected_engine)
      if (is.null(selected_engine) || selected_engine %notin% unique(results$engine)) selected_engine <- unique(results$engine)[1L]
      engine_results <- results[results$engine == selected_engine, , drop = FALSE]
      selected_contrast <- shiny::isolate(input$selected_contrast)
      if (is.null(selected_contrast) || selected_contrast %notin% unique(engine_results$contrast)) {
        selected_contrast <- unique(engine_results$contrast)[1L]
      }
      shiny::tagList(
        shiny::selectInput(
          session$ns("selected_engine"), "Display engine",
          choices = unique(results$engine), selected = selected_engine
        ),
        shiny::selectInput(
          session$ns("selected_contrast"), "Display contrast",
          choices = unique(engine_results$contrast), selected = selected_contrast
        ),
        shiny::selectizeInput(
          session$ns("selected_feature"), "Protein diagnostic",
          choices = NULL, selected = NULL,
          options = list(
            placeholder = "Type to search proteins",
            maxOptions = 1000
          )
        )
      )
    })

    shiny::observeEvent(rv$differential$result, {
      results <- rv$differential$result$results
      feature_choices <- unique(as.character(results$feature_id))
      feature_choices <- feature_choices[
        !is.na(feature_choices) & nzchar(feature_choices)
      ]
      if (length(feature_choices) == 0L) return()
      selected_feature <- shiny::isolate(input$selected_feature)
      if (is.null(selected_feature) || selected_feature %notin% feature_choices) {
        selected_feature <- feature_choices[1L]
      }
      shiny::updateSelectizeInput(
        session,
        "selected_feature",
        choices = feature_choices,
        selected = selected_feature,
        server = TRUE
      )
    }, ignoreNULL = TRUE, priority = -1)

    shiny::observeEvent(input$selected_engine, {
      if (is.null(rv$differential$result)) return()
      choices <- unique(rv$differential$result$results$contrast[
        rv$differential$result$results$engine == input$selected_engine
      ])
      shiny::updateSelectInput(session, "selected_contrast", choices = choices, selected = choices[1L])
    }, ignoreInit = TRUE)

    selected_results <- shiny::reactive({
      shiny::req(rv$differential$result, input$selected_engine, input$selected_contrast)
      results <- rv$differential$result$results
      results[
        results$engine == input$selected_engine & results$contrast == input$selected_contrast,
        , drop = FALSE
      ]
    })

    output$results_table <- DT::renderDT({
      shiny::req(rv$differential$result)
      display_table(
        rv$differential$result$results,
        rownames = FALSE, filter = "top",
        options = list(scrollX = TRUE, pageLength = 20)
      )
    })
    output$engine_comparison_table <- DT::renderDT({
      shiny::req(rv$differential$result)
      comparison <- rv$differential$result$engine_comparison
      if (is.null(comparison)) {
        comparison <- ps_statistical_engine_comparison(
          rv$differential$result$results
        )
      }
      display <- comparison
      friendly_names <- c(
        contrast = "Contrast",
        engine = "Statistical engine",
        proteins_tested = "Proteins tested",
        proteins_with_p_value = "Proteins with raw p-value",
        p_value_lt_0_05 = "Raw p < 0.05",
        p_value_lt_0_01 = "Raw p < 0.01",
        proteins_with_adjusted_p_value = "Proteins with adjusted p-value",
        adjusted_p_value_lt_0_05 = "Adjusted p < 0.05",
        adjusted_p_value_lt_0_01 = "Adjusted p < 0.01"
      )
      names(display) <- unname(friendly_names[names(display)])
      display_table(
        display,
        rownames = FALSE,
        filter = "top",
        options = list(scrollX = TRUE, pageLength = 20)
      )
    })
    output$comparison_engines_ui <- shiny::renderUI({
      shiny::req(rv$differential$result, input$selected_contrast)
      results <- rv$differential$result$results
      choices <- unique(results$engine[results$contrast == input$selected_contrast])
      selected <- shiny::isolate(input$comparison_engines)
      if (is.null(selected)) selected <- choices
      shiny::checkboxGroupInput(session$ns("comparison_engines"), "Engines in figure",
        choices = choices, selected = intersect(selected, choices), inline = TRUE)
    })
    differential_comparison <- shiny::reactive({
      shiny::req(rv$differential$result, input$selected_contrast)
      shiny::validate(shiny::need(length(input$comparison_engines) > 0L,
        "Choose engines with results for this contrast."))
      compare_differential_methods(rv$differential$result, input$selected_contrast,
        engines = input$comparison_engines, fdr = input$fdr %||% .05,
        fold_change = input$fold_change %||% .5,
        feature_scope = input$comparison_scope %||% "common_tested")
    })
    differential_comparison_plot <- shiny::reactive({
      comparison <- differential_comparison()
      type <- input$comparison_type %||% "volcano"
      if (type == "agreement") shiny::validate(shiny::need(nrow(comparison$pairs) > 0L,
        "Effect agreement requires two engines with shared testable proteins."))
      plot_differential_comparison(comparison, type = type)
    })
    output$method_comparison <- shiny::renderPlot({ differential_comparison_plot() })
    output$comparison_counts <- DT::renderDT({
      display_table(differential_comparison()$counts, rownames = FALSE,
        options = list(scrollX = TRUE, dom = "t"))
    })
    output$comparison_agreement <- DT::renderDT({
      display_table(differential_comparison()$agreement, rownames = FALSE,
        options = list(scrollX = TRUE, dom = "t"))
    })
    output$comparison_input_note <- shiny::renderText({
      matrices <- rv$differential$result$input_matrices
      if (is.null(matrices)) return("")
      selected <- input$comparison_engines
      matrices <- matrices[matrices$engine %in% selected, , drop = FALSE]
      if (length(unique(matrices$matrix_md5)) > 1L)
        "Workflow comparison: the selected engines used different input matrices."
    })
    output$comparison_inputs <- DT::renderDT({
      inputs <- differential_comparison()$input_matrices
      shiny::validate(shiny::need(!is.null(inputs),
        "Matrix provenance is unavailable in this older result. Rerun differential analysis with v1.0.0."))
      inputs <- inputs[inputs$engine %in% input$comparison_engines, , drop = FALSE]
      display_table(inputs, rownames = FALSE, options = list(scrollX = TRUE, dom = "t"))
    })
    output$download_comparison <- ps_comparison_download(input,
      differential_comparison_plot, "ProteoScopeR_differential_comparison")
    output$download_comparison_counts <- shiny::downloadHandler(
      filename = function() paste0("ProteoScopeR_comparison_counts_",
        format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv"),
      content = function(file) utils::write.csv(differential_comparison()$counts, file, row.names = FALSE))

    output$volcano <- shiny::renderPlot({
      shiny::req(selected_results())
      ps_plot_volcano(
        rv$differential$result$results, input$selected_contrast, input$selected_engine,
        input$fdr, input$fold_change
      )
    })
    output$ma <- shiny::renderPlot({
      shiny::req(selected_results())
      ps_plot_da_ma(rv$differential$result$results, input$selected_contrast, input$selected_engine, input$fdr)
    })
    output$confidence_plot <- shiny::renderPlot({
      shiny::req(selected_results())
      ps_plot_confidence_intervals(
        rv$differential$result$results, input$selected_contrast, input$selected_engine
      )
    })
    output$pvalue_plot <- shiny::renderPlot({
      shiny::req(selected_results())
      ps_plot_pvalue_histogram(rv$differential$result$results, input$selected_contrast, input$selected_engine)
    })
    output$protein_plot <- shiny::renderPlot({
      shiny::req(input$selected_feature, rv$design)
      matrix <- current_matrix()
      shiny::validate(shiny::need(input$selected_feature %in% rownames(matrix), "Feature is not present in the selected downstream matrix."))
      ps_plot_protein_diagnostics(matrix, rv$design, input$selected_feature)
    })
    output$protein_residual_plot <- shiny::renderPlot({
      shiny::req(input$selected_feature, rv$design)
      matrix <- current_matrix()
      shiny::validate(shiny::need(
        input$selected_feature %in% rownames(matrix),
        "Feature is not present in the selected downstream matrix."
      ))
      value <- tryCatch(
        ps_plot_protein_model_residuals(matrix, rv$design, input$selected_feature),
        error = function(e) e
      )
      shiny::validate(shiny::need(!inherits(value, "error"), if (inherits(value, "error")) conditionMessage(value) else ""))
      value
    })
    output$contrast_heatmap <- shiny::renderPlot({
      shiny::req(rv$differential$result, input$selected_engine)
      data <- rv$differential$result$results
      data <- data[data$engine == input$selected_engine & is.finite(data$estimate), , drop = FALSE]
      shiny::validate(shiny::need(length(unique(data$contrast)) >= 2L, "This engine needs at least two contrasts for comparison."))
      data <- data[is.finite(data$adj_p_value), , drop = FALSE]
      shiny::validate(shiny::need(nrow(data) > 0L, "No finite FDR values are available for contrast comparison."))
      shiny::validate(shiny::need(length(unique(data$contrast)) >= 2L, "At least two contrasts need finite FDR values."))
      score <- stats::aggregate(
        -log10(pmax(data$adj_p_value, .Machine$double.xmin)),
        list(feature_id = data$feature_id), max, na.rm = TRUE
      )
      top <- utils::head(score$feature_id[order(score$x, decreasing = TRUE)], 80L)
      data <- data[data$feature_id %in% top, , drop = FALSE]
      grid <- expand.grid(
        feature_id = factor(rev(top), levels = rev(top)),
        contrast = factor(unique(data$contrast), levels = unique(data$contrast)),
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
      )
      key_grid <- paste(grid$feature_id, grid$contrast, sep = "\r")
      key_data <- paste(data$feature_id, data$contrast, sep = "\r")
      grid$estimate <- data$estimate[match(key_grid, key_data)]
      ggplot2::ggplot(grid, ggplot2::aes(x = contrast, y = feature_id, fill = estimate)) +
        ggplot2::geom_tile() +
        ggplot2::scale_fill_gradient2(low = "#226E9C", mid = "white", high = "#B40426", midpoint = 0, na.value = "grey90") +
        ggplot2::labs(x = NULL, y = NULL, fill = "Log2FC") +
        ggplot2::theme_minimal(base_size = 10) +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 35, hjust = 1), panel.grid = ggplot2::element_blank())
    })
    output$consensus_table <- DT::renderDT({
      shiny::req(rv$differential$result)
      display_table(rv$differential$result$consensus, rownames = FALSE, filter = "top", options = list(scrollX = TRUE, pageLength = 20))
    })
    output$agreement_table <- DT::renderDT({
      shiny::req(rv$differential$result)
      display_table(rv$differential$result$agreement, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 15))
    })
    output$agreement_plot <- shiny::renderPlot({
      shiny::req(rv$differential$result, input$selected_contrast)
      ps_plot_method_agreement(rv$differential$result$results, input$selected_contrast)
    })
    output$membership_plot <- shiny::renderPlot({
      shiny::req(rv$differential$result)
      ps_plot_membership(rv$differential$result$membership)
    })
    output$errors <- shiny::renderText({
      if (is.null(rv$differential$result)) return("No differential analysis has run.")
      errors <- rv$differential$result$errors
      parallel_status <- rv$differential$result$parallel %||% list(
        strategy = "unknown", workers = NA_integer_
      )
      execution <- paste0(
        "Execution strategy: ", parallel_status$strategy,
        "; workers: ", parallel_status$workers, "."
      )
      if (length(errors) == 0L) {
        return(paste(
          execution,
          "All requested engines completed without top-level errors. Inspect per-protein issue columns as well.",
          sep = "\n"
        ))
      }
      paste(
        execution,
        paste(names(errors), unlist(errors), sep = ": ", collapse = "\n"),
        sep = "\n"
      )
    })

    output$download_results <- shiny::downloadHandler(
      filename = function() paste0("ProteoScopeR_differential_results_", format(Sys.Date(), "%Y%m%d"), ".csv"),
      content = function(file) {
        shiny::req(rv$differential$result)
        utils::write.csv(rv$differential$result$results, file, row.names = FALSE)
      }
    )
  })
}

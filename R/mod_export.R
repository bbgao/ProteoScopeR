mod_export_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::downloadButton(ns("analysis_pdf"), "Download combined analysis PDF"),
      shiny::downloadButton(ns("reproducible_zip"), "Download Reproducible ZIP"),
      shiny::helpText(
        "ZIP includes cleaned data, metadata, validation and sensitivity reports,",
        "model results, parameters, checksums, a reproduction script, report template, and session information."
      ),
      shiny::helpText("After Run approved analysis completes, downloads use the approved run. Otherwise they contain the current screening analysis."),
      shiny::br(),
      shiny::checkboxInput(ns("zero_nonfinite"),
        "Replace missing and infinite downstream intensities with zero in xOmicsShiny export", FALSE),
      shiny::downloadButton(ns("xomics_rdata"), "Download xOmicsShiny RData"),
      shiny::helpText(
        "xOmicsShiny RData contains MetaData, ProteinGeneName, data_long, data_wide,",
        "results_long, and data_results."
      ),
      shiny::br(),
      shiny::downloadButton(ns("data_rds"), "Download ProteoScopeData RDS"),
      shiny::helpText(
        "ProteoScopeData RDS contains the complete native ProteoScopeR data object,",
        "including the imported assay, annotations, provenance, and analysis_state with preprocessing matrices, model results, and approved settings."
      ),
      shiny::br(),
      shiny::downloadButton(ns("summarized_experiment"), "Download SummarizedExperiment RDS"),
      shiny::helpText(
        "SummarizedExperiment RDS contains a Bioconductor-compatible SummarizedExperiment object with",
        "assay data, feature annotations in rowData, sample metadata in colData, and experiment metadata."
      )
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel("Reproducibility checklist", DT::DTOutput(ns("checklist"))),
        shiny::tabPanel("Analysis provenance", DT::DTOutput(ns("events"))),
        shiny::tabPanel("Current configuration", shiny::verbatimTextOutput(ns("configuration"))),
        shiny::tabPanel("Package versions", DT::DTOutput(ns("versions"))),
        shiny::tabPanel("Session information", shiny::verbatimTextOutput(ns("session_info"))),
        shiny::tabPanel("Help", shiny::div(class = "p-3",
          shiny::h3("Choose an export"),
          shiny::p("The reproducible ZIP contains the matrices, model results, settings, and script needed to repeat the calculation."),
          shiny::p("The native RDS stores the assay and annotations, with preprocessing and results under analysis_state. The SummarizedExperiment export contains the imported assay for the retained samples."),
          shiny::p("After Run approved analysis completes, all downloads use that approved run. Changes to the imported data require a new approval and run. Screening views retain the earlier comparisons.")))
      )
    )
  )
}

mod_export_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    display_table <- function(data, ...) {
      ps_datatable(
        data,
        digits = rv$display_digits %||% 3L,
        ...
      )
    }

    output$checklist <- DT::renderDT({
      checks <- data.frame(
        item = c(
          "Input imported and validated", "Sample metadata assigned", "Design diagnosed",
          "Normalization compared", "Missingness diagnosed", "Missing-data sensitivity run",
          "Differential engines run", "Input checksum retained", "Random seed recorded"
        ),
        complete = c(
          !is.null(rv$data),
          !is.null(rv$data$sample_data),
          !is.null(rv$design$diagnostics),
          !is.null(rv$normalization$comparison),
          !is.null(rv$missing$diagnostics),
          !is.null(rv$missing$comparison),
          !is.null(rv$differential$result),
          !is.null(rv$data$source$md5),
          !is.null(rv$missing$seed) || !is.null(rv$data$source$seed)
        ),
        guidance = c(
          "Review warnings, not only errors.",
          "Confirm group, batch, subject, time, treatment, and covariates.",
          "Do not model rank-deficient designs.",
          "Do not select a method from one metric alone.",
          "Mechanism labels are evidence summaries, not proofs.",
          "Report whether conclusions change across assumptions.",
          "Cite every statistical engine used.",
          "Use the checksum to identify the exact input bytes.",
          "Keep stochastic preprocessing reproducible."
        ),
        stringsAsFactors = FALSE
      )
      display_table(checks, rownames = FALSE, options = list(scrollX = TRUE, dom = "t"))
    })

    output$events <- DT::renderDT({
      shiny::req(rv$data)
      events <- c(
        rv$data$provenance$events %||% list(),
        rv$analysis_events %||% list()
      )
      table <- ps_bind_rows(lapply(events, function(event) {
        data.frame(
          time = event$time %||% NA_character_,
          action = event$action %||% NA_character_,
          details = paste(utils::capture.output(utils::str(event$details, give.attr = FALSE)), collapse = " "),
          stringsAsFactors = FALSE
        )
      }))
      display_table(table, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 15))
    })

    output$configuration <- shiny::renderPrint({
      if (is.null(rv$data)) {
        cat("No data loaded.\n")
        return()
      }
      cat("Input format:", rv$data$source$format %||% "unknown", "\n")
      cat("Input file:", rv$data$source$filename %||% "generated", "\n")
      cat("Input MD5:", rv$data$source$md5 %||% "not available", "\n")
      cat("Feature level:", rv$data$level, "\n")
      cat("Assay dimensions:", nrow(rv$data$assay), "x", ncol(rv$data$assay), "\n")
      cat("Design formula:", rv$design$fixed_formula_text %||% "not built", "\n")
      cat(
        "Contrasts:",
        paste(
          rv$design$contrast_strings %||%
            rv$differential$contrast_strings %||%
            "not built",
          collapse = "; "
        ),
        "\n"
      )
      cat(
        "Detection filtering:",
        if (is.null(rv$filtering$filtered_matrix)) {
          "none"
        } else {
          paste0(nrow(rv$filtering$filtered_matrix), " retained features")
        },
        "\n"
      )
      cat("Normalization:", rv$normalization$selected_method %||% "none", "\n")
      cat("Missing-data strategy:", rv$missing$selected_method %||% "none", "\n")
      cat("Differential engines:", paste(rv$differential$engines %||% "not run", collapse = ", "), "\n")
      cat("Display decimals:", rv$display_digits %||% 3L, "\n")
    })

    output$versions <- DT::renderDT({
      packages <- c(
        "ProteoScopeR", "shiny", "bslib", "DT", "ggplot2",
        "MSstats", "limma", "proDA", "msqrob2", "QFeatures",
        "SummarizedExperiment", "vsn", "imputeLCMD", "missForest"
      )
      display_table(ps_package_versions(packages), rownames = FALSE, options = list(dom = "t", pageLength = 20))
    })
    output$session_info <- shiny::renderPrint(utils::sessionInfo())

    output$analysis_pdf <- shiny::downloadHandler(
      filename = function() paste0("ProteoScopeR_analysis_", Sys.Date(), ".pdf"),
      content = function(file) {
        shiny::req(rv$data)
        ps_write_analysis_pdf(ps_export_states(rv), file)
      }
    )
    output$reproducible_zip <- shiny::downloadHandler(
      filename = function() {
        paste0("ProteoScopeR_analysis_bundle_", format(Sys.Date(), "%Y%m%d"), ".zip")
      },
      content = function(file) {
        shiny::req(rv$data)
        state <- ps_export_states(rv)
        export_data <- state$data
        export_data$provenance$events <- c(
          export_data$provenance$events %||% list(),
          rv$analysis_events %||% list()
        )
        export_analysis_bundle(
          data = export_data,
          design = state$design %||% list(),
          normalization = state$normalization %||% list(),
          missing = state$missing %||% list(),
          differential = state$differential %||% list(),
          output_file = file,
          filtering = state$filtering %||% list(),
          display_digits = rv$display_digits %||% 3L,
          final_config = state$final_config
        )
      }
    )
    output$xomics_rdata <- shiny::downloadHandler(
      filename = function() {
        paste0("ProteoScopeR_analysis_bundle_", format(Sys.Date(), "%Y%m%d"), ".RData")
      },
      content = function(file) {
        shiny::req(rv$data)
        state <- ps_export_states(rv)
        export_xomics_rdata(
          data = state$data,
          design = state$design %||% list(),
          normalization = state$normalization %||% list(),
          missing = state$missing %||% list(),
          differential = state$differential %||% list(),
          filtering = state$filtering %||% list(),
          zero_nonfinite = isTRUE(input$zero_nonfinite),
          output_file = file
        )
      }
    )
    output$data_rds <- shiny::downloadHandler(
      filename = function() paste0("ProteoScopeData_", format(Sys.Date(), "%Y%m%d"), ".rds"),
      content = function(file) {
        shiny::req(rv$data)
        saveRDS(ps_native_export_snapshot(rv), file, version = 3)
      }
    )
    output$summarized_experiment <- shiny::downloadHandler(
      filename = function() paste0("ProteoScopeR_SummarizedExperiment_", format(Sys.Date(), "%Y%m%d"), ".rds"),
      content = function(file) {
        shiny::req(rv$data)
        ps_require("SummarizedExperiment", "SummarizedExperiment export")
        saveRDS(as_summarized_experiment(ps_export_states(rv)$data), file, version = 3)
      }
    )
  })
}

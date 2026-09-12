# =============================================================================
# File: mod_import.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for explicit platform import and validation.
# =============================================================================

mod_import_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::selectInput(
        ns("method"),
        "Proteomics method",
        choices = c(
          "Data-dependent acquisition (DDA)" = "DDA",
          "Data-independent acquisition (DIA)" = "DIA",
          "Affinity-based" = "affinity-based"
        ),
        selected = "DIA"
      ),
      shiny::uiOutput(ns("platform_ui")),
      shiny::uiOutput(ns("platform_upload_ui")),
      shiny::fileInput(
        ns("meta_file"),
        "Sample metadata (optional)",
        accept = c(".csv", ".tsv", ".txt", ".xlsx", ".xls")
      ),
      shiny::helpText(
        "Metadata may contain ColName to select quantitative columns and",
        "ShortName or sample_id for final sample labels. Other columns are retained."
      ),
      shiny::textInput(
        ns("sample_id_prefix"),
        "Sample/subject ID prefix (optional)",
        value = "",
        placeholder = "Automatic: first letter of the original name"
      ),
      shiny::numericInput(
        ns("display_digits"),
        "Decimals shown throughout the app",
        value = 3L,
        min = 0L,
        max = 10L,
        step = 1L
      ),
      shiny::helpText(
        "Display precision does not change calculations or downloaded values."
      ),
      shiny::hr(),
      shiny::selectInput(
        ns("duplicate_method"),
        "Duplicate feature IDs",
        choices = c(
          "Collapse by median" = "median",
          "Collapse by mean" = "mean",
          "Collapse by maximum" = "max",
          "Collapse by sum" = "sum",
          "Keep first" = "first",
          "Make IDs unique" = "make_unique"
        ),
        selected = "median"
      ),
      shiny::selectInput(
        ns("transform"),
        "Intensity transformation",
        choices = c(
          "Auto-detect scale; log2 raw values" = "auto",
          "Force log2 transformation" = "log2",
          "Preserve uploaded scale" = "none"
        ),
        selected = "auto"
      ),
      shiny::checkboxInput(
        ns("zero_as_missing"),
        "Interpret zero as missing",
        value = TRUE
      ),
      shiny::checkboxInput(ns("filter_contaminants"), "Remove contaminants", TRUE),
      shiny::checkboxInput(ns("filter_decoys"), "Remove decoys/reverse hits", TRUE),
      shiny::uiOutput(ns("other_options_ui")),
      shiny::uiOutput(ns("mapping_ui")),
      shiny::actionButton(ns("load"), "Import and validate", class = "btn-primary"),
      shiny::actionButton(ns("demo"), "Load realistic demo"),
      shiny::br(),
      shiny::br(),
      shiny::downloadButton(ns("download_cleaned"), "Download cleaned matrix")
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel(
          "Selected input",
          shiny::h4("Explicit platform contract"),
          shiny::verbatimTextOutput(ns("contract_text")),
          shiny::h4("Uploaded columns"),
          DT::DTOutput(ns("column_preview"))
        ),
        shiny::tabPanel("Validation report", DT::DTOutput(ns("validation"))),
        shiny::tabPanel("Cleaned assay", DT::DTOutput(ns("assay_preview"))),
        shiny::tabPanel("Sample metadata", DT::DTOutput(ns("sample_preview"))),
        shiny::tabPanel("Feature metadata", DT::DTOutput(ns("feature_preview"))),
        shiny::tabPanel("Linked peptide data", DT::DTOutput(ns("peptide_preview"))),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("Import and clean: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Choose the acquisition method and the exact search or processing platform used to create the files."),
              shiny::tags$li("Upload the primary protein table and, when requested, its matching peptide or precursor table."),
              shiny::tags$li("Optionally upload sample metadata. Use ColName for source columns and ShortName or sample_id for final labels."),
              shiny::tags$li("Review duplicate handling, transformation, zero handling, contaminant filtering, and decoy filtering before import."),
              shiny::tags$li("For Other format, verify every mapping and select at least two quantitative sample columns."),
              shiny::tags$li("Click Import and validate, then review the Validation report before continuing.")
            ),
            shiny::h4("Important checks"),
            shiny::tags$ul(
              shiny::tags$li("Protein and auxiliary files must come from the same analysis and share sample names."),
              shiny::tags$li("Display decimals affect only the interface; calculations and downloads retain full precision."),
              shiny::tags$li("The realistic demo represents independent groups with unique subject identifiers.")
            )
          )
        )
      )
    )
  )
}

mod_import_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    table_accept <- c(".txt", ".tsv", ".csv", ".xlsx", ".xls")

    display_table <- function(data, ...) {
      ps_datatable(data, digits = rv$display_digits %||% 3L, ...)
    }

    selected_method <- shiny::reactive({
      ps_normalize_method(input$method %||% "DDA")
    })

    selected_platform <- shiny::reactive({
      choices <- unname(proteomics_platforms(selected_method()))
      candidate <- input$platform %||% choices[1L]
      if (candidate %notin% choices) choices[1L] else candidate
    })

    selected_contract <- shiny::reactive({
      ps_platform_contract(selected_method(), selected_platform())
    })

    output$platform_ui <- shiny::renderUI({
      choices <- proteomics_platforms(selected_method())
      selected <- if ((input$platform %||% "") %in% unname(choices)) {
        input$platform
      } else {
        unname(choices[1L])
      }
      shiny::selectInput(
        ns("platform"),
        "Search/processing platform",
        choices = choices,
        selected = selected
      )
    })

    output$platform_upload_ui <- shiny::renderUI({
      contract <- selected_contract()
      accept <- if (identical(contract$platform, "other")) {
        c(table_accept, ".rds", ".RData", ".rda")
      } else if (identical(contract$platform, "somascan")) {
        c(table_accept, ".adat")
      } else {
        table_accept
      }
      controls <- list(
        shiny::fileInput(
          ns("protein_file"),
          contract$primary,
          multiple = FALSE,
          accept = accept
        )
      )
      if (isTRUE(contract$needs_auxiliary)) {
        controls[[length(controls) + 1L]] <- shiny::fileInput(
          ns("peptide_file"),
          contract$auxiliary,
          multiple = FALSE,
          accept = table_accept
        )
      }
      controls[[length(controls) + 1L]] <- shiny::helpText(contract$help)
      do.call(shiny::tagList, controls)
    })

    output$other_options_ui <- shiny::renderUI({
      if (!identical(selected_platform(), "other")) return(NULL)
      shiny::tagList(
        shiny::textInput(
          ns("assay_name"),
          "R object assay (optional)",
          placeholder = "e.g. proteins"
        ),
        shiny::selectInput(
          ns("feature_level"),
          "Feature level",
          choices = c(
            "Protein / protein group" = "protein",
            "Peptide" = "peptide",
            "Precursor" = "precursor",
            "PTM site" = "site",
            "PSM" = "PSM"
          ),
          selected = "protein"
        )
      )
    })

    shiny::observeEvent(input$platform, {
      shiny::req(input$platform)
      shiny::updateCheckboxInput(
        session,
        "zero_as_missing",
        value = !identical(selected_platform(), "olink")
      )
    }, ignoreInit = FALSE)

    shiny::observeEvent(input$display_digits, {
      digits <- ps_display_digits(input$display_digits, default = 3L)
      rv$display_digits <- digits
      if (!identical(input$display_digits, digits)) {
        shiny::updateNumericInput(session, "display_digits", value = digits)
      }
    }, ignoreInit = FALSE)

    read_preview <- function(upload, role) {
      if (is.null(upload)) {
        return(list(data = NULL, status = paste("No", role, "file uploaded.")))
      }
      extension <- tolower(tools::file_ext(upload$name))
      if (extension %in% c("rds", "rda", "rdata")) {
        return(list(
          data = NULL,
          status = paste(upload$name, "is an R object; its class is checked during import.")
        ))
      }
      if (identical(extension, "adat")) {
        return(list(
          data = NULL,
          status = paste(upload$name, "is an ADAT file; analytes are read during import.")
        ))
      }
      value <- tryCatch(
        ps_read_tabular(upload$datapath, upload$name),
        error = function(e) e
      )
      if (inherits(value, "error")) {
        return(list(data = NULL, status = conditionMessage(value), error = value))
      }
      list(
        data = value,
        status = paste(
          upload$name, "contains", nrow(value), "rows and", ncol(value), "columns."
        )
      )
    }

    primary_preview <- shiny::reactive({
      read_preview(input$protein_file, "primary")
    })

    auxiliary_preview <- shiny::reactive({
      if (!isTRUE(selected_contract()$needs_auxiliary)) {
        return(list(data = NULL, status = "No auxiliary file is required."))
      }
      read_preview(input$peptide_file, "auxiliary")
    })

    metadata_preview <- shiny::reactive({
      if (is.null(input$meta_file)) return(NULL)
      tryCatch(
        ps_read_tabular(input$meta_file$datapath, input$meta_file$name),
        error = function(e) e
      )
    })

    output$contract_text <- shiny::renderText({
      contract <- selected_contract()
      primary <- primary_preview()
      auxiliary <- auxiliary_preview()
      metadata <- metadata_preview()
      metadata_status <- if (is.null(metadata)) {
        "No sample metadata uploaded."
      } else if (inherits(metadata, "error")) {
        paste("Metadata read error:", conditionMessage(metadata))
      } else {
        paste(
          input$meta_file$name, "contains", nrow(metadata), "rows and",
          ncol(metadata), "columns."
        )
      }
      paste(
        paste0("Method: ", contract$method),
        paste0("Platform: ", contract$platform_label),
        paste0("Primary input: ", contract$primary),
        if (isTRUE(contract$needs_auxiliary)) {
          paste0("Required auxiliary input: ", contract$auxiliary)
        } else {
          "Required auxiliary input: none"
        },
        paste0("Contract: ", contract$help),
        paste0("Primary status: ", primary$status),
        paste0("Auxiliary status: ", auxiliary$status),
        paste0("Metadata status: ", metadata_status),
        "Platform recognition: disabled; the selected processor is used exactly as shown.",
        "Files are checked against the selected platform contract; an incompatible selection is not silently changed.",
        sep = "\n"
      )
    })

    summarize_columns <- function(data, source) {
      if (is.null(data)) return(NULL)
      data.frame(
        source = source,
        column = names(data),
        class = vapply(data, function(x) class(x)[1L], character(1)),
        numeric_like = vapply(data, ps_is_numeric_like, logical(1)),
        missing_percent = vapply(data, function(x) 100 * mean(is.na(x)), numeric(1)),
        example = vapply(
          data,
          function(x) paste(utils::head(unique(as.character(x)), 3L), collapse = " | "),
          character(1)
        ),
        stringsAsFactors = FALSE
      )
    }

    output$column_preview <- DT::renderDT({
      summary <- ps_bind_rows(list(
        summarize_columns(primary_preview()$data, "protein/primary"),
        summarize_columns(auxiliary_preview()$data, "peptide/precursor")
      ))
      if (nrow(summary) == 0L) {
        summary <- data.frame(
          message = "Upload a tabular file to preview its columns. R objects and ADAT files are inspected during import.",
          stringsAsFactors = FALSE
        )
      }
      display_table(
        summary,
        rownames = FALSE,
        filter = if (ncol(summary) > 1L) "top" else "none",
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })

    generic_suggestion <- shiny::reactive({
      if (!identical(selected_platform(), "other")) return(NULL)
      data <- primary_preview()$data
      if (is.null(data)) return(NULL)
      ps_suggest_mapping(
        data,
        format = "generic_matrix",
        level = input$feature_level %||% "protein"
      )
    })

    metadata_sample_columns <- shiny::reactive({
      data <- primary_preview()$data
      metadata <- metadata_preview()
      if (is.null(data) || is.null(metadata) || inherits(metadata, "error")) {
        return(character())
      }
      ps_metadata_quantitative_columns(metadata, names(data))
    })

    output$mapping_ui <- shiny::renderUI({
      if (!identical(selected_platform(), "other")) return(NULL)
      data <- primary_preview()$data
      mapping <- generic_suggestion()
      if (is.null(data) || is.null(mapping)) return(NULL)
      columns <- names(data)
      metadata_columns <- tryCatch(
        metadata_sample_columns(),
        error = function(e) character()
      )
      if (length(metadata_columns) >= 2L) mapping$intensity_columns <- metadata_columns
      shiny::tagList(
        shiny::hr(),
        shiny::h5("Other-format column mapping"),
        shiny::radioButtons(
          ns("layout"),
          "Table layout",
          choices = c(
            "Feature-by-sample (wide)" = "wide",
            "Feature/sample/value (long)" = "long"
          ),
          selected = mapping$layout,
          inline = TRUE
        ),
        shiny::selectInput(
          ns("feature_id"), "Feature ID", choices = columns,
          selected = mapping$feature_id %||% columns[1L]
        ),
        shiny::selectInput(
          ns("protein_id"), "Protein ID / group (optional)",
          choices = c("None" = "", columns), selected = mapping$protein_id %||% ""
        ),
        shiny::selectInput(
          ns("peptide_id"), "Peptide / precursor ID (optional)",
          choices = c("None" = "", columns), selected = mapping$peptide_id %||% ""
        ),
        shiny::selectInput(
          ns("gene_col"), "Gene column (optional)",
          choices = c("None" = "", columns), selected = mapping$gene %||% ""
        ),
        shiny::selectInput(
          ns("description_col"), "Description column (optional)",
          choices = c("None" = "", columns), selected = mapping$description %||% ""
        ),
        shiny::selectInput(
          ns("contaminant_col"), "Contaminant flag (optional)",
          choices = c("None" = "", columns), selected = mapping$contaminant %||% ""
        ),
        shiny::selectInput(
          ns("decoy_col"), "Decoy flag (optional)",
          choices = c("None" = "", columns), selected = mapping$decoy %||% ""
        ),
        shiny::uiOutput(ns("layout_mapping_ui"))
      )
    })

    output$layout_mapping_ui <- shiny::renderUI({
      if (!identical(selected_platform(), "other")) return(NULL)
      data <- primary_preview()$data
      mapping <- generic_suggestion()
      shiny::req(data, mapping)
      columns <- names(data)
      layout <- input$layout %||% mapping$layout
      if (identical(layout, "long")) {
        shiny::tagList(
          shiny::selectInput(
            ns("sample_id_col"), "Sample / run column", choices = columns,
            selected = mapping$sample_id %||% columns[1L]
          ),
          shiny::selectInput(
            ns("intensity_col"), "Intensity / abundance column", choices = columns,
            selected = mapping$intensity %||% columns[1L]
          )
        )
      } else {
        metadata_columns <- tryCatch(
          metadata_sample_columns(),
          error = function(e) character()
        )
        selected_columns <- if (length(metadata_columns) >= 2L) {
          metadata_columns
        } else {
          mapping$intensity_columns
        }
        shiny::selectizeInput(
          ns("intensity_columns"),
          "Quantitative sample columns",
          choices = columns,
          selected = selected_columns,
          multiple = TRUE,
          options = list(plugins = list("remove_button"))
        )
      }
    })

    current_mapping <- shiny::reactive({
      base <- generic_suggestion()
      shiny::req(base)
      base$layout <- input$layout %||% base$layout
      base$level <- input$feature_level %||% "protein"
      base$feature_id <- input$feature_id %||% base$feature_id
      base$protein_id <- if (nzchar(input$protein_id %||% "")) input$protein_id else NULL
      base$peptide_id <- if (nzchar(input$peptide_id %||% "")) input$peptide_id else NULL
      base$gene <- if (nzchar(input$gene_col %||% "")) input$gene_col else NULL
      base$description <- if (nzchar(input$description_col %||% "")) input$description_col else NULL
      base$contaminant <- if (nzchar(input$contaminant_col %||% "")) input$contaminant_col else NULL
      base$decoy <- if (nzchar(input$decoy_col %||% "")) input$decoy_col else NULL
      if (identical(base$layout, "long")) {
        base$sample_id <- input$sample_id_col %||% base$sample_id
        base$intensity <- input$intensity_col %||% base$intensity
        base$intensity_columns <- character()
      } else {
        metadata_columns <- tryCatch(
          metadata_sample_columns(),
          error = function(e) character()
        )
        base$intensity_columns <- if (length(metadata_columns) >= 2L) {
          metadata_columns
        } else {
          input$intensity_columns %||% base$intensity_columns
        }
        base$sample_id <- NULL
        base$intensity <- NULL
      }
      base
    })

    load_object <- function(object) {
      rv$data <- object
      rv$active_matrix <- analysis_assay(object)
      rv$design <- NULL
      rv$filtering <- NULL
      rv$normalization <- NULL
      rv$missing <- NULL
      rv$differential <- NULL
      rv$analysis_events <- list()
      rv$ai_workflow <- list(state = "data_imported", decisions = NULL)
    }

    shiny::observeEvent(input$demo, {
      object <- simulate_proteomics_data()
      load_object(object)
      shiny::showNotification(
        paste(
          "Loaded demo with", nrow(object$assay), "proteins and",
          ncol(object$assay), "samples."
        ),
        type = "message"
      )
    })

    shiny::observeEvent(input$load, {
      shiny::req(input$protein_file, input$platform)
      contract <- selected_contract()
      if (isTRUE(contract$needs_auxiliary)) shiny::req(input$peptide_file)
      object <- tryCatch(
        shiny::withProgress(
          message = "Importing and validating proteomics data",
          value = 0,
          {
            shiny::incProgress(0.05, detail = "Preparing uploaded files")
            metadata <- metadata_preview()
            if (inherits(metadata, "error")) {
              stop(conditionMessage(metadata), call. = FALSE)
            }
            shiny::incProgress(0.10, detail = "Reading sample metadata")
            mapping <- if (identical(selected_platform(), "other") &&
                           tolower(tools::file_ext(input$protein_file$name)) %notin%
                             c("rds", "rda", "rdata")) {
              current_mapping()
            } else {
              NULL
            }
            processing_detail <- if (isTRUE(contract$needs_auxiliary)) {
              paste0(
                "Processing ", contract$platform_label,
                " protein and peptide/precursor matrices"
              )
            } else {
              paste0("Processing ", contract$platform_label, " input")
            }
            shiny::incProgress(0.15, detail = processing_detail)
            value <- import_platform_data(
              method = selected_method(),
              platform = selected_platform(),
              protein_file = input$protein_file$datapath,
              peptide_file = if (isTRUE(contract$needs_auxiliary)) input$peptide_file$datapath else NULL,
              sample_metadata = if (is.null(input$meta_file)) NULL else input$meta_file$datapath,
              sample_metadata_filename = if (is.null(input$meta_file)) NULL else input$meta_file$name,
              protein_filename = input$protein_file$name,
              peptide_filename = if (isTRUE(contract$needs_auxiliary)) input$peptide_file$name else NULL,
              mapping = mapping,
              duplicate_method = input$duplicate_method,
              filter_contaminants = isTRUE(input$filter_contaminants),
              filter_decoys = isTRUE(input$filter_decoys),
              transform = input$transform,
              zero_as_missing = isTRUE(input$zero_as_missing),
              sample_id_prefix = input$sample_id_prefix,
              assay_name = if (nzchar(input$assay_name %||% "")) input$assay_name else NULL,
              level = input$feature_level %||% NULL
            )
            shiny::incProgress(0.70, detail = "Finalizing validation")
            value
          }
        ),
        error = function(e) e
      )
      if (inherits(object, "error")) {
        shiny::showNotification(conditionMessage(object), type = "error", duration = 10)
      } else {
        load_object(object)
        linked <- if (!is.null(object$peptide_data$assay)) {
          paste0(" Linked assay: ", nrow(object$peptide_data$assay), " features.")
        } else {
          ""
        }
        shiny::showNotification(
          paste0(
            "Imported ", nrow(object$assay), " ", object$level,
            " features across ", ncol(object$assay), " samples.", linked
          ),
          type = "message"
        )
      }
    })

    output$validation <- DT::renderDT({
      shiny::req(rv$data)
      report <- rv$data$source$validation %||% validate_proteomics_data(rv$data)$report
      display_table(report, rownames = FALSE,
                    options = list(scrollX = TRUE, pageLength = 15))
    })

    output$assay_preview <- DT::renderDT({
      shiny::req(rv$data)
      table <- cbind(
        feature_id = rownames(rv$data$assay),
        as.data.frame(rv$data$assay, check.names = FALSE)
      )
      display_table(utils::head(table, 100L), rownames = FALSE, filter = "top",
                    options = list(scrollX = TRUE, pageLength = 15))
    })

    output$sample_preview <- DT::renderDT({
      shiny::req(rv$data)
      display_table(rv$data$sample_data, rownames = FALSE, filter = "top",
                    options = list(scrollX = TRUE, pageLength = 15))
    })

    output$feature_preview <- DT::renderDT({
      shiny::req(rv$data)
      display_table(utils::head(rv$data$feature_data, 100L), rownames = FALSE,
                    filter = "top", options = list(scrollX = TRUE, pageLength = 15))
    })

    output$peptide_preview <- DT::renderDT({
      shiny::req(rv$data)
      if (is.null(rv$data$peptide_data$assay)) {
        return(display_table(
          data.frame(message = "No linked peptide/precursor assay was imported."),
          rownames = FALSE
        ))
      }
      peptide <- rv$data$peptide_data
      feature_ids <- base::rownames(peptide$assay)
      annotation <- base::data.frame(feature_id = feature_ids, stringsAsFactors = FALSE)
      if (!base::is.null(peptide$feature_data$feature_id)) {
        feature_rows <- base::match(feature_ids, peptide$feature_data$feature_id)
        annotation_columns <- base::intersect(
          base::c("protein_feature_id", "protein_id", "peptide_sequence"),
          base::names(peptide$feature_data)
        )
        annotation <- base::cbind(
          annotation,
          peptide$feature_data[feature_rows, annotation_columns, drop = FALSE]
        )
      }
      table <- base::cbind(
        annotation,
        base::as.data.frame(peptide$assay, check.names = FALSE)
      )
      display_table(utils::head(table, 100L), rownames = FALSE, filter = "top",
                    options = list(scrollX = TRUE, pageLength = 15))
    })

    output$download_cleaned <- shiny::downloadHandler(
      filename = function() {
        paste0("ProteoScopeR_cleaned_", format(Sys.Date(), "%Y%m%d"), ".csv")
      },
      content = function(file) {
        shiny::req(rv$data)
        table <- cbind(
          feature_id = rownames(rv$data$assay),
          as.data.frame(rv$data$assay, check.names = FALSE)
        )
        utils::write.csv(table, file, row.names = FALSE, na = "")
      }
    )
  })
}

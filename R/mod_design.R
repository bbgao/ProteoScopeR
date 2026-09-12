# =============================================================================
# File: mod_design.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for metadata, designs, contrasts, and diagnostics.
# =============================================================================

# ProteoScopeR Experimental Design module revision: 2026-07-25-group-first
# UI order is intentionally: group ordering, then sample ordering.
mod_design_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::downloadButton(ns("download_metadata"), "Download current metadata (.csv)"),
      shiny::fileInput(
        ns("metadata_file"), "Upload edited metadata to replace current metadata",
        accept = c(".csv", ".tsv", ".txt")
      ),
      shiny::helpText("The uploaded file must contain exactly one unique row for every assay sample."),
      shiny::actionButton(ns("reset_metadata"), "Reset metadata"),
      shiny::hr(),
      shiny::uiOutput(ns("design_controls")),
      shiny::textAreaInput(
        ns("custom_formula"), "Custom formula",
        value = "~ 0 + group", rows = 2,
        placeholder = "~ 0 + group + batch + age"
      ),
      shiny::textAreaInput(
        ns("contrasts"), "Contrasts (one per line)",
        value = "", rows = 5,
        placeholder = "Treatment-Control"
      ),
      shiny::helpText(
        "Editable formats: AvsB, A vs B, A-B, or A - B. ",
        "Automatic contrasts use each later ordered group minus each earlier ordered group."
      ),
      shiny::actionButton(ns("reset_contrasts"), "Reset to ordered pairwise contrasts"),
      shiny::numericInput(ns("effect_size"), "Power-warning |log2FC|", value = 1, min = 0.1, step = 0.1),
      shiny::numericInput(ns("alpha"), "Power-warning alpha", value = 0.05, min = 0.001, max = 0.2, step = 0.01),
      shiny::actionButton(ns("build"), "Build and diagnose design", class = "btn-primary"),
      shiny::hr(),
      shiny::h5("Drag groups to analysis order"),
      shiny::helpText("Uses the selected primary group and keeps the current within-group sample order."),
      shiny::uiOutput(ns("group_order_ui")),
      shiny::actionButton(ns("reset_group_order"), "Reset group order"),
      shiny::hr(),
      shiny::h5("Drag samples to analysis order"),
      shiny::uiOutput(ns("sample_order_ui")),
      shiny::actionButton(ns("reset_order"), "Reset sample order")
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel(
          "Metadata editor",
          shiny::p("Double-click cells for individual edits, or update several samples together below. Factor labels are case-sensitive."),
          shiny::fluidRow(
            shiny::column(
              width = 6,
              shiny::wellPanel(
                shiny::h4("Add or delete metadata columns"),
                shiny::uiOutput(ns("metadata_column_editor_ui"))
              )
            ),
            shiny::column(
              width = 6,
              shiny::wellPanel(
                shiny::h4("Bulk edit selected samples"),
                shiny::uiOutput(ns("bulk_editor_ui")),
                shiny::uiOutput(ns("bulk_value_ui")),
                shiny::actionButton(ns("apply_bulk_edit"), "Apply to selected samples", class = "btn-primary")
              )
            )
          ),
          DT::DTOutput(ns("metadata_table"))
        ),
        shiny::tabPanel(
          "Syntax preview",
          shiny::h4("Fixed-effects formula"), shiny::verbatimTextOutput(ns("formula_preview")),
          shiny::h4("Mixed-effects formula"), shiny::verbatimTextOutput(ns("mixed_formula_preview")),
          shiny::h4("Design coefficients"), shiny::verbatimTextOutput(ns("coefficient_preview"))
        ),
        shiny::tabPanel("Design matrix", DT::DTOutput(ns("design_matrix"))),
        shiny::tabPanel("Contrast matrix", DT::DTOutput(ns("contrast_matrix"))),
        shiny::tabPanel("Diagnostics", DT::DTOutput(ns("diagnostics"))),
        shiny::tabPanel(
          "Replication and power",
          shiny::verbatimTextOutput(ns("power_summary")),
          shiny::plotOutput(ns("replicate_plot"), height = 420)
        ),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("Experimental design: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Confirm one metadata row per assay sample. Edit cells, bulk-update selected samples, or upload a complete replacement table."),
              shiny::tags$li("Choose the design type, primary group, subject field when paired or repeated, and relevant covariates."),
              shiny::tags$li("Order groups before generating contrasts; the direction is later group minus earlier group."),
              shiny::tags$li("Review the fixed and mixed formula previews and edit contrasts when scientific questions require custom comparisons."),
              shiny::tags$li("Click Build and diagnose design, then resolve every error in Diagnostics before modeling.")
            ),
            shiny::h4("Interpretation notes"),
            shiny::tags$ul(
              shiny::tags$li("A rank-deficient or non-estimable design must not be used for differential analysis."),
              shiny::tags$li("Repeated subject IDs are expected only for paired or repeated-measures designs."),
              shiny::tags$li("Power values are planning warnings based on assumptions, not guarantees.")
            )
          )
        )
      )
    )
  )
}

mod_design_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    display_table <- function(data, ...) {
      ps_datatable(
        data,
        digits = rv$display_digits %||% 3L,
        ...
      )
    }
    metadata <- shiny::reactiveVal(NULL)
    metadata_key <- shiny::reactiveVal(NULL)
    original_order <- shiny::reactiveVal(character())
    control_version <- shiny::reactiveVal(0L)
    order_version <- shiny::reactiveVal(0L)
    group_order_version <- shiny::reactiveVal(0L)
    group_order <- shiny::reactiveVal(character())
    last_auto_contrast_text <- shiny::reactiveVal("")
    contrasts_follow_order <- shiny::reactiveVal(TRUE)

    refresh_group_order <- function(data, group_var = NULL) {
      group_var <- group_var %||% shiny::isolate(input$group_var) %||% "group"
      levels <- ps_metadata_group_levels(data, group_var)
      group_order(levels)
      group_order_version(group_order_version() + 1L)
    }

    initialize_metadata <- function(force = FALSE) {
      if (is.null(rv$data)) return()
      key <- paste(
        rv$data$provenance$created %||% "unknown",
        paste(sort(colnames(rv$data$assay)), collapse = "\r"),
        paste(rv$data$source$md5 %||% "generated", collapse = ";"),
        sep = "\r"
      )
      if (!force && identical(key, metadata_key())) return()
      metadata(rv$data$sample_data)
      metadata_key(key)
      original_order(colnames(rv$data$assay))
      control_version(control_version() + 1L)
      order_version(order_version() + 1L)
      refresh_group_order(rv$data$sample_data, "group")
    }

    shiny::observeEvent(rv$data, initialize_metadata(FALSE), ignoreInit = FALSE)

    shiny::observeEvent(input$reset_metadata, {
      shiny::req(rv$data)
      metadata(rv$data$sample_data)
      control_version(control_version() + 1L)
      order_version(order_version() + 1L)
      refresh_group_order(rv$data$sample_data)
    })

    shiny::observeEvent(input$metadata_file, {
      shiny::req(input$metadata_file, rv$data)
      imported <- tryCatch(
        ps_read_tabular(input$metadata_file$datapath, input$metadata_file$name),
        error = function(e) e
      )
      if (inherits(imported, "error")) {
        shiny::showNotification(conditionMessage(imported), type = "error")
        return()
      }
      replacement <- tryCatch(
        ps_replace_sample_metadata(imported, colnames(rv$data$assay)),
        error = function(e) e
      )
      if (inherits(replacement, "error")) {
        shiny::showNotification(conditionMessage(replacement), type = "error", duration = 10)
        return()
      }
      metadata(replacement)
      control_version(control_version() + 1L)
      order_version(order_version() + 1L)
      refresh_group_order(replacement)
      shiny::showNotification(
        "Current metadata was replaced and aligned to the assay samples.",
        type = "message"
      )
    })

    output$download_metadata <- shiny::downloadHandler(
      filename = function() {
        paste0("ProteoScopeR_sample_metadata_", format(Sys.Date(), "%Y%m%d"), ".csv")
      },
      content = function(file) {
        data <- metadata()
        shiny::req(data)
        utils::write.csv(data, file, row.names = FALSE, na = "")
      }
    )

    output$design_controls <- shiny::renderUI({
      control_version()
      data <- shiny::isolate(metadata())
      if (is.null(data)) return(shiny::helpText("Import data first."))
      variables <- setdiff(names(data), c("sample_id", "reference"))
      categorical <- variables[vapply(data[variables], function(x) {
        !is.numeric(x) || length(unique(x[!is.na(x)])) <= 12L
      }, logical(1))]
      if (length(categorical) == 0L) {
        return(shiny::helpText(
          "Add or upload at least one categorical metadata column for the primary group."
        ))
      }
      selected_group <- shiny::isolate(input$group_var)
      if (is.null(selected_group) || selected_group %notin% categorical) {
        selected_group <- if ("group" %in% categorical) "group" else categorical[1L]
      }
      selected_subject <- shiny::isolate(input$subject_var)
      if (is.null(selected_subject) || selected_subject %notin% categorical) {
        selected_subject <- if ("subject" %in% categorical) "subject" else categorical[1L]
      }
      selected_fixed <- intersect(
        shiny::isolate(input$fixed_effects) %||% character(),
        variables
      )
      shiny::tagList(
        shiny::selectInput(
          ns("design_type"), "Design type",
          choices = c(
            "Independent groups" = "independent", "Paired / blocked" = "paired",
            "Repeated measures" = "repeated", "Factorial / interactions" = "factorial",
            "Custom formula" = "custom"
          ), selected = "independent"
        ),
        shiny::selectInput(
          ns("group_var"), "Primary group", choices = categorical,
          selected = selected_group
        ),
        shiny::selectInput(
          ns("subject_var"), "Subject / pairing ID", choices = categorical,
          selected = selected_subject
        ),
        shiny::selectizeInput(
          ns("fixed_effects"), "Additional fixed effects", choices = variables,
          selected = selected_fixed, multiple = TRUE,
          options = list(plugins = list("remove_button"))
        ),
        shiny::selectizeInput(
          ns("interactions"), "Interaction variables", choices = variables,
          selected = character(), multiple = TRUE,
          options = list(plugins = list("remove_button"))
        ),
        shiny::selectizeInput(
          ns("covariates"), "Covariates", choices = variables,
          selected = character(), multiple = TRUE,
          options = list(plugins = list("remove_button"))
        )
      )
    })

    output$metadata_column_editor_ui <- shiny::renderUI({
      control_version()
      data <- shiny::isolate(metadata())
      if (is.null(data)) return(NULL)
      deletable <- setdiff(names(data), "sample_id")
      shiny::tagList(
        shiny::fluidRow(
          shiny::column(
            4,
            shiny::textInput(ns("new_metadata_column"), "New column name")
          ),
          shiny::column(
            3,
            shiny::selectInput(
              ns("new_metadata_type"), "Column type",
              choices = c("Text" = "character", "Numeric" = "numeric", "Yes / No" = "logical")
            )
          ),
          shiny::column(
            3,
            shiny::textInput(ns("new_metadata_default"), "Default value", value = "")
          ),
          shiny::column(
            2,
            shiny::br(),
            shiny::actionButton(ns("add_metadata_column"), "Add column")
          )
        ),
        shiny::fluidRow(
          shiny::column(
            10,
            shiny::selectizeInput(
              ns("delete_metadata_columns"), "Delete columns",
              choices = deletable, selected = character(), multiple = TRUE,
              options = list(
                plugins = list("remove_button"),
                placeholder = "Select one or more columns"
              )
            )
          ),
          shiny::column(
            2,
            shiny::br(),
            shiny::actionButton(ns("delete_metadata_columns_button"), "Delete selected")
          )
        ),
        shiny::helpText("sample_id is protected. Uploaded custom columns are retained and can be edited or deleted here.")
      )
    })

    shiny::observeEvent(input$add_metadata_column, {
      data <- metadata()
      updated <- tryCatch(
        ps_add_metadata_column(
          data,
          input$new_metadata_column,
          input$new_metadata_type,
          input$new_metadata_default
        ),
        error = function(e) e
      )
      if (inherits(updated, "error")) {
        shiny::showNotification(conditionMessage(updated), type = "error", duration = 8)
        return()
      }
      added <- attr(updated, "added_column", exact = TRUE)
      metadata(updated)
      control_version(control_version() + 1L)
      shiny::showNotification(paste0("Added metadata column: ", added, "."), type = "message")
    })

    shiny::observeEvent(input$delete_metadata_columns_button, {
      data <- metadata()
      deleted <- input$delete_metadata_columns %||% character()
      updated <- tryCatch(
        ps_delete_metadata_columns(data, deleted),
        error = function(e) e
      )
      if (inherits(updated, "error")) {
        shiny::showNotification(conditionMessage(updated), type = "error", duration = 8)
        return()
      }
      metadata(updated)
      control_version(control_version() + 1L)
      refresh_group_order(updated)
      shiny::showNotification(
        paste0("Deleted metadata column(s): ", paste(deleted, collapse = ", "), "."),
        type = "message"
      )
    })

    tentative_design <- shiny::reactive({
      data <- metadata()
      shiny::req(data, input$design_type, input$group_var, input$subject_var)
      active_group_order <- group_order()
      if (setequal(
        active_group_order,
        ps_metadata_group_levels(data, input$group_var)
      )) {
        attr(data, "group_order") <- active_group_order
        attr(data, "group_order_var") <- input$group_var
      }
      tryCatch(
        build_design(
          data,
          design_type = input$design_type,
          group_var = input$group_var,
          fixed_effects = input$fixed_effects %||% character(),
          interactions = input$interactions %||% character(),
          covariates = input$covariates %||% character(),
          subject_var = input$subject_var,
          custom_formula = input$custom_formula
        ),
        error = function(e) e
      )
    })

    output$formula_preview <- shiny::renderText({
      value <- tentative_design()
      if (inherits(value, "error")) conditionMessage(value) else value$fixed_formula_text
    })
    output$mixed_formula_preview <- shiny::renderText({
      value <- tentative_design()
      if (inherits(value, "error")) conditionMessage(value) else value$mixed_formula_text
    })
    output$coefficient_preview <- shiny::renderText({
      value <- tentative_design()
      if (inherits(value, "error")) conditionMessage(value) else paste(colnames(value$matrix), collapse = "\n")
    })

    output$metadata_table <- DT::renderDT({
      data <- metadata()
      shiny::req(data)
      display_table(
        data, rownames = FALSE, editable = list(target = "cell", disable = list(columns = 0)),
        options = list(scrollX = TRUE, pageLength = 15)
      )
    })
    metadata_proxy <- DT::dataTableProxy(ns("metadata_table"))
    shiny::observeEvent(input$metadata_table_cell_edit, {
      data <- metadata()
      info <- input$metadata_table_cell_edit
      data <- DT::editData(data, info, proxy = metadata_proxy, rownames = FALSE, resetPaging = FALSE)
      edited_column <- names(data)[as.integer(info$col) + 1L]
      metadata(data)
      if (identical(edited_column, input$group_var)) {
        refresh_group_order(data, input$group_var)
      }
    })

    output$bulk_editor_ui <- shiny::renderUI({
      control_version()
      data <- shiny::isolate(metadata())
      if (is.null(data)) return(NULL)
      fields <- setdiff(names(data), "sample_id")
      if (length(fields) == 0L) {
        return(shiny::helpText("Add a metadata column before using bulk editing."))
      }
      selected_field <- shiny::isolate(input$bulk_field)
      if (is.null(selected_field) || selected_field %notin% fields) {
        selected_field <- if ("group" %in% fields) "group" else fields[1L]
      }
      shiny::tagList(
        shiny::selectizeInput(
          ns("bulk_samples"), "Samples",
          choices = as.character(data$sample_id), selected = character(),
          multiple = TRUE,
          options = list(
            plugins = list("remove_button"),
            placeholder = "Select one or more samples"
          )
        ),
        shiny::selectInput(
          ns("bulk_field"), "Metadata field",
          choices = fields, selected = selected_field
        )
      )
    })

    output$bulk_value_ui <- shiny::renderUI({
      data <- metadata()
      shiny::req(data, input$bulk_field)
      field <- input$bulk_field
      if (field %notin% names(data)) return(NULL)
      if (is.numeric(data[[field]]) || identical(field, "dose")) {
        return(shiny::numericInput(ns("bulk_value"), "New value", value = 0))
      }
      if (is.logical(data[[field]]) || identical(field, "reference")) {
        return(shiny::selectInput(
          ns("bulk_value"), "New value",
          choices = c("No" = "FALSE", "Yes" = "TRUE")
        ))
      }
      choices <- if (field %in% names(data)) {
        unique(as.character(data[[field]]))
      } else {
        character()
      }
      choices <- choices[!is.na(choices) & nzchar(trimws(choices))]
      selected <- if (length(choices) > 0L) choices[1L] else ""
      shiny::selectizeInput(
        ns("bulk_value"), "New value",
        choices = choices, selected = selected,
        options = list(create = TRUE, persist = FALSE)
      )
    })

    shiny::observeEvent(input$apply_bulk_edit, {
      data <- metadata()
      updated <- tryCatch(
        ps_bulk_update_metadata(
          data, input$bulk_samples %||% character(),
          input$bulk_field, input$bulk_value
        ),
        error = function(e) e
      )
      if (inherits(updated, "error")) {
        shiny::showNotification(conditionMessage(updated), type = "error", duration = 8)
        return()
      }
      metadata(updated)
      if (identical(input$bulk_field, input$group_var)) {
        refresh_group_order(updated, input$group_var)
      }
      shiny::showNotification(
        paste0(
          "Updated ", length(unique(input$bulk_samples)), " sample(s): ",
          input$bulk_field, " = ", as.character(input$bulk_value), "."
        ),
        type = "message"
      )
    })

    extract_order <- function(x) {
      if (is.null(x)) return(NULL)
      if (is.data.frame(x) && "text" %in% names(x)) return(as.character(x$text))
      if (is.atomic(x)) return(as.character(x))
      character()
    }

    output$sample_order_ui <- shiny::renderUI({
      order_version()
      data <- shiny::isolate(metadata())
      if (is.null(data)) return(NULL)
      shinyjqui::orderInput(
        inputId = ns("sample_rank"),
        label = NULL,
        items = as.character(data$sample_id),
        width = "100%",
        item_class = "success"
      )
    })

    shiny::observeEvent(input$sample_rank, {
      order <- extract_order(input$sample_rank)
      data <- metadata()
      if (is.null(order) || is.null(data)) return()
      order <- order[order %in% data$sample_id]
      if (length(order) == nrow(data) && !identical(order, as.character(data$sample_id))) {
        data <- data[match(order, data$sample_id), , drop = FALSE]
        rownames(data) <- data$sample_id
        metadata(data)
      }
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$reset_order, {
      shiny::req(rv$data)
      data <- metadata()
      original <- original_order()
      data <- data[match(original, data$sample_id), , drop = FALSE]
      rownames(data) <- data$sample_id
      metadata(data)
      order_version(order_version() + 1L)
    })

    shiny::observeEvent(input$group_var, {
      data <- shiny::isolate(metadata())
      if (!is.null(data)) refresh_group_order(data, input$group_var)
    }, ignoreInit = TRUE)

    output$group_order_ui <- shiny::renderUI({
      group_order_version()
      levels <- shiny::isolate(group_order())
      if (length(levels) == 0L) return(shiny::helpText("No groups are available."))
      shinyjqui::orderInput(
        inputId = ns("group_rank"),
        label = NULL,
        items = levels,
        width = "100%",
        item_class = "info"
      )
    })

    shiny::observeEvent(input$group_rank, {
      order <- extract_order(input$group_rank)
      data <- metadata()
      group_var <- input$group_var
      if (is.null(data) || is.null(group_var) || length(order) == 0L) return()
      current <- group_order()
      if (!setequal(order, current) || identical(order, current)) return()
      updated <- tryCatch(
        ps_order_metadata_by_groups(data, group_var, order),
        error = function(e) e
      )
      if (inherits(updated, "error")) {
        shiny::showNotification(conditionMessage(updated), type = "error")
        return()
      }
      group_order(order)
      metadata(updated)
      order_version(order_version() + 1L)
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$reset_group_order, {
      data <- metadata()
      shiny::req(data, input$group_var)
      original <- rv$data$sample_data
      levels <- ps_metadata_group_levels(original, input$group_var)
      if (!setequal(levels, ps_metadata_group_levels(data, input$group_var))) {
        levels <- ps_metadata_group_levels(data, input$group_var)
      }
      updated <- ps_order_metadata_by_groups(data, input$group_var, levels)
      group_order(levels)
      metadata(updated)
      group_order_version(group_order_version() + 1L)
      order_version(order_version() + 1L)
    })

    normalize_contrast_text <- function(text) {
      paste(trimws(unlist(strsplit(text %||% "", "[\r\n]+"))), collapse = "\n")
    }

    sync_default_contrasts <- function(force = FALSE) {
      generated <- ps_default_contrast_strings(group_order())
      new_text <- paste(generated, collapse = "\n")
      current <- shiny::isolate(input$contrasts) %||% ""
      previous_auto <- last_auto_contrast_text()
      should_update <- isTRUE(force) ||
        isTRUE(contrasts_follow_order()) ||
        !nzchar(trimws(current)) ||
        identical(tolower(trimws(current)), "pairwise") ||
        identical(normalize_contrast_text(current), normalize_contrast_text(previous_auto))
      last_auto_contrast_text(new_text)
      if (should_update) {
        contrasts_follow_order(TRUE)
        shiny::updateTextAreaInput(session, "contrasts", value = new_text)
      }
    }

    shiny::observeEvent(group_order(), {
      sync_default_contrasts(FALSE)
    }, ignoreInit = FALSE)

    shiny::observeEvent(input$contrasts, {
      is_auto <- identical(
        normalize_contrast_text(input$contrasts),
        normalize_contrast_text(last_auto_contrast_text())
      )
      contrasts_follow_order(is_auto)
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$reset_contrasts, {
      contrasts_follow_order(TRUE)
      sync_default_contrasts(TRUE)
    })

    parse_contrasts <- function(text, ordered_groups) {
      lines <- trimws(unlist(strsplit(text %||% "", "[\r\n]+")))
      lines <- lines[nzchar(lines)]
      if (length(lines) == 0L) ps_default_contrast_strings(ordered_groups) else lines
    }

    shiny::observeEvent(input$build, {
      design <- tentative_design()
      if (inherits(design, "error")) {
        shiny::showNotification(conditionMessage(design), type = "error", duration = 10)
        return()
      }
      contrast_strings <- parse_contrasts(input$contrasts, group_order())
      contrasts <- tryCatch(build_contrast_matrix(contrast_strings, design), error = function(e) e)
      if (inherits(contrasts, "error")) {
        shiny::showNotification(conditionMessage(contrasts), type = "error", duration = 10)
        return()
      }
      assay <- analysis_assay(rv$data)[, design$sample_data$sample_id, drop = FALSE]
      diagnostics <- diagnose_design(
        design, assay = assay, effect_size = input$effect_size,
        alpha = input$alpha, contrasts = contrasts
      )
      design$contrast_strings <- contrast_strings
      design$contrasts <- contrasts
      design$diagnostics <- diagnostics
      rv$design <- design

      object <- rv$data
      object$sample_data <- design$sample_data
      object$assay <- object$assay[, design$sample_data$sample_id, drop = FALSE]
      object <- ps_add_event(object, "experimental_design_built", list(
        formula = design$fixed_formula_text,
        contrasts = contrast_strings,
        diagnostics_ok = diagnostics$ok
      ))
      rv$data <- object
      rv$active_matrix <- analysis_assay(object)
      rv$filtering <- NULL
      rv$normalization <- NULL
      rv$missing <- NULL
      rv$differential <- NULL
      rv$analysis_events <- list()
      shiny::showNotification(
        if (diagnostics$ok) {
          "Design built; all blocking diagnostics passed. Downstream preprocessing state was reset."
        } else {
          "Design built with errors or warnings. Downstream preprocessing state was reset; review Diagnostics before modeling."
        },
        type = if (diagnostics$ok) "message" else "warning", duration = 10
      )
    })

    output$design_matrix <- DT::renderDT({
      shiny::req(rv$design)
      table <- cbind(sample_id = rownames(rv$design$matrix), as.data.frame(rv$design$matrix, check.names = FALSE))
      display_table(table, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 20))
    })
    output$contrast_matrix <- DT::renderDT({
      shiny::req(rv$design)
      table <- cbind(coefficient = rownames(rv$design$contrasts), as.data.frame(rv$design$contrasts, check.names = FALSE))
      display_table(table, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 20))
    })
    output$diagnostics <- DT::renderDT({
      shiny::req(rv$design)
      display_table(rv$design$diagnostics$report, rownames = FALSE, options = list(scrollX = TRUE, pageLength = 20))
    })
    output$power_summary <- shiny::renderText({
      shiny::req(rv$design)
      metrics <- rv$design$diagnostics$metrics
      paste0(
        "Formula: ", rv$design$fixed_formula_text, "\n",
        "Samples: ", metrics$samples, "\n",
        "Coefficients: ", metrics$coefficients, "\n",
        "Residual degrees of freedom: ", metrics$residual_df, "\n",
        "Approximate screening power: ",
        if (is.finite(metrics$approximate_power)) {
          ps_format_decimal(
            100 * metrics$approximate_power,
            digits = rv$display_digits %||% 3L,
            suffix = "%"
          )
        } else {
          "not estimable"
        },
        "\nAssumed median feature SD: ",
        ps_format_decimal(
          metrics$assumed_within_sd,
          digits = rv$display_digits %||% 3L,
          na_label = "not estimable"
        ),
        "\n\nThis is an unadjusted two-group screening approximation, not a formal power analysis for the full model."
      )
    })
    output$replicate_plot <- shiny::renderPlot({
      shiny::req(rv$design)
      counts <- as.data.frame(rv$design$diagnostics$metrics$replicate_counts)
      names(counts) <- c("group", "samples")
      ggplot2::ggplot(counts, ggplot2::aes(x = group, y = samples, fill = group)) +
        ggplot2::geom_col(show.legend = FALSE) +
        ggplot2::geom_hline(yintercept = 3, linetype = 2, color = "#A23B72") +
        ggplot2::labs(x = NULL, y = "Biological samples") +
        ggplot2::theme_minimal(base_size = 12)
    })
  })
}

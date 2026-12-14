# =============================================================================
# File: mod_ai_workflow.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Shiny module for controlled AI review and scientist approval.
# =============================================================================

ps_empty_ai_decisions <- function() {
  data.frame(
    decision = character(),
    pass1_value = character(),
    ai_recommendation = character(),
    final_value = character(),
    status = character(),
    evidence = character(),
    ai_confidence = character(),
    scientist_rationale = character(),
    stringsAsFactors = FALSE
  )
}

ps_ai_decision_label <- function(decision) {
  if (startsWith(decision, "sample:")) {
    return(paste("Sample", sub("^sample:", "", decision)))
  }
  labels <- c(
    normalization_method = "Normalization method",
    missing_data_method = "Missing-data method",
    differential_engines = "Differential-analysis engines"
  )
  if (decision %in% names(labels)) unname(labels[[decision]]) else gsub("_", " ", decision)
}

ps_ai_split_engines <- function(value) {
  value <- as.character(value %||% "")
  ps_character_vector(strsplit(value, ",", fixed = TRUE)[[1L]])
}

ps_ai_decision_card <- function(ns, row, index, candidates = list()) {
  decision <- as.character(row$decision[1L])
  is_sample <- startsWith(decision, "sample:")
  allowed <- ps_ai_allowed_methods()
  final_control <- if (identical(decision, "normalization_method")) {
    shiny::selectInput(
      ns(paste0("decision_value_", index)),
      "Scientist-selected value",
      choices = candidates$normalization %||% allowed$normalization,
      selected = as.character(row$final_value[1L])
    )
  } else if (identical(decision, "missing_data_method")) {
    shiny::selectInput(
      ns(paste0("decision_value_", index)),
      "Scientist-selected value",
      choices = candidates$missing_data %||% allowed$missing_data,
      selected = as.character(row$final_value[1L])
    )
  } else if (identical(decision, "differential_engines")) {
    shiny::selectizeInput(
      ns(paste0("decision_value_", index)),
      "Scientist-selected engines",
      choices = candidates$differential %||% allowed$differential,
      selected = ps_ai_split_engines(row$final_value[1L]),
      multiple = TRUE,
      options = list(plugins = list("remove_button"))
    )
  } else if (is_sample) {
    shiny::selectInput(
      ns(paste0("decision_value_", index)),
      "Scientist-selected value",
      choices = c("Retain" = "retain", "Exclude" = "exclude"),
      selected = as.character(row$final_value[1L])
    )
  } else {
    shiny::textInput(
      ns(paste0("decision_value_", index)),
      "Scientist-selected value",
      value = as.character(row$final_value[1L])
    )
  }

  evidence <- as.character(row$evidence[1L])
  if (!nzchar(trimws(evidence))) evidence <- "No supporting evidence was supplied."
  confidence <- ps_scalar_character(row$ai_confidence[1L], "not specified")
  shiny::tags$div(
    class = "card mb-3",
    shiny::tags$div(
      class = "card-header",
      shiny::tags$strong(ps_ai_decision_label(decision))
    ),
    shiny::tags$div(
      class = "card-body",
      shiny::fluidRow(
        shiny::column(
          4,
          shiny::tags$p(
            shiny::tags$strong("Pass 1: "),
            as.character(row$pass1_value[1L])
          )
        ),
        shiny::column(
          8,
          shiny::tags$p(
            shiny::tags$strong("AI recommendation: "),
            as.character(row$ai_recommendation[1L])
          )
        )
      ),
      final_control,
      shiny::textAreaInput(ns(paste0("decision_rationale_", index)),
        "Scientist rationale (required for changes and flagged samples)",
        value = ps_scalar_character(row$scientist_rationale[1L]), rows = 2L),
      shiny::tags$details(
        shiny::tags$summary(paste("Show AI evidence; confidence:", confidence)),
        shiny::tags$p(class = "mt-2", evidence)
      )
    )
  )
}

ps_ai_rows_from_response <- function(response, rv) {
  rec <- response$recommendations %||% list()
  rows <- data.frame(
    decision = c(
      "normalization_method",
      "missing_data_method",
      "differential_engines"
    ),
    pass1_value = c(
      rv$normalization$selected_method %||% "none",
      rv$missing$selected_method %||% "none",
      paste(rv$differential$engines %||% character(), collapse = ",")
    ),
    ai_recommendation = c(
      rec$normalization_method %||% "",
      rec$missing_data_method %||% "",
      paste(rec$differential_engines %||% character(), collapse = ",")
    ),
    stringsAsFactors = FALSE
  )
  has_ai <- nzchar(trimws(rows$ai_recommendation))
  rows$final_value <- ifelse(has_ai, rows$ai_recommendation, rows$pass1_value)
  rows$status <- ifelse(has_ai, "accepted", "manual")
  rows$evidence <- c(
    rec$normalization_evidence %||% "",
    rec$missing_data_evidence %||% "",
    rec$differential_evidence %||% ""
  )
  rows$ai_confidence <- ""
  rows$scientist_rationale <- ""

  flags <- response$flagged_samples %||% list()
  if (is.list(flags) && length(flags)) {
    flag_rows <- lapply(flags, function(flag) {
      data.frame(
        decision = paste0("sample:", ps_scalar_character(flag$sample_id)),
        pass1_value = "retain",
        ai_recommendation = ps_scalar_character(flag$action, "investigate"),
        final_value = "retain",
        status = "retained",
        evidence = paste(ps_character_vector(flag$evidence), collapse = "; "),
        ai_confidence = ps_scalar_character(flag$confidence),
        scientist_rationale = "",
        stringsAsFactors = FALSE
      )
    })
    rows <- ps_bind_rows(c(list(rows), flag_rows))
  }
  rows
}

ps_ai_collect_decisions <- function(input, decisions) {
  out <- decisions
  if (!nrow(out)) return(out)
  for (i in seq_len(nrow(out))) {
    decision <- as.character(out$decision[i])
    selected <- input[[paste0("decision_value_", i)]]
    if (identical(decision, "differential_engines")) {
      selected <- paste(ps_character_vector(selected), collapse = ",")
    } else {
      selected <- ps_scalar_character(selected, as.character(out$final_value[i]))
    }
    ai_value <- as.character(out$ai_recommendation[i])
    out$final_value[i] <- selected
    out$status[i] <- if (startsWith(decision, "sample:")) {
      if (identical(selected, "retain")) {
        "retained"
      } else if (identical(ai_value, "exclude")) {
        "accepted"
      } else {
        "modified"
      }
    } else if (!nzchar(trimws(ai_value))) {
      "manual"
    } else if (identical(selected, ai_value)) {
      "accepted"
    } else {
      "modified"
    }
    out$scientist_rationale[i] <- ps_scalar_character(
      input[[paste0("decision_rationale_", i)]],
      ps_scalar_character(out$scientist_rationale[i]))
  }
  out
}

ps_validate_scientist_decisions <- function(decisions) {
  errors <- character()
  allowed <- ps_ai_allowed_methods()
  if (!is.data.frame(decisions) || !nrow(decisions)) {
    return(list(
      valid = FALSE,
      errors = "No AI recommendations are available for approval."
    ))
  }
  allowed_status <- c("accepted", "modified", "rejected", "manual", "retained")
  for (i in seq_len(nrow(decisions))) {
    decision <- as.character(decisions$decision[i])
    status <- as.character(decisions$status[i])
    final_value <- as.character(decisions$final_value[i])
    ai_value <- as.character(decisions$ai_recommendation[i])
    label <- ps_ai_decision_label(decision)
    if ((startsWith(decision, "sample:") || status %in% c("modified", "rejected")) &&
        !nzchar(ps_scalar_character(decisions$scientist_rationale[i]))) {
      errors <- c(errors, paste0(label, ": enter the scientist's reason for this decision."))
    }

    if (status %notin% allowed_status) {
      errors <- c(errors, paste0(label, ": invalid decision status."))
      next
    }
    if (identical(status, "retained") && !startsWith(decision, "sample:")) {
      errors <- c(errors, paste0(label, ": retained is valid only for sample decisions."))
    }
    if (status %in% c("modified", "manual") && !nzchar(final_value)) {
      errors <- c(errors, paste0(label, ": select a final value."))
    }
    if (identical(status, "modified") && identical(final_value, ai_value)) {
      errors <- c(
        errors,
        paste0(
          label,
          ": the modified value matches the AI recommendation; use accepted instead."
        )
      )
    }

    if (identical(decision, "normalization_method") &&
        final_value %notin% allowed$normalization) {
      errors <- c(errors, paste0(label, ": unsupported normalization method."))
    }
    if (identical(decision, "missing_data_method") &&
        final_value %notin% allowed$missing_data) {
      errors <- c(errors, paste0(label, ": unsupported missing-data method."))
    }
    if (identical(decision, "differential_engines")) {
      engines <- ps_ai_split_engines(final_value)
      if (!length(engines) || length(setdiff(engines, allowed$differential))) {
        errors <- c(errors, paste0(label, ": select at least one supported engine."))
      }
    }
    if (startsWith(decision, "sample:") &&
        final_value %notin% c("retain", "exclude")) {
      errors <- c(errors, paste0(label, ": invalid sample action."))
    }
    if (startsWith(decision, "sample:") && identical(final_value, "exclude") &&
        !nzchar(trimws(as.character(decisions$evidence[i])))) {
      errors <- c(
        errors,
        paste0(
          label,
          ": exclusion requires supporting AI evidence."
        )
      )
    }
  }
  list(valid = !length(errors), errors = unique(errors))
}

ps_ai_existing_audit <- function(workflow) {
  decisions <- workflow$decisions
  final <- workflow$final_config
  if (!is.data.frame(decisions) || !nrow(decisions) || !is.list(final)) {
    return(ps_empty_ai_decisions())
  }
  audit <- decisions
  audit$locked_at <- ps_scalar_character(final$locked_at)
  audit$config_checksum_md5 <- ps_scalar_character(final$lock_checksum_md5)
  audit
}

mod_ai_workflow_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::sidebarLayout(
    shiny::sidebarPanel(
      width = 3,
      shiny::fileInput(
        ns("config_file"),
        "Import configuration",
        accept = c(".yaml", ".yml", ".json")
      ),
      shiny::actionButton(
        ns("apply_config"),
        "Validate and stage configuration",
        class = "btn-primary"
      ),
      shiny::downloadButton(ns("download_config"), "Download current configuration"),
      shiny::hr(),
      shiny::selectInput(
        ns("package_size"),
        "AI package size",
        c("Compact" = "compact", "Standard" = "standard", "Full" = "full"),
        "standard"
      ),
      shiny::checkboxInput(ns("redact"), "Pseudonymize sample labels and minimize metadata", TRUE),
      shiny::helpText("Both AI exports use this setting. Review every file before external transfer: group labels, selected covariates, quantitative values and free text can still be sensitive. This is not anonymization."),
      shiny::helpText("Analysis runs on the machine hosting Shiny. Opening a hosted app sends imported data to that server. AI downloads are created there. External AI providers receive files only when you upload them yourself. Review ZIPs can contain group labels, feature IDs, QC, covariates and, depending on export, intensities or differential results. Inspect contents before sharing. Schema checks validate structure. The scientist reviews the scientific claims."),
      shiny::downloadButton(ns("review_package"), "Export Pass 1 AI package"),
      shiny::hr(),
      shiny::fileInput(
        ns("ai_response"),
        "Import AI recommendation (validated automatically)",
        accept = c(".json", ".yaml", ".yml")
      ),
      shiny::actionButton(ns("validate_ai"), "Validate AI response"),
      shiny::actionButton(ns("save_decisions"), "Save scientist-selected values"),
      shiny::actionButton(
        ns("lock_config"),
        "Lock approved Pass 2 configuration",
        class = "btn-success"
      ),
      shiny::actionButton(ns("run_final"), "Run approved analysis", class = "btn-primary"),
      shiny::helpText("After locking, run the approved analysis to calculate Pass 2 results. Final downloads use that completed run."),
      shiny::downloadButton(ns("final_package"), "Export final interpretation package")
    ),
    shiny::mainPanel(
      width = 9,
      shiny::tabsetPanel(
        shiny::tabPanel(
          "Workflow state",
          shiny::uiOutput(ns("state")),
          DT::DTOutput(ns("state_table"))
        ),
        shiny::tabPanel(
          "Configuration validation",
          shiny::verbatimTextOutput(ns("config_validation"))
        ),
        shiny::tabPanel(
          "Scientist approval",
          shiny::uiOutput(ns("approval_guidance")),
          shiny::uiOutput(ns("approval_status")),
          shiny::uiOutput(ns("decision_cards")),
          shiny::verbatimTextOutput(ns("approval_validation"))
        ),
        shiny::tabPanel(
          "Audit trail",
          shiny::uiOutput(ns("audit_summary")),
          DT::DTOutput(ns("audit"))
        ),
        shiny::tabPanel(
          "Help",
          shiny::div(
            class = "p-3",
            shiny::h3("AI-assisted workflow: how to use this module"),
            shiny::tags$ol(
              shiny::tags$li("Complete deterministic Pass 1 analysis steps before requesting interpretation."),
              shiny::tags$li("Export an AI review package at the appropriate size; enable label redaction when sample identifiers should not be shared."),
              shiny::tags$li("Import the structured AI response and validate it against the package schema."),
              shiny::tags$li("Review each AI recommendation and choose the scientist-selected value."),
              shiny::tags$li("Lock the reviewed Pass 2 configuration, click Run approved analysis, then export the final interpretation package.")
            ),
            shiny::h4("Governance notes"),
            shiny::tags$ul(
              shiny::tags$li("AI recommendations do not execute statistical calculations or silently modify the analysis."),
              shiny::tags$li("Outlier suggestions require scientist approval; samples are not automatically excluded."),
              shiny::tags$li("Checksums and the audit trail link recommendations to the exact reviewed data and configuration.")
            )
          )
        )
      )
    )
  )
}

mod_ai_workflow_server <- function(id, rv) {
  shiny::moduleServer(id, function(input, output, session) {
    existing_workflow <- shiny::isolate(rv$ai_workflow %||% list())
    staged <- shiny::reactiveVal(NULL)
    validation <- shiny::reactiveVal(NULL)
    ai <- shiny::reactiveVal(existing_workflow$recommendations)
    decisions <- shiny::reactiveVal(
      existing_workflow$decisions %||% ps_empty_ai_decisions()
    )
    approval_check <- shiny::reactiveVal(NULL)
    audit_log <- shiny::reactiveVal(ps_ai_existing_audit(existing_workflow))
    ai_import_status <- shiny::reactiveVal(list(
      type = "none",
      message = "No AI recommendation has been imported. Manual approval is available."
    ))

    current_config <- function() {
      ps_config_from_state(
        rv$data,
        rv$design %||% list(),
        rv$filtering %||% list(),
        rv$normalization %||% list(),
        rv$missing %||% list(),
        rv$differential %||% list(),
        rv$display_digits %||% 3L
      )
    }

    is_locked <- shiny::reactive({
      isTRUE((rv$ai_workflow %||% list())$final_config$locked)
    })

    shiny::observeEvent(rv$data, {
      if (is_locked()) return()
      staged(NULL)
      validation(NULL)
      audit_log(ps_empty_ai_decisions())
      ai(NULL)
      decisions(ps_ai_rows_from_response(list(), rv))
      approval_check(NULL)
      ai_import_status(list(
        type = "none",
        message = paste(
          "No AI recommendation has been imported for the current data.",
          "Manual scientist-approval controls are shown below."
        )
      ))
    }, ignoreInit = FALSE)

    shiny::observeEvent(input$apply_config, {
      shiny::req(rv$data)
      cfg <- tryCatch(if (!is.null(input$config_file)) {
        import_proteoscope_config(input$config_file$datapath, rv$data)
      } else {
        current_config()
      }, error = function(error) error)
      if (inherits(cfg, "error")) {
        shiny::showNotification(conditionMessage(cfg), type = "error", duration = NULL)
        return()
      }
      check <- validate_proteoscope_config(cfg, rv$data)
      validation(check)
      if (check$valid) {
        staged(cfg)
        rv$ai_workflow$state <- "configuration_validated"
        shiny::showNotification("Configuration validated and staged.", type = "message")
      } else {
        shiny::showNotification(
          paste(check$errors, collapse = "; "),
          type = "error",
          duration = NULL
        )
      }
    })

    output$download_config <- shiny::downloadHandler(
      filename = function() paste0("proteoscope_config_v", ps_proteoscope_version(), ".yaml"),
      content = function(file) {
        shiny::req(rv$data)
        export_proteoscope_config(staged() %||% current_config(), file)
      }
    )

    output$review_package <- shiny::downloadHandler(
      filename = function() {
        paste0("ProteoScopeR_AI_review_", format(Sys.Date(), "%Y%m%d"), ".zip")
      },
      content = function(file) {
        shiny::req(rv$data)
        cfg <- staged() %||% current_config()
        export_ai_review_package(
          rv$data,
          cfg,
          rv$design %||% list(),
          rv$filtering %||% list(),
          rv$normalization %||% list(),
          rv$missing %||% list(),
          rv$differential %||% list(),
          file,
          input$package_size,
          input$redact
        )
        rv$ai_workflow$state <- "ai_package_exported"
      }
    )

    process_ai_response <- function() {
      shiny::req(input$ai_response, rv$data)
      if (is_locked()) {
        shiny::showNotification(
          paste(
            "The Pass 2 configuration is already locked.",
            "Start a new project session to review another AI response."
          ),
          type = "warning",
          duration = NULL
        )
        return(invisible(FALSE))
      }
      response <- tryCatch(
        import_ai_recommendations(input$ai_response$datapath, rv$data, current_config()),
        error = function(error) error
      )
      if (inherits(response, "error")) {
        message <- conditionMessage(response)
        ai_import_status(list(type = "error", message = message))
        shiny::showNotification(message, type = "error", duration = NULL)
        return(invisible(FALSE))
      }
      check <- attr(response, "validation")
      if (!check$valid) {
        message <- paste(check$errors, collapse = "; ")
        ai_import_status(list(type = "error", message = message))
        shiny::showNotification(
          message,
          type = "error",
          duration = NULL
        )
        return(invisible(FALSE))
      }
      if (length(check$warnings)) shiny::showNotification(
        paste(check$warnings, collapse = "\n"), type = "warning", duration = NULL)
      ai(response)
      decisions(ps_ai_rows_from_response(response, rv))
      approval_check(NULL)
      ai_import_status(list(
        type = "success",
        message = paste(
          "AI recommendations validated.",
          "Review the preselected values and change any value you do not agree with."
        )
      ))
      rv$ai_workflow$state <- "ai_recommendation_imported"
      shiny::showNotification(
        "AI recommendations imported. Scientist-selected values default to the AI recommendations.",
        type = "message"
      )
      invisible(TRUE)
    }

    shiny::observeEvent(input$ai_response, {
      process_ai_response()
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$validate_ai, {
      process_ai_response()
    })

    output$approval_guidance <- shiny::renderUI({
      if (is_locked()) {
        return(shiny::tags$div(
          class = "alert alert-success",
          paste(
            "The scientist-approved configuration is locked.",
            "Open Audit trail to review the immutable record."
          )
        ))
      }
      shiny::tags$div(
        class = "alert alert-info",
        shiny::tags$strong("AI recommendations are advisory."),
        shiny::tags$br(),
        paste(
          "Scientist-selected values default to the AI recommendations.",
          "Change any value you do not agree with and record your reason. Flagged samples default to retention; exclusions require an explicit scientist decision."
        )
      )
    })

    output$approval_status <- shiny::renderUI({
      if (is.null(rv$data)) {
        return(shiny::tags$div(
          class = "alert alert-warning",
          "Load or simulate data before making scientist-approval decisions."
        ))
      }
      status <- ai_import_status()
      css_class <- switch(
        ps_scalar_character(status$type, "none"),
        success = "alert alert-success",
        error = "alert alert-danger",
        "alert alert-secondary"
      )
      shiny::tags$div(
        class = css_class,
        ps_scalar_character(status$message, "Approval status is unavailable.")
      )
    })

    output$decision_cards <- shiny::renderUI({
      rows <- decisions()
      if (!nrow(rows)) {
        return(shiny::tags$p(
          class = "text-muted",
          paste(
            "Load or simulate data to initialize the scientist-approval controls.",
            "An AI response is optional for manual approval."
          )
        ))
      }
      if (is_locked()) {
        return(shiny::tags$p(
          class = "text-muted",
          "Open the Audit trail tab to review the locked decisions."
        ))
      }
      candidate_choices <- list(
        normalization = unique(c(
          ps_candidate_methods(
            rv$normalization %||% list(),
            rv$normalization$selected_method %||% "none"
          ),
          as.character(rows$ai_recommendation[rows$decision == "normalization_method"])
        )),
        missing_data = unique(c(
          ps_candidate_methods(
            rv$missing %||% list(),
            rv$missing$selected_method %||% "none"
          ),
          as.character(rows$ai_recommendation[rows$decision == "missing_data_method"])
        )),
        differential = unique(c(
          ps_character_vector(rv$differential$engines),
          ps_ai_split_engines(
            rows$ai_recommendation[rows$decision == "differential_engines"]
          )
        ))
      )
      shiny::tagList(lapply(seq_len(nrow(rows)), function(i) {
        ps_ai_decision_card(
          session$ns,
          rows[i, , drop = FALSE],
          i,
          candidate_choices
        )
      }))
    })

    shiny::observeEvent(input$save_decisions, {
      if (is_locked()) {
        shiny::showNotification(
          "The approved configuration is locked and cannot be edited.",
          type = "warning"
        )
        return()
      }
      updated <- ps_ai_collect_decisions(input, decisions())
      check <- ps_validate_scientist_decisions(updated)
      approval_check(check)
      decisions(updated)
      if (check$valid) {
        shiny::showNotification(
          "Scientist-selected values saved and ready to lock.",
          type = "message"
        )
      } else {
        shiny::showNotification(
          paste(check$errors, collapse = "; "),
          type = "warning",
          duration = NULL
        )
      }
    })

    output$approval_validation <- shiny::renderPrint({
      check <- approval_check()
      if (is.null(check)) {
        cat("No scientist-selected values have been saved yet.\n")
      } else if (check$valid) {
        cat("All scientist-selected values are valid.\n")
      } else {
        cat(paste(check$errors, collapse = "\n"), "\n")
      }
    })

    shiny::observeEvent(input$lock_config, {
      shiny::req(staged() %||% current_config())
      if (is_locked()) {
        shiny::showNotification(
          "The Pass 2 configuration is already locked.",
          type = "warning"
        )
        return()
      }
      updated <- ps_ai_collect_decisions(input, decisions())
      check <- ps_validate_scientist_decisions(updated)
      approval_check(check)
      decisions(updated)
      if (!check$valid) {
        shiny::showNotification(
          paste(check$errors, collapse = "; "),
          type = "error",
          duration = NULL
        )
        return()
      }

      provenance <- ai()$model_provenance %||% list()
      for (field in c("provider", "model", "version", "generated_at", "settings")) {
        updated[[paste0("ai_", field)]] <- ps_scalar_character(provenance[[field]], "not recorded")
      }
      updated$ai_review_id <- ps_scalar_character(ai()$review_id, "not recorded")
      updated$decided_at <- format(Sys.time(), tz = "UTC", usetz = TRUE)
      final <- tryCatch(
        lock_final_config(staged() %||% current_config(), updated),
        error = function(error) error
      )
      if (inherits(final, "error")) {
        shiny::showNotification(
          conditionMessage(final),
          type = "error",
          duration = NULL
        )
        return()
      }

      audit <- updated
      audit$locked_at <- final$locked_at
      audit$config_checksum_md5 <- final$lock_checksum_md5
      audit_log(audit)
      rv$ai_workflow <- list(
        state = "scientist_approval_complete",
        recommendations = ai(),
        screening = list(normalization = rv$normalization$comparison$metrics,
          missing = rv$missing$comparison$metrics),
        decisions = updated,
        final_config = final
      )
      rv$analysis_events <- c(
        rv$analysis_events %||% list(),
        list(list(
          time = format(Sys.time(), tz = "UTC", usetz = TRUE),
          action = "AI workflow configuration locked",
          details = list(checksum = final$lock_checksum_md5)
        ))
      )
      shiny::showNotification(
        paste(
          "Scientist decisions locked.",
          "Pass 2 will use only the approved final values."
        ),
        type = "message"
      )
    })

    shiny::observeEvent(input$run_final, {
      shiny::req(rv$data, rv$ai_workflow$final_config)
      value <- tryCatch(shiny::withProgress(message = "Running approved analysis", value = 0.1, {
        run_final_analysis(rv$data, rv$ai_workflow$final_config)
      }), error = function(error) error)
      if (inherits(value, "error")) {
        shiny::showNotification(conditionMessage(value), type = "error", duration = NULL)
        return()
      }
      value$differential$screening <- rv$ai_workflow$screening
      rv$ai_workflow$final_analysis <- value
      rv$ai_workflow$state <- "final_analysis_complete"
      rv$analysis_events <- c(rv$analysis_events %||% list(), list(ps_event(
        "approved_analysis_completed", value$differential$execution)))
      shiny::showNotification("Approved analysis completed. Final interpretation and reproducible downloads now use this run.", type = "message")
    })

    output$final_package <- shiny::downloadHandler(
      filename = function() {
        paste0(
          "ProteoScopeR_AI_interpretation_",
          format(Sys.Date(), "%Y%m%d"),
          ".zip"
        )
      },
      content = function(file) {
        shiny::req(rv$ai_workflow$final_config)
        state <- rv$ai_workflow$final_analysis
        if (is.null(state) || !ps_final_state_current(state, rv$data, rv$ai_workflow$final_config)) {
          stop("Run the approved analysis for the current data before exporting.", call. = FALSE)
        }
        export_ai_interpretation_package(
          rv$data, rv$ai_workflow$final_config, state$differential, file,
          redact_sample_labels = isTRUE(input$redact)
        )
        rv$ai_workflow$state <- "final_interpretation_package_exported"
      }
    )

    output$config_validation <- shiny::renderPrint({
      check <- validation()
      if (is.null(check)) {
        cat("No imported configuration has been validated.\n")
      } else {
        print(check)
      }
    })

    states <- c(
      "data_imported",
      "configuration_validated",
      "screening_complete",
      "ai_package_exported",
      "ai_recommendation_imported",
      "scientist_approval_complete",
      "final_analysis_complete",
      "final_interpretation_package_exported"
    )

    output$state <- shiny::renderUI({
      shiny::tags$div(
        class = "alert alert-info",
        shiny::tags$strong("Current state: "),
        gsub("_", " ", rv$ai_workflow$state %||% "data_imported")
      )
    })

    output$state_table <- DT::renderDT({
      current <- match(rv$ai_workflow$state %||% "data_imported", states)
      DT::datatable(
        data.frame(
          step = seq_along(states),
          state = gsub("_", " ", states),
          complete = seq_along(states) <= current
        ),
        rownames = FALSE,
        selection = "none",
        options = list(dom = "t")
      )
    })

    output$audit_summary <- shiny::renderUI({
      log <- audit_log()
      if (!nrow(log)) {
        return(shiny::tags$div(
          class = "alert alert-secondary",
          paste(
            "No immutable audit record exists yet.",
            "Complete Scientist approval and lock the Pass 2 configuration."
          )
        ))
      }
      shiny::tags$div(
        class = "alert alert-success",
        shiny::tags$strong("Locked scientist decision record"),
        shiny::tags$br(),
        paste("Locked at:", unique(log$locked_at)[1L]),
        shiny::tags$br(),
        paste("Configuration checksum:", unique(log$config_checksum_md5)[1L])
      )
    })

    output$audit <- DT::renderDT({
      DT::datatable(
        audit_log(),
        rownames = FALSE,
        selection = "none",
        escape = TRUE,
        options = list(scrollX = TRUE, pageLength = 10)
      )
    })
  })
}

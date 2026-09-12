# Export-only pseudonymization. Analysis data and native execution locks are untouched.
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.

ps_ai_sample_map <- function(data) {
  ids <- colnames(data$assay)
  prefix <- "sample_"
  while (any(paste0(prefix, sprintf("%03d", seq_along(ids))) %in% ids)) prefix <- paste0("ps_", prefix)
  map <- stats::setNames(paste0(prefix, sprintf("%03d", seq_along(ids))), ids)
  metadata <- data$sample_data[match(ids, data$sample_data$sample_id), , drop = FALSE]
  aliases <- names(metadata)[tolower(names(metadata)) %in%
    c("sample", "sampleid", "colname", "shortname", "original_sample_id")]
  for (column in aliases) {
    values <- as.character(metadata[[column]])
    ok <- !is.na(values) & nzchar(values) & !duplicated(values) & !values %in% names(map)
    map <- c(map, stats::setNames(unname(map[ids[ok]]), values[ok]))
  }
  map
}

ps_ai_redact_text <- function(x, map) {
  if (!is.character(x)) return(x)
  # Longer identifiers first avoids replacing pmCNV1 inside pmCNV10.
  keys <- names(map)[order(nchar(names(map)), decreasing = TRUE)]
  for (key in keys[nzchar(keys)]) {
    exact <- !is.na(x) & x == key
    x[exact] <- unname(map[[key]])
    # Numeric aliases are only replaced as complete values, never inside metrics.
    if (!grepl("^[0-9.]+$", key)) {
      for (i in which(!is.na(x))) {
        positions <- gregexpr(key, x[i], fixed = TRUE)[[1L]]
        for (pos in rev(positions[positions > 0L])) {
          end <- pos + nchar(key) - 1L
          before <- if (pos > 1L) substr(x[i], pos - 1L, pos - 1L) else ""
          after <- substr(x[i], end + 1L, end + 1L)
          if (!grepl("[[:alnum:]_]", before) && !grepl("[[:alnum:]_]", after)) {
            x[i] <- paste0(if (pos > 1L) substr(x[i], 1L, pos - 1L) else "",
              unname(map[[key]]), substr(x[i], end + 1L, nchar(x[i])))
          }
        }
      }
    }
  }
  x
}

ps_ai_redact_object <- function(x, map, field = "") {
  sensitive <- c("sample_id", "sample_order", "reference_samples", "samples",
    "decision", "evidence", "scientist_rationale", "message")
  if (is.character(x) && field %in% sensitive) return(ps_ai_redact_text(x, map))
  if (is.list(x)) {
    for (i in seq_along(x)) {
      child_field <- if (is.null(names(x))) field else names(x)[i]
      x[i] <- list(ps_ai_redact_object(x[[i]], map, child_field))
    }
    return(x)
  }
  x
}

ps_ai_minimize_sample_table <- function(table, data, config, map) {
  variables <- tryCatch(all.vars(stats::as.formula(config$design$formula)),
    error = function(e) character())
  keep <- unique(c("sample_id", config$design$group_variable, variables))
  drop <- setdiff(names(data$sample_data), keep)
  table <- table[, setdiff(names(table), drop), drop = FALSE]
  subject <- ps_scalar_character(config$design$subject_variable)
  if (nzchar(subject) && subject %in% names(table)) {
    original <- unique(as.character(data$sample_data[[subject]]))
    subject_map <- stats::setNames(sprintf("subject_%03d", seq_along(original)), original)
    table[[subject]] <- unname(subject_map[as.character(table[[subject]])])
  }
  for (column in intersect(c("sample_id", "sample", "sampleid"), names(table))) {
    values <- as.character(table[[column]])
    mapped <- unname(map[values]); values[!is.na(mapped)] <- mapped[!is.na(mapped)]
    table[[column]] <- values
  }
  table
}

ps_ai_redact_directory <- function(directory, data, config) {
  map <- ps_ai_sample_map(data)
  sample_tables <- c("sample_qc.csv", "outlier_evidence.csv", "missingness_summary.csv", "final_sample_qc.csv")
  for (path in list.files(directory, full.names = TRUE)) {
    ext <- tolower(tools::file_ext(path))
    if (ext == "csv") {
      table <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
      if (basename(path) %in% sample_tables) table <- ps_ai_minimize_sample_table(table, data, config, map)
      for (column in intersect(c("sample_id", "sample", "sampleid", "decision", "evidence",
          "scientist_rationale", "message", "issue"), names(table))) {
        table[[column]] <- ps_ai_redact_text(table[[column]], map)
      }
      mapped_names <- unname(map[names(table)])
      names(table)[!is.na(mapped_names)] <- mapped_names[!is.na(mapped_names)]
      ps_write_bundle_csv(table, path)
    } else if (ext %in% c("json", "yaml", "yml")) {
      value <- if (ext == "json") jsonlite::read_json(path, simplifyVector = FALSE) else yaml::read_yaml(path, eval.expr = FALSE)
      value <- ps_ai_redact_object(value, map)
      if (basename(path) %in% c("config_used.yaml", "approved_final_config.json")) {
        value$input$filename <- "withheld in external review copy"
        value$export_copy <- list(pseudonymized = TRUE, executable = FALSE,
          original_lock_checksum_md5 = value$lock_checksum_md5)
        value$lock_checksum_md5 <- NULL
        value$locked <- FALSE
      }
      if (ext == "json") ps_write_json(value, path) else yaml::write_yaml(value, path)
    } else if (ext %in% c("md", "txt")) {
      writeLines(ps_ai_redact_text(readLines(path, warn = FALSE), map), path)
    }
  }
  manifest_path <- file.path(directory, "analysis_manifest.json")
  manifest <- jsonlite::read_json(manifest_path, simplifyVector = FALSE)
  config_path <- file.path(directory, if (file.exists(file.path(directory, "config_used.yaml")))
    "config_used.yaml" else "approved_final_config.json")
  manifest$config_checksum_md5 <- ps_file_md5(config_path)
  manifest$config_checksum_type <- "file_md5"
  manifest$privacy <- list(pseudonymized = TRUE, extra_sample_metadata_omitted = TRUE,
    anonymized = FALSE, note = "Inspect all files before external transfer. Selected covariates, group labels, assay values and narrative evidence may remain sensitive.")
  ps_write_json(manifest, manifest_path)
  writeLines(c("# External sharing notice", "",
    "Sample labels are pseudonymized and unused sample metadata columns are omitted.",
    "This is not anonymization. Group labels, model covariates, assay values and free text can still identify individuals.",
    "Inspect every file and follow consent, ethics and institutional policies before external transfer.",
    "Configuration files here are non-executable review copies. Original locks and analysis data remain in the native reproducibility bundle.",
    "No pseudonym-to-original mapping is included in this archive."),
    file.path(directory, "PRIVACY.md"))
  invisible(directory)
}

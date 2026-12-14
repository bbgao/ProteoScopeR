# =============================================================================
# File: import.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Platform-aware input parsing, cleaning, mapping, and conversion.
# =============================================================================

ps_read_tabular <- function(path, filename = basename(path)) {
  extension <- tolower(tools::file_ext(filename))
  if (extension %in% c("xlsx", "xls")) {
    ps_require("readxl", "Excel import")
    return(as.data.frame(readxl::read_excel(path), check.names = FALSE))
  }
  first_line <- readLines(path, n = 1L, warn = FALSE)
  separators <- c("\t", ",", ";")
  separator_counts <- vapply(
    separators,
    function(separator) {
      lengths(regmatches(first_line, gregexpr(separator, first_line, fixed = TRUE)))
    },
    integer(1)
  )
  separator <- if (max(separator_counts) > 0L) {
    separators[which.max(separator_counts)]
  } else if (identical(extension, "csv")) {
    ","
  } else {
    "\t"
  }
  utils::read.delim(
    path,
    sep = separator,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "\"",
    comment.char = "",
    na.strings = c("", "NA", "NaN", "null", "NULL", "#N/A")
  )
}

ps_normalized_columns <- function(columns) {
  out <- tolower(columns)
  out <- gsub("[^a-z0-9]+", ".", out)
  gsub("^\\.|\\.$", "", out)
}

ps_has_columns <- function(columns, required) {
  normalized <- ps_normalized_columns(columns)
  all(ps_normalized_columns(required) %in% normalized)
}

ps_detect_intensity_columns <- function(data, format = "generic_matrix") {
  columns <- names(data)
  lower <- tolower(columns)
  numeric_like <- vapply(data, ps_is_numeric_like, logical(1))

  pattern_sets <- switch(
    format,
    maxquant_proteingroups = c(
      "^lfq intensity[ .]", "^intensity[ .]", "^ibaq[ .]",
      "^reporter intensity corrected[ .]", "^reporter intensity[ .]"
    ),
    maxquant_peptides = c(
      "^intensity[ .]", "^lfq intensity[ .]", "^reporter intensity corrected[ .]"
    ),
    maxquant_phosphosites = c(
      "^intensity[ .]", "^lfq intensity[ .]", "^reporter intensity corrected[ .]"
    ),
    fragpipe_ionquant = c(
      "maxlfq.*intensity", "^intensity[ _]", "^abundance[ _]", "^spectral count[ _]"
    ),
    proteome_discoverer = c("^abundance[: .]", "^normalized abundance[: .]", "^intensity[: .]"),
    tmt_reporter = c("reporter intensity", "^abundance[: .].*(126|127|128|129|130|131|132|133|134|135)", "^tmt[ ._-]"),
    c("^intensity[ ._-]", "^abundance[ ._-]", "^quantity[ ._-]", "^sample[ ._-]")
  )

  for (pattern in pattern_sets) {
    hit <- grep(pattern, lower, perl = TRUE)
    hit <- hit[numeric_like[hit]]
    if (length(hit) >= 2L) {
      return(columns[hit])
    }
  }

  excluded <- grepl(
    paste(
      c(
        "(^|[._ ])p[._ ]?value", "q[._ ]?value", "fdr", "score", "coverage",
        "peptide", "psm", "charge", "mass", "m[._/]?z", "retention", "length",
        "rank", "probability", "confidence", "count", "id$", "index$"
      ),
      collapse = "|"
    ),
    lower,
    perl = TRUE
  )
  columns[numeric_like & !excluded]
}

ps_suggest_mapping <- function(data, format, layout = NULL, level = NULL) {
  columns <- names(data)
  lower <- tolower(columns)
  normalized <- ps_normalized_columns(columns)
  find_exact <- function(values) {
    hit <- match(ps_normalized_columns(values), normalized, nomatch = 0L)
    hit <- hit[hit > 0L]
    if (length(hit) == 0L) NULL else columns[hit[1L]]
  }
  find_pattern <- function(patterns) ps_match_column(columns, patterns)

  mapping <- list(
    layout = layout %||% "wide",
    level = level %||% "protein",
    feature_id = NULL,
    protein_id = NULL,
    peptide_id = NULL,
    sample_id = NULL,
    intensity = NULL,
    intensity_columns = character(),
    contaminant = NULL,
    decoy = NULL,
    gene = NULL,
    description = NULL,
    extra_feature_columns = character()
  )

  mapping$contaminant <- find_exact(c(
    "Potential contaminant", "Contaminant", "Is Contaminant", "CON__"
  ))
  mapping$decoy <- find_exact(c("Reverse", "Decoy", "Is Decoy", "IsDecoy"))
  mapping$gene <- find_exact(c("Gene names", "Genes", "Gene", "Gene Symbol"))
  mapping$description <- find_exact(c(
    "Protein names", "Protein Descriptions", "Description", "Master Protein Descriptions"
  ))

  if (format == "maxquant_proteingroups") {
    mapping$feature_id <- find_exact(c("Majority protein IDs", "Protein IDs", "id"))
    mapping$protein_id <- mapping$feature_id
    mapping$intensity_columns <- ps_detect_intensity_columns(data, format)
  } else if (format == "maxquant_peptides") {
    mapping$feature_id <- find_exact(c("Modified sequence", "Sequence", "id"))
    mapping$peptide_id <- mapping$feature_id
    mapping$protein_id <- find_exact(c("Leading razor protein", "Proteins", "Protein"))
    mapping$intensity_columns <- ps_detect_intensity_columns(data, format)
  } else if (format == "maxquant_phosphosites") {
    mapping$feature_id <- find_exact(c("id", "Modified sequence", "Sequence window"))
    mapping$peptide_id <- find_exact(c("Modified sequence", "Sequence"))
    mapping$protein_id <- find_exact(c("Protein", "Proteins", "Leading proteins"))
    mapping$intensity_columns <- ps_detect_intensity_columns(data, format)
  } else if (format == "diann") {
    mapping$feature_id <- if (identical(level, "precursor")) {
      find_exact(c("Precursor.Id", "Modified.Sequence", "Stripped.Sequence", "Protein.Group"))
    } else {
      find_exact(c("Protein.Group", "Protein.Ids", "Precursor.Id"))
    }
    mapping$protein_id <- find_exact(c("Protein.Group", "Protein.Ids"))
    mapping$peptide_id <- find_exact(c("Precursor.Id", "Modified.Sequence", "Stripped.Sequence"))
    mapping$sample_id <- find_exact(c("Run", "File.Name", "R.FileName"))
    mapping$intensity <- find_exact(c(
      "PG.MaxLFQ", "Precursor.Quantity", "PG.Quantity", "Quantity", "Intensity"
    ))
    mapping$layout <- if (is.null(mapping$sample_id)) "wide" else "long"
    if (mapping$layout == "wide") {
      mapping$intensity_columns <- ps_detect_intensity_columns(data, "generic_matrix")
    }
  } else if (format == "fragpipe_ionquant") {
    mapping$feature_id <- find_exact(c("Protein ID", "Protein", "Protein Group", "Protein.Ids"))
    mapping$protein_id <- mapping$feature_id
    mapping$sample_id <- find_exact(c("Run", "Experiment", "File.Name"))
    mapping$intensity <- find_exact(c("Intensity", "MaxLFQ Intensity", "Abundance"))
    mapping$layout <- if (!is.null(mapping$sample_id) && !is.null(mapping$intensity)) "long" else "wide"
    mapping$intensity_columns <- if (mapping$layout == "wide") {
      ps_detect_intensity_columns(data, format)
    } else character()
  } else if (format == "spectronaut") {
    mapping$feature_id <- if (identical(level, "precursor")) {
      find_exact(c("EG.PrecursorId", "PEP.StrippedSequence", "PG.ProteinGroups"))
    } else {
      find_exact(c("PG.ProteinGroups", "PG.ProteinAccessions", "EG.PrecursorId"))
    }
    mapping$protein_id <- find_exact(c("PG.ProteinGroups", "PG.ProteinAccessions"))
    mapping$peptide_id <- find_exact(c("EG.PrecursorId", "PEP.StrippedSequence"))
    mapping$sample_id <- find_exact(c("R.FileName", "Run", "File.Name"))
    mapping$intensity <- find_exact(c(
      "PG.Quantity", "FG.Quantity", "FG.MS2RawQuantity", "EG.TotalQuantity", "Intensity"
    ))
    mapping$layout <- "long"
  } else if (format == "proteome_discoverer") {
    mapping$feature_id <- find_exact(c(
      "Master Protein Accessions", "Protein Group Accessions", "Accession", "Protein Accessions"
    ))
    mapping$protein_id <- mapping$feature_id
    mapping$intensity_columns <- ps_detect_intensity_columns(data, format)
  } else if (format %in% c("skyline", "msstats")) {
    mapping$feature_id <- find_exact(c("ProteinName", "Protein Name", "PeptideSequence"))
    mapping$protein_id <- find_exact(c("ProteinName", "Protein Name"))
    mapping$peptide_id <- find_exact(c("PeptideSequence", "Peptide Modified Sequence"))
    mapping$sample_id <- find_exact(c("Run", "File.Name", "Replicate Name"))
    mapping$intensity <- find_exact(c("Intensity", "Area", "Total Area"))
    mapping$layout <- "long"
  } else if (format == "tmt_reporter") {
    mapping$feature_id <- find_exact(c(
      "Protein IDs", "Master Protein Accessions", "Protein", "Accession", "Sequence"
    ))
    mapping$protein_id <- mapping$feature_id
    mapping$intensity_columns <- ps_detect_intensity_columns(data, format)
  } else {
    mapping$feature_id <- if (identical(level, "peptide")) {
      find_pattern(c(
        "^modified[ ._-]?sequence$", "^peptide[ ._-]?(id|sequence)?$",
        "^sequence$", "^feature[ ._-]?id$", "^id$"
      ))
    } else {
      find_pattern(c(
        "^protein[ ._-]?(id|ids|group|accession)", "^accession$", "^feature[ ._-]?id$",
        "^gene[ ._-]?id$", "^id$", "^sequence$"
      ))
    }
    numeric_cols <- ps_detect_intensity_columns(data, "generic_matrix")
    likely_sample <- find_pattern(c("^sample[ ._-]?id$", "^run$", "^file[ ._-]?name$"))
    likely_intensity <- find_pattern(c("^intensity$", "^abundance$", "^quantity$", "^value$"))
    if (!is.null(likely_sample) && !is.null(likely_intensity)) {
      mapping$layout <- "long"
      mapping$sample_id <- likely_sample
      mapping$intensity <- likely_intensity
    } else {
      mapping$layout <- "wide"
      mapping$intensity_columns <- numeric_cols
    }
  }

  if (is.null(mapping$feature_id)) {
    non_numeric <- columns[!vapply(data, ps_is_numeric_like, logical(1))]
    mapping$feature_id <- non_numeric[1L] %||% columns[1L]
  }
  mapping
}

#' Detect a proteomics input format
#'
#' @param x A data frame or path to a tabular file.
#' @param filename Optional original filename.
#' @return A list containing format, confidence, evidence, and suggested mapping.
#' @export
detect_proteomics_format <- function(x, filename = NULL) {
  if (is.character(x) && length(x) == 1L && file.exists(x)) {
    filename <- filename %||% basename(x)
    extension <- tolower(tools::file_ext(filename))
    if (extension %in% c("rds", "rda", "rdata")) {
      return(list(
        format = "r_object", level = "unknown", layout = "object",
        confidence = 1, evidence = "R serialized object extension",
        mapping = NULL
      ))
    }
    x <- ps_read_tabular(x, filename)
  }
  if (!is.data.frame(x)) {
    stop("Format detection requires a data frame or file path.", call. = FALSE)
  }
  filename <- tolower(filename %||% "")
  columns <- names(x)
  normalized <- ps_normalized_columns(columns)
  has <- function(values) any(ps_normalized_columns(values) %in% normalized)
  has_all <- function(values) all(ps_normalized_columns(values) %in% normalized)

  format <- "generic_matrix"
  level <- if (has(c(
    "Peptide", "Peptide ID", "Peptide Sequence", "Modified Sequence", "Sequence"
  )) && !has(c("Protein IDs", "Majority protein IDs", "Master Protein Accessions"))) {
    "peptide"
  } else {
    "protein"
  }
  layout <- "wide"
  confidence <- 0.55
  evidence <- if (identical(level, "peptide")) {
    "A peptide/sequence identifier and several numeric columns suggest a generic peptide-by-sample matrix"
  } else {
    "Several numeric columns suggest a generic feature-by-sample matrix"
  }

  if (has_all(c("ProteinName", "Run", "Intensity")) &&
      has(c("Condition", "BioReplicate"))) {
    format <- "msstats"
    layout <- "long"
    confidence <- 0.99
    evidence <- "MSstats canonical ProteinName/Run/Intensity columns"
  } else if (grepl("phospho.*sty.*sites", filename) ||
             (has("Localization prob") && has(c("Amino acid", "Positions")))) {
    format <- "maxquant_phosphosites"
    level <- "site"
    confidence <- 0.98
    evidence <- "MaxQuant phosphosite filename or localization columns"
  } else if (grepl("proteingroups", filename) ||
             has_all(c("Protein IDs", "Majority protein IDs"))) {
    format <- "maxquant_proteingroups"
    confidence <- 0.99
    evidence <- "MaxQuant proteinGroups identifiers"
  } else if (grepl("(^|[/_.-])peptides([._-]|$)", filename) &&
             has(c("Sequence", "Modified sequence"))) {
    format <- "maxquant_peptides"
    level <- "peptide"
    confidence <- 0.96
    evidence <- "MaxQuant peptide filename and sequence columns"
  } else if (has("Protein.Group") &&
             (has(c("PG.MaxLFQ", "Precursor.Quantity", "Lib.PG.Q.Value", "Precursor.Id")) ||
              grepl("(^|[._-])(diann|dia-nn)([._-]|$)|report[._-](pg|pr)[._-]?matrix", filename))) {
    format <- "diann"
    level <- if (has("Precursor.Id") || grepl("report[._-]pr[._-]?matrix", filename)) {
      "precursor"
    } else {
      "protein"
    }
    layout <- if (has(c("Run", "File.Name"))) "long" else "wide"
    confidence <- 0.98
    evidence <- "DIA-NN protein-group/precursor fields"
  } else if (has_all(c("PG.ProteinGroups", "R.FileName")) &&
             has(c("FG.Quantity", "PG.Quantity", "EG.TotalQuantity", "FG.MS2RawQuantity"))) {
    format <- "spectronaut"
    level <- if (has(c("EG.PrecursorId", "PEP.StrippedSequence"))) "precursor" else "protein"
    layout <- "long"
    confidence <- 0.98
    evidence <- "Spectronaut report fields"
  } else if (has_all(c("MaxLFQ Intensity", "Protein ID")) ||
             grepl("combined[_ .-]?protein|ionquant|fragpipe", filename)) {
    format <- "fragpipe_ionquant"
    confidence <- 0.93
    evidence <- "FragPipe/IonQuant filename or MaxLFQ columns"
  } else if (has(c("Master Protein Accessions", "Protein Group Accessions")) ||
             (has("Accession") && any(grepl("^abundance[: .]", tolower(columns))))) {
    format <- "proteome_discoverer"
    confidence <- 0.94
    evidence <- "Proteome Discoverer accession and abundance columns"
  } else if (has_all(c("Protein Name", "Peptide Modified Sequence")) &&
             has(c("Replicate Name", "File Name")) && has("Area")) {
    format <- "skyline"
    level <- "peptide"
    layout <- "long"
    confidence <- 0.96
    evidence <- "Skyline protein, peptide, replicate, and area fields"
  } else if (sum(grepl(
    "reporter intensity|abundance[: .].*(126|127|128|129|130|131|132|133|134|135)",
    tolower(columns), perl = TRUE
  )) >= 4L) {
    format <- "tmt_reporter"
    confidence <- 0.95
    evidence <- "Multiple TMT reporter-ion channel columns"
  } else {
    likely_sample <- has(c("sample_id", "sample id", "Run", "File.Name"))
    likely_value <- has(c("Intensity", "Abundance", "Quantity", "Value"))
    if (likely_sample && likely_value) {
      format <- "generic_long"
      layout <- "long"
      confidence <- 0.7
      evidence <- "Feature, sample, and value columns suggest a generic long table"
    }
  }

  mapping <- ps_suggest_mapping(x, format, layout, level)
  list(
    format = format,
    level = level,
    layout = mapping$layout,
    confidence = confidence,
    evidence = evidence,
    mapping = mapping,
    dimensions = c(rows = nrow(x), columns = ncol(x))
  )
}

ps_first_feature_id <- function(x) {
  x <- as.character(x)
  vapply(x, function(value) {
    if (is.na(value) || !nzchar(trimws(value))) {
      return(NA_character_)
    }
    feature_id <- strsplit(value, ";", fixed = TRUE)[[1L]][1L]
    feature_id <- trimws(feature_id)
    if (grepl("|", feature_id, fixed = TRUE)) {
      parts <- strsplit(feature_id, "|", fixed = TRUE)[[1L]]
      if (length(parts) >= 2L && nzchar(trimws(parts[2L]))) {
        feature_id <- trimws(parts[2L])
      }
    }
    feature_id
  }, character(1))
}

ps_identifier_prefix <- function(source, prefix = NULL, fallback = "S") {
  prefix <- gsub("[^A-Za-z]+", "", as.character(prefix %||% ""))
  prefix <- prefix[!is.na(prefix) & nzchar(prefix)]
  if (length(prefix) > 0L) {
    return(substr(prefix, 1L, 1L))
  }
  source <- as.character(source %||% "")
  hit <- regexpr("[A-Za-z]", source, perl = TRUE)
  if (hit[1L] > 0L) {
    return(toupper(substr(source, hit[1L], hit[1L])))
  }
  fallback
}

ps_safe_identifiers <- function(x, source = x, prefix = NULL, fallback = "S",
                                unique = TRUE) {
  x <- trimws(as.character(x))
  source <- rep_len(as.character(source), length(x))
  out <- gsub("[^A-Za-z0-9]+", "", x, perl = TRUE)
  out[is.na(x) | !nzchar(out)] <- fallback
  starts_with_number <- grepl("^[0-9]", out)
  if (any(starts_with_number)) {
    prefixes <- vapply(
      source[starts_with_number],
      ps_identifier_prefix,
      character(1),
      prefix = prefix,
      fallback = fallback
    )
    out[starts_with_number] <- paste0(prefixes, out[starts_with_number])
  }
  if (isTRUE(unique)) make.unique(out, sep = "_") else out
}

ps_clean_sample_names <- function(columns, prefix = NULL) {
  columns <- as.character(columns)
  out <- columns
  out <- sub("^.*[/\\\\]", "", out, perl = TRUE)
  out <- sub("\\.(raw|d|wiff|mzml|mzxml)$", "", out, ignore.case = TRUE, perl = TRUE)
  patterns <- c(
    "^LFQ[ .]intensity[ .]", "^Intensity[ .]", "^iBAQ[ .]",
    "^Reporter[ .]intensity[ .]corrected[ .]", "^Reporter[ .]intensity[ .]",
    "^Normalized[ .]Abundance[: .]", "^Abundance[: .]", "^Quantity[ ._-]"
  )
  for (pattern in patterns) {
    out <- sub(pattern, "", out, ignore.case = TRUE, perl = TRUE)
  }
  suffix_patterns <- c(
    "[ ._-]maxlfq[ ._-]?intensity$", "[ ._-]lfq[ ._-]?intensity$",
    "[ ._-]normalized[ ._-]?intensity$", "[ ._-]intensity$",
    "[ ._-]abundance$", "[ ._-]quantity$", "[ ._-]area$"
  )
  for (pattern in suffix_patterns) {
    out <- sub(pattern, "", out, ignore.case = TRUE, perl = TRUE)
  }
  ps_safe_identifiers(out, source = columns, prefix = prefix, fallback = "S")
}

ps_metadata_match_key <- function(x) {
  tolower(gsub("[^A-Za-z0-9]+", "", trimws(as.character(x)), perl = TRUE))
}

ps_metadata_column <- function(data, candidates) {
  if (is.null(data)) return(NULL)
  normalized <- ps_normalized_columns(names(data))
  hit <- match(ps_normalized_columns(candidates), normalized, nomatch = 0L)
  hit <- hit[hit > 0L]
  if (length(hit) == 0L) NULL else names(data)[hit[1L]]
}

ps_metadata_quantitative_columns <- function(metadata, data_columns) {
  if (is.null(metadata)) return(character())
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE, check.names = FALSE)
  link_col <- ps_metadata_column(metadata, c(
    "ColName", "column_name", "column", "quantitative_column",
    "data_column", "raw_column"
  ))
  if (is.null(link_col)) return(character())
  requested <- as.character(metadata[[link_col]])
  requested <- requested[!is.na(requested) & nzchar(trimws(requested))]
  if (length(requested) == 0L) return(character())
  data_key <- ps_metadata_match_key(data_columns)
  requested_key <- ps_metadata_match_key(requested)
  ambiguous <- unique(data_key[duplicated(data_key)])
  if (any(requested_key %in% ambiguous)) {
    stop(
      "Metadata column names match multiple quantitative columns after name normalization.",
      call. = FALSE
    )
  }
  matched <- match(requested_key, data_key)
  if (anyNA(matched)) {
    stop(
      "Metadata ColName values were not found in the quantitative table: ",
      paste(requested[is.na(matched)], collapse = ", "),
      call. = FALSE
    )
  }
  unique(data_columns[matched])
}

ps_align_import_metadata <- function(metadata, source_names, generated_ids,
                                     prefix = NULL) {
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE, check.names = FALSE)
  names(metadata) <- trimws(names(metadata))
  source_names <- as.character(source_names)
  generated_ids <- as.character(generated_ids)
  if (length(source_names) != length(generated_ids)) {
    stop("Internal sample-name mapping is inconsistent.", call. = FALSE)
  }

  link_col <- ps_metadata_column(metadata, c(
    "ColName", "column_name", "column", "quantitative_column",
    "data_column", "raw_column"
  ))
  id_col <- ps_metadata_column(metadata, c(
    "sample_id", "sampleid", "ShortName", "SampleID", "Sample",
    "Run", "Label"
  ))
  if (!is.null(link_col)) {
    row_index <- match(
      ps_metadata_match_key(source_names),
      ps_metadata_match_key(metadata[[link_col]])
    )
  } else if (!is.null(id_col)) {
    metadata_ids <- ps_safe_identifiers(
      metadata[[id_col]], source = metadata[[id_col]], prefix = prefix,
      fallback = "S", unique = FALSE
    )
    row_index <- match(generated_ids, metadata_ids)
    if (anyNA(row_index)) {
      row_index <- match(
        ps_metadata_match_key(source_names),
        ps_metadata_match_key(metadata[[id_col]])
      )
    }
  } else {
    stop(
      "Sample metadata needs ColName or a sample identifier column such as ",
      "sample_id, sampleid, ShortName, SampleID, Sample, Run, or Label.",
      call. = FALSE
    )
  }
  if (anyNA(row_index)) {
    stop(
      "Sample metadata does not contain one matching row for every imported sample: ",
      paste(source_names[is.na(row_index)], collapse = ", "),
      call. = FALSE
    )
  }
  if (anyDuplicated(row_index)) {
    stop("Sample metadata matches more than one imported sample to the same row.", call. = FALSE)
  }
  aligned <- metadata[row_index, , drop = FALSE]

  raw_sample_ids <- if (!is.null(id_col)) aligned[[id_col]] else generated_ids
  sample_ids <- ps_safe_identifiers(
    raw_sample_ids,
    source = if (!is.null(link_col)) aligned[[link_col]] else source_names,
    prefix = prefix,
    fallback = "S"
  )
  if (anyDuplicated(sample_ids)) {
    stop("Sanitized sample IDs must be unique.", call. = FALSE)
  }

  canonical_aliases <- list(
    group = c("group", "Group", "Condition", "condition", "Class"),
    batch = c("batch", "Batch"),
    subject = c("subject", "Subject", "BioReplicate", "bioreplicate"),
    time = c("time", "Time", "Timepoint", "timepoint"),
    treatment = c("treatment", "Treatment"),
    age = c("age", "Age"),
    sex = c("sex", "Sex"),
    dose = c("dose", "Dose"),
    plex = c("plex", "Plex"),
    reference = c("reference", "Reference", "IsReference", "is_reference")
  )
  for (canonical in names(canonical_aliases)) {
    if (canonical %notin% names(aligned)) {
      alias <- ps_metadata_column(aligned, canonical_aliases[[canonical]])
      if (!is.null(alias)) aligned[[canonical]] <- aligned[[alias]]
    }
  }

  result <- default_sample_metadata(sample_ids)
  for (column in setdiff(names(aligned), c("sample_id", "sampleid"))) {
    result[[column]] <- aligned[[column]]
  }
  result$sample_id <- sample_ids
  if ("subject" %in% names(aligned)) {
    result$subject <- ps_safe_identifiers(
      aligned$subject, source = aligned$subject, prefix = prefix,
      fallback = "P", unique = FALSE
    )
  } else {
    result$subject <- sample_ids
  }
  result$original_sample_id <- as.character(raw_sample_ids)
  rownames(result) <- result$sample_id
  result
}

ps_apply_import_metadata <- function(object, metadata, prefix = NULL,
                                     source_names = colnames(object$assay)) {
  if (is.null(metadata)) return(object)
  generated_ids <- colnames(object$assay)
  sample_data <- ps_align_import_metadata(
    metadata, source_names = source_names, generated_ids = generated_ids,
    prefix = prefix
  )
  colnames(object$assay) <- sample_data$sample_id
  object$sample_data <- sample_data
  if (!is.null(object$raw_long) &&
      "ProteoScopeR_sample_id" %in% names(object$raw_long)) {
    old_ids <- generated_ids
    new_ids <- sample_data$sample_id
    object$raw_long$ProteoScopeR_sample_id <- new_ids[
      match(object$raw_long$ProteoScopeR_sample_id, old_ids)
    ]
  }
  if (!is.null(object$peptide_data$assay)) {
    peptide_assay <- as.matrix(object$peptide_data$assay)
    peptide_index <- match(colnames(peptide_assay), generated_ids)
    matched <- !is.na(peptide_index)
    colnames(peptide_assay)[matched] <- sample_data$sample_id[peptide_index[matched]]
    object$peptide_data$assay <- peptide_assay
  }
  validate_proteomics_data(object, stop_on_error = TRUE)
  ps_add_event(object, "sample_metadata_imported", list(
    samples = nrow(sample_data),
    columns = names(metadata)
  ))
}

ps_collapse_matrix <- function(mat, ids, method = "median") {
  method <- ps_check_choice(
    method,
    c("median", "mean", "max", "sum", "first", "make_unique"),
    "duplicate_method"
  )
  ids <- as.character(ids)
  ids[is.na(ids) | !nzchar(trimws(ids))] <- "unidentified"
  if (method == "make_unique") {
    rownames(mat) <- make.unique(ids)
    return(list(
      assay = mat,
      feature_id = rownames(mat),
      original_id = ids,
      duplicate_count = stats::ave(ids, ids, FUN = length)
    ))
  }
  if (!anyDuplicated(ids)) {
    rownames(mat) <- ids
    return(list(
      assay = mat,
      feature_id = ids,
      original_id = ids,
      duplicate_count = rep.int(1L, length(ids))
    ))
  }
  index <- split(seq_along(ids), factor(ids, levels = unique(ids)))
  aggregate_one <- switch(
    method,
    median = ps_safe_median,
    mean = ps_safe_mean,
    max = function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE),
    sum = function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE),
    first = function(x) x[1L]
  )
  collapsed <- t(vapply(index, function(rows) {
    apply(mat[rows, , drop = FALSE], 2L, aggregate_one)
  }, numeric(ncol(mat))))
  rownames(collapsed) <- names(index)
  colnames(collapsed) <- colnames(mat)
  list(
    assay = collapsed,
    feature_id = names(index),
    original_id = names(index),
    duplicate_count = lengths(index)
  )
}

ps_filter_rows <- function(data, mapping, filter_contaminants = TRUE, filter_decoys = TRUE) {
  keep <- rep(TRUE, nrow(data))
  reasons <- list(contaminants = 0L, decoys = 0L)
  feature_id <- as.character(data[[mapping$feature_id]])
  if (isTRUE(filter_contaminants)) {
    contaminant <- grepl("(^|[;|])CON__|contaminant", feature_id, ignore.case = TRUE)
    if (!is.null(mapping$contaminant) && mapping$contaminant %in% names(data)) {
      contaminant <- contaminant | ps_truthy(data[[mapping$contaminant]])
    }
    reasons$contaminants <- sum(contaminant, na.rm = TRUE)
    keep <- keep & !contaminant
  }
  if (isTRUE(filter_decoys)) {
    decoy <- grepl("(^|[;|])REV__|^DECOY_", feature_id, ignore.case = TRUE)
    if (!is.null(mapping$decoy) && mapping$decoy %in% names(data)) {
      decoy <- decoy | ps_truthy(data[[mapping$decoy]])
    }
    reasons$decoys <- sum(keep & decoy, na.rm = TRUE)
    keep <- keep & !decoy
  }
  list(data = data[keep, , drop = FALSE], keep = keep, removed = reasons)
}

#' Clean and canonicalize a proteomics table
#'
#' @param data Imported tabular data.
#' @param mapping Column mapping list, usually from `detect_proteomics_format()`.
#' @param format_info Detection result.
#' @param duplicate_method Method for duplicate feature identifiers.
#' @param filter_contaminants Remove flagged contaminants.
#' @param filter_decoys Remove flagged decoys.
#' @param transform `auto`, `log2`, or `none`.
#' @param sample_metadata Optional sample annotation data frame.
#' @param sample_id_prefix Optional prefix for generated sample identifiers.
#' @param zero_as_missing Interpret zero quantitative values as missing.
#' @return A `ProteoScopeData` object with an import validation report.
#' @export
clean_proteomics_data <- function(data,
                                  mapping,
                                  format_info = NULL,
                                  duplicate_method = "median",
                                  filter_contaminants = TRUE,
                                  filter_decoys = TRUE,
                                  transform = c("auto", "log2", "none"),
                                  sample_metadata = NULL,
                                  sample_id_prefix = NULL,
                                  zero_as_missing = TRUE) {
  transform <- match.arg(transform)
  data <- as.data.frame(data, check.names = FALSE, stringsAsFactors = FALSE)
  if (is.null(mapping$feature_id) || mapping$feature_id %notin% names(data)) {
    stop("Choose a valid feature-ID column in the mapping wizard.", call. = FALSE)
  }
  uploaded_feature_ids <- as.character(data[[mapping$feature_id]])
  missing_feature_ids <- sum(
    is.na(uploaded_feature_ids) | !nzchar(trimws(uploaded_feature_ids))
  )
  non_numeric_measurements <- 0L
  duplicate_sample_names <- 0L
  before_n <- nrow(data)
  filtered <- ps_filter_rows(
    data, mapping,
    filter_contaminants = filter_contaminants,
    filter_decoys = filter_decoys
  )
  data <- filtered$data
  raw_long <- NULL
  source_sample_names <- NULL

  if (identical(mapping$layout, "long")) {
    required <- c(mapping$feature_id, mapping$sample_id, mapping$intensity)
    if (any(vapply(required, is.null, logical(1))) || any(required %notin% names(data))) {
      stop("Long input requires feature ID, sample ID, and intensity columns.", call. = FALSE)
    }
    if (!is.null(sample_metadata)) {
      link_col <- ps_metadata_column(sample_metadata, c(
        "ColName", "column_name", "column", "quantitative_column",
        "data_column", "raw_column"
      ))
      if (!is.null(link_col)) {
        selected_runs <- ps_metadata_quantitative_columns(
          sample_metadata, unique(as.character(data[[mapping$sample_id]]))
        )
        data <- data[
          ps_metadata_match_key(data[[mapping$sample_id]]) %in%
            ps_metadata_match_key(selected_runs),
          ,
          drop = FALSE
        ]
      }
    }
    full_ids <- as.character(data[[mapping$feature_id]])
    ids <- if (isTRUE(mapping$preserve_feature_ids)) {
      full_ids
    } else {
      ps_first_feature_id(full_ids)
    }
    raw_samples <- as.character(data[[mapping$sample_id]])
    unique_raw_samples <- unique(raw_samples)
    unique_clean_samples <- ps_clean_sample_names(
      unique_raw_samples, prefix = sample_id_prefix
    )
    samples <- unique_clean_samples[match(raw_samples, unique_raw_samples)]
    raw_values <- data[[mapping$intensity]]
    values <- ps_numeric(raw_values)
    raw_text <- trimws(as.character(raw_values))
    provided <- !is.na(raw_values) & nzchar(raw_text) &
      raw_text %notin% c("NA", "NaN", "null", "NULL", "-", "#N/A")
    non_numeric_measurements <- sum(provided & !is.finite(values))
    valid <- !is.na(ids) & nzchar(trimws(ids)) &
      !is.na(raw_samples) & nzchar(trimws(raw_samples)) &
      !is.na(samples) & nzchar(trimws(samples))
    raw_long <- data[valid, , drop = FALSE]
    raw_long$ProteoScopeR_feature_id <- ids[valid]
    raw_long$ProteoScopeR_full_feature_id <- full_ids[valid]
    raw_long$ProteoScopeR_sample_id <- samples[valid]
    raw_long$ProteoScopeR_intensity <- values[valid]
    ids <- ids[valid]
    full_ids <- full_ids[valid]
    samples <- samples[valid]
    values <- values[valid]
    key <- interaction(ids, samples, drop = TRUE, lex.order = TRUE)
    aggregated <- tapply(values, key, ps_safe_median)
    key_parts <- strsplit(names(aggregated), "\\.", fixed = FALSE)
    # interaction labels may contain dots from identifiers. Build via split indices instead.
    unique_ids <- unique(ids)
    unique_samples <- unique(samples)
    source_sample_names <- unique_raw_samples[
      match(unique_samples, unique_clean_samples)
    ]
    mat <- matrix(
      NA_real_, nrow = length(unique_ids), ncol = length(unique_samples),
      dimnames = list(unique_ids, unique_samples)
    )
    split_rows <- split(seq_along(values), paste(ids, samples, sep = "\r"))
    for (rows in split_rows) {
      mat[ids[rows[1L]], samples[rows[1L]]] <- ps_safe_median(values[rows])
    }
    collapsed <- ps_collapse_matrix(mat, rownames(mat), duplicate_method)
  } else {
    intensity_columns <- mapping$intensity_columns
    if (!is.null(sample_metadata)) {
      metadata_columns <- ps_metadata_quantitative_columns(
        sample_metadata, names(data)
      )
      if (length(metadata_columns) > 0L) intensity_columns <- metadata_columns
    }
    intensity_columns <- intensity_columns[intensity_columns %in% names(data)]
    if (length(intensity_columns) < 2L) {
      stop("Choose at least two quantitative sample columns.", call. = FALSE)
    }
    quantitative <- data[intensity_columns]
    converted <- lapply(quantitative, ps_numeric)
    non_numeric_measurements <- sum(vapply(seq_along(quantitative), function(i) {
      raw_values <- quantitative[[i]]
      raw_text <- trimws(as.character(raw_values))
      provided <- !is.na(raw_values) & nzchar(raw_text) &
        raw_text %notin% c("NA", "NaN", "null", "NULL", "-", "#N/A")
      sum(provided & !is.finite(converted[[i]]))
    }, integer(1)))
    cleaned_sample_names <- ps_clean_sample_names(
      intensity_columns, prefix = sample_id_prefix
    )
    duplicate_sample_names <- sum(duplicated(sub("[.][0-9]+$", "", cleaned_sample_names)))
    mat <- as.matrix(data.frame(
      converted,
      check.names = FALSE
    ))
    colnames(mat) <- cleaned_sample_names
    full_ids <- as.character(data[[mapping$feature_id]])
    ids <- if (isTRUE(mapping$preserve_feature_ids)) {
      full_ids
    } else {
      ps_first_feature_id(full_ids)
    }
    collapsed <- ps_collapse_matrix(mat, ids, duplicate_method)
    source_sample_names <- intensity_columns
  }

  duplicate_rows_collapsed <- nrow(mat) - nrow(collapsed$assay)
  if (identical(mapping$layout, "long")) duplicate_rows_collapsed <- length(values) - length(split_rows)
  duplicated_ids <- length(unique(collapsed$original_id[as.integer(collapsed$duplicate_count) > 1L]))
  mat <- collapsed$assay
  normalized_ids <- as.character(ids)
  normalized_ids[
    is.na(normalized_ids) | !nzchar(trimws(normalized_ids))
  ] <- "unidentified"
  feature_first <- match(collapsed$original_id, normalized_ids)
  if (identical(duplicate_method, "make_unique")) {
    full_feature_ids <- full_ids[feature_first]
  } else if (!anyDuplicated(normalized_ids)) {
    full_feature_ids <- full_ids
  } else {
    feature_rows <- split(
      seq_along(normalized_ids),
      factor(normalized_ids, levels = collapsed$original_id)
    )
    full_feature_ids <- vapply(feature_rows, function(rows) {
      values <- unique(full_ids[rows])
      values <- values[!is.na(values) & nzchar(trimws(values))]
      if (length(values) == 0L) NA_character_ else paste(values, collapse = " || ")
    }, character(1))
  }
  infinite_count <- sum(is.infinite(mat))
  mat[is.infinite(mat)] <- NA_real_
  zero_count <- sum(mat == 0, na.rm = TRUE)
  negative_count <- sum(mat < 0, na.rm = TRUE)
  if (isTRUE(zero_as_missing)) {
    mat[mat == 0] <- NA_real_
  }
  inferred <- ps_infer_scale(mat)
  should_log <- identical(transform, "log2") ||
    (identical(transform, "auto") && identical(inferred$scale, "raw"))
  if (should_log) {
    mat[!is.finite(mat) | mat <= 0] <- NA_real_
    mat <- log2(mat)
    scale <- "log2"
  } else if (identical(transform, "none")) {
    scale <- inferred$scale
  } else {
    scale <- if (identical(inferred$scale, "unknown")) "unknown" else inferred$scale
  }

  feature_columns <- unique(Filter(
    function(x) !is.null(x) && x %in% names(data),
    c(
      mapping$feature_id, mapping$protein_id, mapping$peptide_id,
      mapping$gene, mapping$description, mapping$contaminant, mapping$decoy,
      mapping$extra_feature_columns %||% character()
    )
  ))
  feature_data <- data.frame(
    feature_id = rownames(mat),
    original_feature_id = full_feature_ids,
    full_feature_id = full_feature_ids,
    duplicate_count = as.integer(collapsed$duplicate_count),
    stringsAsFactors = FALSE
  )
  if (length(feature_columns) > 0L) {
    first_rows <- feature_first
    first_rows[is.na(first_rows)] <- 1L
    extra <- data[first_rows, feature_columns, drop = FALSE]
    duplicate_names <- intersect(names(feature_data), names(extra))
    extra <- extra[setdiff(names(extra), duplicate_names)]
    feature_data <- cbind(feature_data, extra)
  }
  rownames(feature_data) <- feature_data$feature_id

  if (!is.null(mapping$protein_id) && mapping$protein_id %in% names(feature_data)) {
    group_ids <- as.character(feature_data[[mapping$protein_id]])
  } else {
    group_ids <- feature_data$original_feature_id
  }
  group_size <- vapply(strsplit(group_ids, "[;,|]", perl = TRUE), function(x) {
    sum(nzchar(trimws(x)))
  }, integer(1))
  feature_data$protein_group_size <- pmax(1L, group_size)
  ambiguous_n <- sum(feature_data$protein_group_size > 1L, na.rm = TRUE)

  generated_sample_ids <- colnames(mat)
  sample_data <- if (is.null(sample_metadata)) {
    default_sample_metadata(generated_sample_ids)
  } else {
    ps_align_import_metadata(
      sample_metadata,
      source_names = source_sample_names,
      generated_ids = generated_sample_ids,
      prefix = sample_id_prefix
    )
  }
  if (!identical(sample_data$sample_id, generated_sample_ids)) {
    colnames(mat) <- sample_data$sample_id
    if (!is.null(raw_long)) {
      raw_long$ProteoScopeR_sample_id <- sample_data$sample_id[
        match(raw_long$ProteoScopeR_sample_id, generated_sample_ids)
      ]
    }
  }
  explicitly_selected <- identical(format_info$selection_mode %||% "", "explicit")
  validation <- ps_bind_rows(list(
    ps_message_row(
      if (explicitly_selected || (format_info$confidence %||% 0) >= 0.75) "pass" else "warning",
      if (explicitly_selected) "platform_selection" else "format_detection", 1,
      if (explicitly_selected) {
        paste0("Processed with the explicitly selected ", format_info$format, " pipeline.")
      } else {
        paste0(
          "Detected ", format_info$format %||% "user-mapped", " input (",
          round(100 * (format_info$confidence %||% 0), 0), "% confidence)."
        )
      },
      format_info$evidence %||% ""
    ),
    ps_message_row(
      if (duplicated_ids > 0L) "warning" else "pass",
      "duplicate_feature_ids", duplicated_ids,
      paste0("Duplicate feature IDs were handled using '", duplicate_method, "'."),
      "Review aggregation when protein groups or repeated site identifiers are present."
    ),
    ps_message_row("info", "duplicate_feature_rows_collapsed", duplicate_rows_collapsed,
      "Feature rows collapsed after contaminant and decoy removal."),
    ps_message_row(
      if (missing_feature_ids > 0L) "warning" else "pass",
      "missing_feature_ids", missing_feature_ids,
      "Blank feature identifiers were detected and represented as 'unidentified' before duplicate handling.",
      "Map a stable accession/sequence/site identifier whenever possible."
    ),
    ps_message_row(
      if (non_numeric_measurements > 0L) "warning" else "pass",
      "non_numeric_measurements", non_numeric_measurements,
      "Non-empty quantitative cells that could not be parsed as numbers were converted to missing values.",
      "Review decimal separators, annotations embedded in abundance columns, and missing-value codes."
    ),
    ps_message_row(
      if (infinite_count > 0L) "warning" else "pass",
      "infinite_measurements", infinite_count,
      "Infinite quantitative values were converted to missing values.",
      "Review overflow, division-by-zero results, and platform sentinel values."
    ),
    ps_message_row(
      if (duplicate_sample_names > 0L) "warning" else "pass",
      "duplicate_sample_names", duplicate_sample_names,
      "Sample names that became duplicated after removing platform prefixes were made unique.",
      "Confirm that each quantitative column represents a distinct sample or channel."
    ),
    ps_message_row(
      if (ambiguous_n > 0L) "warning" else "pass",
      "protein_group_ambiguity", ambiguous_n,
      "Protein groups containing multiple identifiers were detected.",
      "Avoid treating ambiguous groups as unique single proteins without justification."
    ),
    ps_message_row(
      if (filtered$removed$contaminants > 0L) "info" else "pass",
      "contaminants_removed", filtered$removed$contaminants,
      "Contaminant filtering completed."
    ),
    ps_message_row(
      if (filtered$removed$decoys > 0L) "info" else "pass",
      "decoys_removed", filtered$removed$decoys,
      "Decoys removed after contaminant removal. Rows flagged by both are counted as contaminants."
    ),
    ps_message_row(
      if (zero_count > 0L && isTRUE(zero_as_missing)) "info" else "pass",
      "zeros_as_missing", zero_count,
      if (isTRUE(zero_as_missing)) {
        "Zero intensities were interpreted as missing measurements."
      } else {
        "Zero values were preserved as quantitative measurements."
      }
    ),
    ps_message_row(
      if (negative_count > 0L && should_log) "warning" else "pass",
      "negative_raw_intensities", negative_count,
      if (negative_count > 0L && should_log) {
        "Negative values were set to missing before the requested/automatic log2 transformation."
      } else {
        "No negative values required removal before log2 transformation."
      },
      "Verify whether uploaded values were already transformed when negative values are present."
    ),
    ps_message_row(
      if (mean(is.na(mat)) > 0.5) "warning" else "pass",
      "overall_missingness", sum(is.na(mat)),
      sprintf("The cleaned assay contains %.1f%% missing values.", 100 * mean(is.na(mat))),
      "Use the Missing Data module to inspect mechanism assumptions."
    )
  ))

  object <- new_proteoscope_data(
    assay = mat,
    sample_data = sample_data,
    feature_data = feature_data,
    level = mapping$level %||% format_info$level %||% "protein",
    scale = if (scale %in% c("raw", "log2")) scale else "unknown",
    source = list(
      format = format_info$format %||% "user_mapped",
      confidence = format_info$confidence %||% NA_real_,
      evidence = format_info$evidence %||% NA_character_,
      original_rows = before_n,
      cleaned_rows = nrow(mat),
      mapping = mapping,
      sample_name_map = data.frame(
        source_name = source_sample_names,
        generated_sample_id = generated_sample_ids,
        sample_id = sample_data$sample_id,
        stringsAsFactors = FALSE
      ),
      filters = list(
        contaminants = filter_contaminants,
        decoys = filter_decoys,
        duplicate_method = duplicate_method
      ),
      transform = transform,
      zero_as_missing = isTRUE(zero_as_missing),
      inferred_scale = inferred,
      validation = validation
    ),
    raw_long = raw_long
  )
  object$source$validation <- ps_bind_rows(list(
    validation,
    validate_proteomics_data(object)$report
  ))
  ps_add_event(object, "input_cleaned", object$source)
}

ps_load_r_object <- function(path,
                             filename = basename(path),
                             assay_name = NULL,
                             level = "protein",
                             scale = "unknown") {
  extension <- tolower(tools::file_ext(filename))
  if (extension == "rds") {
    object <- readRDS(path)
  } else {
    environment <- new.env(parent = emptyenv())
    object_names <- load(path, envir = environment)
    objects <- mget(object_names, envir = environment, inherits = FALSE)
    supported <- vapply(objects, function(x) {
      inherits(x, c("ProteoScopeData", "QFeatures", "SummarizedExperiment")) ||
        is.matrix(x) || is.data.frame(x)
    }, logical(1))
    if (!any(supported)) {
      stop("The R data file contains no supported matrix or Bioconductor container.", call. = FALSE)
    }
    object <- objects[[which(supported)[1L]]]
  }
  as_proteoscope_data(object, assay_name = assay_name, level = level, scale = scale)
}

#' Read and automatically recognize a proteomics input
#'
#' @param path Local file path.
#' @param filename Original filename, used for format recognition.
#' @param mapping Optional column mapping override.
#' @param duplicate_method Duplicate-ID aggregation method.
#' @param filter_contaminants Remove contaminants.
#' @param filter_decoys Remove decoys.
#' @param transform `auto`, `log2`, or `none`.
#' @param assay_name Assay to select from QFeatures or SummarizedExperiment.
#' @param level Optional feature-level override: protein, peptide, precursor, site, or PSM.
#' @return A `ProteoScopeData` object.
#' @export
read_proteomics_input <- function(path,
                                  filename = basename(path),
                                  mapping = NULL,
                                  duplicate_method = "median",
                                  filter_contaminants = TRUE,
                                  filter_decoys = TRUE,
                                  transform = "auto",
                                  assay_name = NULL,
                                  level = NULL) {
  extension <- tolower(tools::file_ext(filename))
  if (extension %in% c("rds", "rda", "rdata")) {
    object <- ps_load_r_object(
      path, filename = filename, assay_name = assay_name,
      level = level %||% "protein"
    )
    object$source$filename <- filename
    object$source$md5 <- unname(tools::md5sum(path))
    return(ps_add_event(object, "r_object_imported", list(filename = filename)))
  }
  data <- ps_read_tabular(path, filename)
  format_info <- detect_proteomics_format(data, filename)
  mapping <- mapping %||% format_info$mapping
  if (!is.null(level) && nzchar(level)) mapping$level <- level
  object <- clean_proteomics_data(
    data = data,
    mapping = mapping,
    format_info = format_info,
    duplicate_method = duplicate_method,
    filter_contaminants = filter_contaminants,
    filter_decoys = filter_decoys,
    transform = transform
  )
  object$source$filename <- filename
  object$source$md5 <- unname(tools::md5sum(path))
  object
}

#' Supported proteomics methods and processing platforms
#'
#' The returned values are stable platform keys used by
#' [import_platform_data()]. Platform selection is always explicit; these
#' choices are not inferred from uploaded file names or columns.
#'
#' @param method Optional method (`DDA`, `DIA`, or `affinity-based`).
#' @return A named list for all methods, or a named character vector for one
#'   method.
#' @export
proteomics_platforms <- function(method = NULL) {
  registry <- list(
    DDA = c(
      "MaxQuant" = "maxquant",
      "Proteome Discoverer" = "proteome_discoverer",
      "FragPipe" = "fragpipe",
      "Other format" = "other"
    ),
    DIA = c(
      "DIA-NN" = "diann",
      "Spectronaut" = "spectronaut",
      "FragPipe" = "fragpipe",
      "Skyline" = "skyline",
      "Other format" = "other"
    ),
    `Affinity-based` = c(
      "Olink" = "olink",
      "SomaScan" = "somascan"
    )
  )
  if (is.null(method)) return(registry)
  registry[[ps_normalize_method(method)]]
}

ps_normalize_method <- function(method) {
  key <- gsub("[^a-z]", "", tolower(as.character(method)[1L]))
  out <- switch(
    key,
    dda = "DDA",
    dia = "DIA",
    affinity = "Affinity-based",
    affinitybased = "Affinity-based",
    stop("method must be DDA, DIA, or affinity-based.", call. = FALSE)
  )
  out
}

ps_normalize_platform <- function(method, platform) {
  method <- ps_normalize_method(method)
  key <- gsub("[^a-z0-9]", "", tolower(as.character(platform)[1L]))
  aliases <- c(
    maxquant = "maxquant",
    proteomediscoverer = "proteome_discoverer",
    pd = "proteome_discoverer",
    fragpipe = "fragpipe",
    other = "other",
    otherformat = "other",
    diann = "diann",
    spectronaut = "spectronaut",
    skyline = "skyline",
    olink = "olink",
    somascan = "somascan"
  )
  platform_key <- unname(aliases[key])
  allowed <- unname(proteomics_platforms(method))
  if (length(platform_key) == 0L || is.na(platform_key) || platform_key %notin% allowed) {
    stop(
      "Platform '", platform, "' is not available for ", method, ". Choose one of: ",
      paste(names(proteomics_platforms(method)), collapse = ", "), ".",
      call. = FALSE
    )
  }
  platform_key
}

ps_platform_label <- function(method, platform) {
  choices <- proteomics_platforms(method)
  names(choices)[match(platform, unname(choices))]
}

ps_platform_contract <- function(method, platform) {
  method <- ps_normalize_method(method)
  platform <- ps_normalize_platform(method, platform)
  labels <- list(
    maxquant = list(
      primary = "MaxQuant proteinGroups.txt",
      help = "Upload the proteinGroups table. LFQ intensity columns are preferred, then Intensity or iBAQ columns."
    ),
    proteome_discoverer = list(
      primary = "Proteome Discoverer protein table",
      help = "Upload a protein-level export containing accessions and at least two Abundance columns."
    ),
    fragpipe = list(
      primary = "FragPipe protein table",
      help = "Upload combined_protein.tsv or protein.tsv. MaxLFQ Intensity columns are preferred."
    ),
    other = list(
      primary = "Generic quantitative table or R object",
      help = "Upload a wide or long table and map its columns explicitly. RDS/RData containers are also accepted."
    ),
    diann = list(
      primary = "DIA-NN protein-group matrix (report.pg_matrix.tsv)",
      auxiliary = "DIA-NN precursor matrix (report.pr_matrix.tsv)",
      help = "Both matrices are required. The precursor matrix supplies peptide evidence and linked precursor quantification."
    ),
    spectronaut = list(
      primary = "Spectronaut protein-group report",
      auxiliary = "Spectronaut peptide/precursor report",
      help = paste(
        "Report filenames are user-defined. The protein report must contain PG.ProteinGroups;",
        "the auxiliary report must contain PG.ProteinGroups and PEP.StrippedSequence."
      )
    ),
    skyline = list(
      primary = "Skyline exported report",
      help = "Upload a report containing protein, peptide, replicate/run, and area columns."
    ),
    olink = list(
      primary = "Olink NPX data",
      help = "Upload long-format NPX data in CSV, TSV, TXT, XLS, or XLSX format."
    ),
    somascan = list(
      primary = "SomaScan ADAT or feature-by-sample table",
      help = "Upload the delivered .adat file, or a tabular feature-by-sample export."
    )
  )
  contract <- labels[[platform]]
  contract$method <- method
  contract$platform <- platform
  contract$platform_label <- ps_platform_label(method, platform)
  contract$needs_auxiliary <- platform %in% c("diann", "spectronaut")
  contract
}

ps_as_platform_table <- function(x, filename = NULL) {
  if (is.data.frame(x)) {
    return(as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE))
  }
  if (!is.character(x) || length(x) != 1L || !file.exists(x)) {
    stop("A platform input must be a data frame or an existing file path.", call. = FALSE)
  }
  ps_read_tabular(x, filename %||% basename(x))
}

ps_as_sample_metadata <- function(x, filename = NULL) {
  if (is.null(x)) return(NULL)
  if (is.data.frame(x)) {
    return(as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE))
  }
  ps_as_platform_table(x, filename %||% basename(x))
}

ps_find_exact_column <- function(data, candidates, required = FALSE, label = "column") {
  normalized <- ps_normalized_columns(names(data))
  hit <- match(ps_normalized_columns(candidates), normalized, nomatch = 0L)
  hit <- hit[hit > 0L]
  value <- if (length(hit) > 0L) names(data)[hit[1L]] else NULL
  if (isTRUE(required) && is.null(value)) {
    stop(
      "Missing required ", label, ". Expected one of: ",
      paste(candidates, collapse = ", "), ".",
      call. = FALSE
    )
  }
  value
}

ps_platform_sample_columns <- function(data,
                                       exclude = character(),
                                       patterns = character()) {
  columns <- names(data)
  numeric_like <- vapply(data, ps_is_numeric_like, logical(1))
  keep <- numeric_like & columns %notin% exclude
  metric_pattern <- paste(
    c(
      "(^|[._ :])q[._ ]?value$", "fdr", "score", "confidence", "probability",
      "coverage", "peptide.*count", "psm", "charge$", "mass$", "m[._/]?z$",
      "retention", "length$", "rank$", "index$", "^id$"
    ),
    collapse = "|"
  )
  keep <- keep & !grepl(metric_pattern, tolower(columns), perl = TRUE)
  if (length(patterns) > 0L) {
    pattern_hit <- Reduce(
      `|`,
      lapply(patterns, function(pattern) grepl(pattern, tolower(columns), perl = TRUE))
    )
    preferred <- columns[keep & pattern_hit]
    if (length(preferred) >= 2L) return(preferred)
  }
  columns[keep]
}

ps_wide_mapping <- function(data,
                            feature_id,
                            protein_id = NULL,
                            peptide_id = NULL,
                            gene = NULL,
                            description = NULL,
                            contaminant = NULL,
                            decoy = NULL,
                            level = "protein",
                            intensity_columns = NULL,
                            extra_feature_columns = character()) {
  excluded <- unique(Filter(
    Negate(is.null),
    c(
      feature_id, protein_id, peptide_id, gene, description, contaminant, decoy,
      extra_feature_columns
    )
  ))
  if (is.null(intensity_columns)) {
    intensity_columns <- ps_platform_sample_columns(data, exclude = excluded)
  }
  list(
    layout = "wide", level = level, feature_id = feature_id,
    protein_id = protein_id, peptide_id = peptide_id,
    sample_id = NULL, intensity = NULL,
    intensity_columns = intensity_columns,
    contaminant = contaminant, decoy = decoy,
    gene = gene, description = description,
    extra_feature_columns = unique(extra_feature_columns)
  )
}

ps_long_mapping <- function(feature_id,
                            sample_id,
                            intensity,
                            protein_id = NULL,
                            peptide_id = NULL,
                            gene = NULL,
                            description = NULL,
                            contaminant = NULL,
                            decoy = NULL,
                            level = "protein",
                            extra_feature_columns = character()) {
  list(
    layout = "long", level = level, feature_id = feature_id,
    protein_id = protein_id, peptide_id = peptide_id,
    sample_id = sample_id, intensity = intensity,
    intensity_columns = character(), contaminant = contaminant, decoy = decoy,
    gene = gene, description = description,
    extra_feature_columns = unique(extra_feature_columns)
  )
}

ps_explicit_format_info <- function(method, platform, mapping) {
  list(
    format = paste(method, ps_platform_label(method, platform), sep = " / "),
    method = method,
    platform = platform,
    level = mapping$level,
    layout = mapping$layout,
    confidence = 1,
    selection_mode = "explicit",
    evidence = "Proteomics method and processing platform were selected by the user."
  )
}

ps_first_annotation <- function(x) {
  x <- as.character(x)
  vapply(x, function(value) {
    if (is.na(value) || !nzchar(trimws(value))) return(NA_character_)
    trimws(strsplit(value, ";", fixed = TRUE)[[1L]][1L])
  }, character(1))
}

ps_gene_from_description <- function(x) {
  x <- as.character(x)
  out <- rep(NA_character_, length(x))
  hit <- !is.na(x) & grepl("\\bGN=[^ ]+", x, perl = TRUE)
  out[hit] <- sub(".*\\bGN=([^ ]+).*", "\\1", x[hit], perl = TRUE)
  out
}

ps_standardize_feature_data <- function(object, mapping) {
  feature_data <- object$feature_data
  if (!is.null(mapping$protein_id) && mapping$protein_id %in% names(feature_data)) {
    feature_data$protein_id <- ps_first_feature_id(feature_data[[mapping$protein_id]])
  } else {
    feature_data$protein_id <- ps_first_feature_id(feature_data$original_feature_id)
  }
  if (!is.null(mapping$gene) && mapping$gene %in% names(feature_data)) {
    feature_data$gene_name <- ps_first_annotation(feature_data[[mapping$gene]])
  }
  if (!is.null(mapping$description) && mapping$description %in% names(feature_data)) {
    feature_data$protein_description <- as.character(feature_data[[mapping$description]])
  }
  peptide_count <- ps_find_exact_column(
    feature_data,
    c("ProteoScopeR.peptide_count", "Peptide.Count", "Peptide count", "Unique Peptides"),
    required = FALSE
  )
  if (!is.null(peptide_count)) {
    feature_data$peptide_count <- suppressWarnings(as.integer(feature_data[[peptide_count]]))
  }
  rownames(feature_data) <- feature_data$feature_id
  object$feature_data <- feature_data
  object
}

ps_clean_platform_table <- function(data,
                                    mapping,
                                    method,
                                    platform,
                                    sample_metadata = NULL,
                                    sample_id_prefix = NULL,
                                    duplicate_method = "median",
                                    filter_contaminants = TRUE,
                                    filter_decoys = TRUE,
                                    transform = "auto",
                                    zero_as_missing = TRUE) {
  object <- clean_proteomics_data(
    data = data,
    mapping = mapping,
    format_info = ps_explicit_format_info(method, platform, mapping),
    duplicate_method = duplicate_method,
    filter_contaminants = filter_contaminants,
    filter_decoys = filter_decoys,
    transform = transform,
    sample_metadata = sample_metadata,
    sample_id_prefix = sample_id_prefix,
    zero_as_missing = zero_as_missing
  )
  ps_standardize_feature_data(object, mapping)
}

ps_group_lookup <- function(data, group_column, value_column) {
  if (is.null(group_column) || is.null(value_column) ||
      group_column %notin% names(data) || value_column %notin% names(data)) {
    return(character())
  }
  groups <- as.character(data[[group_column]])
  values <- as.character(data[[value_column]])
  valid <- !is.na(groups) & nzchar(trimws(groups)) &
    !is.na(values) & nzchar(trimws(values))
  split_values <- split(values[valid], groups[valid])
  vapply(split_values, function(x) paste(unique(x), collapse = ";"), character(1))
}

ps_group_unique_count <- function(data, group_column, value_column) {
  groups <- as.character(data[[group_column]])
  values <- as.character(data[[value_column]])
  valid <- !is.na(groups) & nzchar(trimws(groups)) &
    !is.na(values) & nzchar(trimws(values))
  split_values <- split(values[valid], groups[valid])
  vapply(split_values, function(x) length(unique(x)), integer(1))
}

ps_fill_from_lookup <- function(current, keys, lookup) {
  current <- as.character(current)
  missing <- is.na(current) | !nzchar(trimws(current))
  matched <- unname(lookup[as.character(keys)])
  current[missing] <- matched[missing]
  current
}

# Build linked IDs before cleaning/collapsing so shared sequences retain their
# parent protein. Normalize the protein group exactly as the primary assay does.
ps_prepare_linked_peptides <- function(data, mapping, protein_feature_column) {
  protein_feature_id <- ps_first_feature_id(data[[protein_feature_column]])
  peptide_sequence <- base::trimws(base::as.character(data[[mapping$peptide_id]]))
  missing <- base::is.na(protein_feature_id) | !base::nzchar(protein_feature_id) |
    base::is.na(peptide_sequence) | !base::nzchar(peptide_sequence)
  if (base::any(missing)) {
    base::stop(
      "Linked peptide rows require both a protein feature ID and a peptide sequence.",
      call. = FALSE
    )
  }
  data$protein_feature_id <- protein_feature_id
  data$peptide_sequence <- peptide_sequence
  # Preserve already-qualified IDs (for example P00001_pep1).
  data$ProteoScopeR.linked_feature_id <- base::ifelse(
    base::startsWith(peptide_sequence, base::paste0(protein_feature_id, "_")),
    peptide_sequence,
    base::paste(protein_feature_id, peptide_sequence, sep = "_")
  )
  mapping$extra_feature_columns <- base::unique(base::c(
    mapping$extra_feature_columns, mapping$feature_id,
    protein_feature_column, "protein_feature_id", "peptide_sequence"
  ))
  mapping$feature_id <- "ProteoScopeR.linked_feature_id"
  # Do not parse separators inside the peptide sequence as protein-group syntax.
  mapping$preserve_feature_ids <- TRUE
  base::list(data = data, mapping = mapping)
}

ps_attach_peptide_assay <- function(object, peptide_object, assay_name) {
  peptide_assay <- as.matrix(peptide_object$assay)
  aligned <- matrix(
    NA_real_,
    nrow = nrow(peptide_assay),
    ncol = ncol(object$assay),
    dimnames = list(rownames(peptide_assay), colnames(object$assay))
  )
  direct <- match(colnames(object$assay), colnames(peptide_assay))
  if (anyNA(direct)) {
    peptide_keys <- ps_metadata_match_key(colnames(peptide_assay))
    object_keys <- ps_metadata_match_key(colnames(object$assay))
    if (anyDuplicated(peptide_keys)) {
      stop("Linked peptide sample names are ambiguous after normalization.", call. = FALSE)
    }
    direct <- match(object_keys, peptide_keys)
  }
  available <- !is.na(direct)
  if (sum(available) < 2L) {
    stop(
      "The protein and peptide/precursor tables share fewer than two samples after name cleaning.",
      call. = FALSE
    )
  }
  aligned[, available] <- peptide_assay[, direct[available], drop = FALSE]
  object$peptide_data <- list(
    assay = aligned,
    feature_data = peptide_object$feature_data,
    assay_name = assay_name,
    level = peptide_object$level,
    scale = peptide_object$scale,
    raw_long = peptide_object$raw_long,
    source = peptide_object$source
  )
  link_report <- ps_message_row(
    if (all(available)) "pass" else "warning",
    "linked_peptide_assay",
    nrow(aligned),
    paste0(
      "Retained ", nrow(aligned), " ", peptide_object$level,
      " features linked to the protein assay."
    ),
    if (all(available)) "" else "Review samples missing from the peptide/precursor table."
  )
  object$source$validation <- ps_bind_rows(list(object$source$validation, link_report))
  ps_add_event(object, "linked_peptide_assay_attached", list(
    assay_name = assay_name,
    features = nrow(aligned),
    matched_samples = sum(available)
  ))
}

ps_process_maxquant <- function(data, method, platform, sample_metadata, sample_id_prefix,
                                duplicate_method, filter_contaminants, filter_decoys,
                                transform, zero_as_missing) {
  feature_id <- ps_find_exact_column(
    data, c("Majority protein IDs", "Protein IDs"), TRUE,
    "MaxQuant protein-group identifier"
  )
  protein_id <- ps_find_exact_column(data, c("Majority protein IDs", "Protein IDs"))
  gene <- ps_find_exact_column(data, c("Gene names", "Gene Name", "Genes"))
  description <- ps_find_exact_column(data, c("Protein names", "Fasta headers", "Description"))
  if (is.null(gene)) {
    fasta_headers <- ps_find_exact_column(data, c("Fasta headers", "Description"))
    if (!is.null(fasta_headers)) {
      data$ProteoScopeR.gene_name <- ps_gene_from_description(data[[fasta_headers]])
      gene <- "ProteoScopeR.gene_name"
    }
  }
  contaminant <- ps_find_exact_column(data, c("Potential contaminant", "Contaminant"))
  decoy <- ps_find_exact_column(data, c("Reverse", "Decoy"))
  intensity_columns <- ps_detect_intensity_columns(data, "maxquant_proteingroups")
  mapping <- ps_wide_mapping(
    data, feature_id, protein_id = protein_id, gene = gene,
    description = description, contaminant = contaminant, decoy = decoy,
    intensity_columns = intensity_columns
  )
  ps_clean_platform_table(
    data, mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, filter_contaminants, filter_decoys, transform, zero_as_missing
  )
}

ps_process_proteome_discoverer <- function(data, method, platform, sample_metadata,
                                           sample_id_prefix, duplicate_method,
                                           filter_contaminants, filter_decoys,
                                           transform, zero_as_missing) {
  confidence <- ps_find_exact_column(
    data,
    c("Protein FDR Confidence: Combined", "Protein FDR Confidence Combined", "Confidence")
  )
  if (!is.null(confidence) && any(tolower(as.character(data[[confidence]])) == "high", na.rm = TRUE)) {
    data <- data[tolower(as.character(data[[confidence]])) == "high", , drop = FALSE]
  }
  feature_id <- ps_find_exact_column(
    data,
    c("Master Protein Accessions", "Protein Group Accessions", "Accession", "Protein Accessions"),
    TRUE,
    "Proteome Discoverer accession"
  )
  gene <- ps_find_exact_column(data, c("Gene Symbol", "Gene", "Gene names"))
  description <- ps_find_exact_column(
    data, c("Master Protein Descriptions", "Description", "Protein Descriptions")
  )
  if (is.null(gene) && !is.null(description)) {
    data$ProteoScopeR.gene_name <- ps_gene_from_description(data[[description]])
    gene <- "ProteoScopeR.gene_name"
  }
  intensity_columns <- ps_detect_intensity_columns(data, "proteome_discoverer")
  mapping <- ps_wide_mapping(
    data, feature_id, protein_id = feature_id, gene = gene,
    description = description, intensity_columns = intensity_columns
  )
  ps_clean_platform_table(
    data, mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, filter_contaminants, filter_decoys, transform, zero_as_missing
  )
}

ps_process_fragpipe <- function(data, method, platform, sample_metadata, sample_id_prefix,
                                duplicate_method, filter_contaminants, filter_decoys,
                                transform, zero_as_missing) {
  feature_id <- ps_find_exact_column(
    data,
    c("Protein ID", "Protein", "Protein Group", "Protein.Ids", "Protein Group Accessions"),
    TRUE,
    "FragPipe protein identifier"
  )
  gene <- ps_find_exact_column(data, c("Gene", "Gene Name", "Genes"))
  description <- ps_find_exact_column(data, c("Protein Description", "Description"))
  contaminant <- ps_find_exact_column(data, c("Contaminant", "Is Contaminant"))
  decoy <- ps_find_exact_column(data, c("Decoy", "Is Decoy"))
  intensity_columns <- ps_detect_intensity_columns(data, "fragpipe_ionquant")
  if (length(intensity_columns) < 2L) {
    intensity_columns <- ps_platform_sample_columns(
      data,
      exclude = unique(Filter(Negate(is.null), c(feature_id, gene, description, contaminant, decoy))),
      patterns = c("maxlfq.*intensity", "intensity$", "abundance$")
    )
  }
  mapping <- ps_wide_mapping(
    data, feature_id, protein_id = feature_id, gene = gene,
    description = description, contaminant = contaminant, decoy = decoy,
    intensity_columns = intensity_columns
  )
  ps_clean_platform_table(
    data, mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, filter_contaminants, filter_decoys, transform, zero_as_missing
  )
}

ps_process_diann <- function(protein_data, peptide_data, method, platform,
                             sample_metadata, sample_id_prefix, duplicate_method,
                             filter_contaminants, filter_decoys, transform,
                             zero_as_missing) {
  protein_group <- ps_find_exact_column(
    protein_data, c("Protein.Group"), TRUE, "DIA-NN Protein.Group"
  )
  peptide_group <- ps_find_exact_column(
    peptide_data, c("Protein.Group"), TRUE, "DIA-NN peptide-table Protein.Group"
  )
  sequence_column <- ps_find_exact_column(
    peptide_data,
    c("Stripped.Sequence", "Modified.Sequence", "Precursor.Id"),
    TRUE,
    "DIA-NN peptide or precursor identifier"
  )
  protein_ids_pg <- ps_find_exact_column(protein_data, c("Protein.Ids", "Protein IDs"))
  protein_ids_pr <- ps_find_exact_column(peptide_data, c("Protein.Ids", "Protein IDs"))
  genes_pg <- ps_find_exact_column(protein_data, c("Genes", "Gene"))
  genes_pr <- ps_find_exact_column(peptide_data, c("Genes", "Gene"))
  description_pg <- ps_find_exact_column(protein_data, c("Protein.Names", "Protein names"))
  description_pr <- ps_find_exact_column(peptide_data, c("Protein.Names", "Protein names"))

  protein_candidates <- ps_platform_sample_columns(
    protein_data,
    exclude = unique(Filter(
      Negate(is.null),
      c(protein_group, protein_ids_pg, genes_pg, description_pg)
    ))
  )
  peptide_candidates <- ps_platform_sample_columns(
    peptide_data,
    exclude = unique(Filter(
      Negate(is.null),
      c(
        peptide_group, protein_ids_pr, genes_pr, description_pr,
        sequence_column,
        ps_find_exact_column(peptide_data, c("Precursor.Id")),
        ps_find_exact_column(peptide_data, c("Modified.Sequence")),
        ps_find_exact_column(peptide_data, c("Stripped.Sequence")),
        ps_find_exact_column(peptide_data, c("Precursor.Charge")),
        ps_find_exact_column(peptide_data, c("Peptide.Position")),
        ps_find_exact_column(peptide_data, c("Proteotypic"))
      )
    ))
  )
  shared_sample_columns <- protein_candidates[
    protein_candidates %in% peptide_candidates
  ]
  if (length(shared_sample_columns) < 2L) {
    stop(
      "DIA-NN protein-group and precursor matrices must share at least two ",
      "numeric sample columns. Check that report.pg_matrix.tsv and ",
      "report.pr_matrix.tsv come from the same analysis.",
      call. = FALSE
    )
  }

  protein_lookup <- ps_group_lookup(peptide_data, peptide_group, protein_ids_pr)
  gene_lookup <- ps_group_lookup(peptide_data, peptide_group, genes_pr)
  description_lookup <- ps_group_lookup(peptide_data, peptide_group, description_pr)
  peptide_lookup <- ps_group_unique_count(peptide_data, peptide_group, sequence_column)
  protein_keys <- as.character(protein_data[[protein_group]])
  protein_source <- if (is.null(protein_ids_pg)) rep(NA_character_, nrow(protein_data)) else protein_data[[protein_ids_pg]]
  gene_source <- if (is.null(genes_pg)) rep(NA_character_, nrow(protein_data)) else protein_data[[genes_pg]]
  description_source <- if (is.null(description_pg)) rep(NA_character_, nrow(protein_data)) else protein_data[[description_pg]]
  protein_source <- ps_fill_from_lookup(protein_source, protein_keys, protein_lookup)
  gene_source <- ps_fill_from_lookup(gene_source, protein_keys, gene_lookup)
  description_source <- ps_fill_from_lookup(description_source, protein_keys, description_lookup)
  protein_source[is.na(protein_source) | !nzchar(trimws(protein_source))] <- protein_keys[
    is.na(protein_source) | !nzchar(trimws(protein_source))
  ]
  protein_data$ProteoScopeR.protein_id <- ps_first_feature_id(protein_source)
  protein_data$ProteoScopeR.gene_name <- ps_first_annotation(gene_source)
  protein_data$ProteoScopeR.protein_description <- description_source
  protein_data$ProteoScopeR.peptide_count <- unname(peptide_lookup[protein_keys])
  protein_data$ProteoScopeR.contaminant <- grepl(
    "(^|[;|])CON__|^Cont_", protein_keys, ignore.case = TRUE
  )
  protein_data$ProteoScopeR.decoy <- grepl(
    "(^|[;|])REV__|^DECOY_", protein_keys, ignore.case = TRUE
  )
  primary_mapping <- ps_wide_mapping(
    protein_data,
    feature_id = protein_group,
    protein_id = "ProteoScopeR.protein_id",
    gene = "ProteoScopeR.gene_name",
    description = "ProteoScopeR.protein_description",
    contaminant = "ProteoScopeR.contaminant",
    decoy = "ProteoScopeR.decoy",
    level = "protein",
    intensity_columns = shared_sample_columns,
    extra_feature_columns = c("ProteoScopeR.peptide_count", protein_group)
  )
  object <- ps_clean_platform_table(
    protein_data, primary_mapping, method, platform, sample_metadata,
    sample_id_prefix, duplicate_method, filter_contaminants, filter_decoys,
    transform, zero_as_missing
  )

  precursor_id <- ps_find_exact_column(
    peptide_data,
    c("Precursor.Id", "Modified.Sequence", "Stripped.Sequence"),
    TRUE,
    "DIA-NN precursor identifier"
  )
  peptide_protein_source <- if (is.null(protein_ids_pr)) {
    as.character(peptide_data[[peptide_group]])
  } else {
    as.character(peptide_data[[protein_ids_pr]])
  }
  peptide_data$ProteoScopeR.protein_id <- ps_first_feature_id(peptide_protein_source)
  peptide_data$ProteoScopeR.gene_name <- if (is.null(genes_pr)) {
    unname(gene_lookup[as.character(peptide_data[[peptide_group]])])
  } else {
    ps_first_annotation(peptide_data[[genes_pr]])
  }
  peptide_data$ProteoScopeR.contaminant <- grepl(
    "(^|[;|])CON__|^Cont_", as.character(peptide_data[[peptide_group]]), ignore.case = TRUE
  )
  peptide_data$ProteoScopeR.decoy <- grepl(
    "(^|[;|])REV__|^DECOY_", as.character(peptide_data[[peptide_group]]), ignore.case = TRUE
  )
  peptide_mapping <- ps_wide_mapping(
    peptide_data,
    feature_id = precursor_id,
    protein_id = "ProteoScopeR.protein_id",
    peptide_id = sequence_column,
    gene = "ProteoScopeR.gene_name",
    contaminant = "ProteoScopeR.contaminant",
    decoy = "ProteoScopeR.decoy",
    level = "precursor",
    intensity_columns = shared_sample_columns,
    extra_feature_columns = c(peptide_group, "Modified.Sequence", "Stripped.Sequence", "Precursor.Charge")
  )
  linked <- ps_prepare_linked_peptides(peptide_data, peptide_mapping, peptide_group)
  peptide_object <- ps_clean_platform_table(
    linked$data, linked$mapping, method, platform, sample_metadata,
    sample_id_prefix, duplicate_method, filter_contaminants, filter_decoys,
    transform, zero_as_missing
  )
  ps_attach_peptide_assay(object, peptide_object, "DIA-NN precursors")
}

ps_spectronaut_mapping <- function(data, level = c("protein", "precursor")) {
  level <- match.arg(level)
  protein_group <- ps_find_exact_column(
    data, c("PG.ProteinGroups"), TRUE, "Spectronaut PG.ProteinGroups"
  )
  protein_id <- ps_find_exact_column(
    data, c("ProteoScopeR.protein_id", "PG.ProteinAccessions", "PG.ProteinGroups")
  )
  gene <- ps_find_exact_column(data, c("ProteoScopeR.gene_name", "PG.Genes"))
  description <- ps_find_exact_column(
    data, c("ProteoScopeR.protein_description", "PG.ProteinDescriptions", "PG.ProteinNames")
  )
  peptide <- ps_find_exact_column(
    data, c("PEP.StrippedSequence", "EG.ModifiedSequence", "EG.PrecursorId")
  )
  sample <- ps_find_exact_column(data, c("R.FileName", "Run", "File.Name", "Replicate Name"))
  value <- if (identical(level, "protein")) {
    ps_find_exact_column(data, c("PG.Quantity", "PG.NormalizedQuantity", "Intensity"))
  } else {
    ps_find_exact_column(
      data, c("FG.Quantity", "FG.MS2RawQuantity", "EG.TotalQuantity", "PEP.Quantity", "Intensity")
    )
  }
  contaminant <- ps_find_exact_column(data, c("ProteoScopeR.contaminant", "PG.IsContaminant"))
  if (!is.null(sample) && !is.null(value)) {
    ps_long_mapping(
      feature_id = if (identical(level, "protein")) protein_group else "ProteoScopeR.precursor_id",
      sample_id = sample, intensity = value, protein_id = protein_id,
      peptide_id = peptide, gene = gene, description = description,
      contaminant = contaminant, level = level,
      extra_feature_columns = c(protein_group, "PEP.StrippedSequence", "EG.ModifiedSequence")
    )
  } else {
    ps_wide_mapping(
      data,
      feature_id = if (identical(level, "protein")) protein_group else "ProteoScopeR.precursor_id",
      protein_id = protein_id, peptide_id = peptide, gene = gene,
      description = description, contaminant = contaminant, level = level,
      extra_feature_columns = c(protein_group, "PEP.StrippedSequence", "EG.ModifiedSequence")
    )
  }
}

ps_process_spectronaut <- function(protein_data, peptide_data, method, platform,
                                   sample_metadata, sample_id_prefix, duplicate_method,
                                   filter_contaminants, filter_decoys, transform,
                                   zero_as_missing) {
  protein_group <- ps_find_exact_column(
    protein_data, c("PG.ProteinGroups"), TRUE, "Spectronaut protein-table PG.ProteinGroups"
  )
  peptide_group <- ps_find_exact_column(
    peptide_data, c("PG.ProteinGroups"), TRUE, "Spectronaut peptide-table PG.ProteinGroups"
  )
  sequence_column <- ps_find_exact_column(
    peptide_data, c("PEP.StrippedSequence"), TRUE, "Spectronaut PEP.StrippedSequence"
  )
  protein_ids_pg <- ps_find_exact_column(protein_data, c("PG.ProteinAccessions"))
  protein_ids_pep <- ps_find_exact_column(peptide_data, c("PG.ProteinAccessions"))
  genes_pg <- ps_find_exact_column(protein_data, c("PG.Genes"))
  genes_pep <- ps_find_exact_column(peptide_data, c("PG.Genes"))
  description_pg <- ps_find_exact_column(
    protein_data, c("PG.ProteinDescriptions", "PG.ProteinNames")
  )
  description_pep <- ps_find_exact_column(
    peptide_data, c("PG.ProteinDescriptions", "PG.ProteinNames")
  )
  protein_lookup <- ps_group_lookup(peptide_data, peptide_group, protein_ids_pep)
  gene_lookup <- ps_group_lookup(peptide_data, peptide_group, genes_pep)
  description_lookup <- ps_group_lookup(peptide_data, peptide_group, description_pep)
  peptide_lookup <- ps_group_unique_count(peptide_data, peptide_group, sequence_column)
  keys <- as.character(protein_data[[protein_group]])
  proteins <- if (is.null(protein_ids_pg)) rep(NA_character_, nrow(protein_data)) else protein_data[[protein_ids_pg]]
  genes <- if (is.null(genes_pg)) rep(NA_character_, nrow(protein_data)) else protein_data[[genes_pg]]
  descriptions <- if (is.null(description_pg)) rep(NA_character_, nrow(protein_data)) else protein_data[[description_pg]]
  proteins <- ps_fill_from_lookup(proteins, keys, protein_lookup)
  genes <- ps_fill_from_lookup(genes, keys, gene_lookup)
  descriptions <- ps_fill_from_lookup(descriptions, keys, description_lookup)
  proteins[is.na(proteins) | !nzchar(trimws(proteins))] <- keys[
    is.na(proteins) | !nzchar(trimws(proteins))
  ]
  protein_data$ProteoScopeR.protein_id <- ps_first_feature_id(proteins)
  protein_data$ProteoScopeR.gene_name <- ps_first_annotation(genes)
  protein_data$ProteoScopeR.protein_description <- descriptions
  protein_data$ProteoScopeR.peptide_count <- unname(peptide_lookup[keys])
  protein_data$ProteoScopeR.contaminant <- grepl(
    "(^|[;|])CON__|^Cont_", keys, ignore.case = TRUE
  )
  protein_mapping <- ps_spectronaut_mapping(protein_data, "protein")
  protein_mapping$extra_feature_columns <- unique(c(
    protein_mapping$extra_feature_columns, "ProteoScopeR.peptide_count"
  ))
  object <- ps_clean_platform_table(
    protein_data, protein_mapping, method, platform, sample_metadata,
    sample_id_prefix, duplicate_method, filter_contaminants, filter_decoys,
    transform, zero_as_missing
  )

  precursor_column <- ps_find_exact_column(
    peptide_data, c("EG.PrecursorId", "EG.ModifiedSequence", "PEP.StrippedSequence")
  )
  peptide_data$ProteoScopeR.precursor_id <- as.character(peptide_data[[precursor_column]])
  peptide_proteins <- if (is.null(protein_ids_pep)) {
    as.character(peptide_data[[peptide_group]])
  } else {
    as.character(peptide_data[[protein_ids_pep]])
  }
  peptide_data$ProteoScopeR.protein_id <- ps_first_feature_id(peptide_proteins)
  peptide_data$ProteoScopeR.gene_name <- if (is.null(genes_pep)) {
    unname(gene_lookup[as.character(peptide_data[[peptide_group]])])
  } else {
    ps_first_annotation(peptide_data[[genes_pep]])
  }
  peptide_data$ProteoScopeR.contaminant <- grepl(
    "(^|[;|])CON__|^Cont_", as.character(peptide_data[[peptide_group]]), ignore.case = TRUE
  )
  peptide_mapping <- ps_spectronaut_mapping(peptide_data, "precursor")
  linked <- ps_prepare_linked_peptides(peptide_data, peptide_mapping, peptide_group)
  peptide_object <- ps_clean_platform_table(
    linked$data, linked$mapping, method, platform, sample_metadata,
    sample_id_prefix, duplicate_method, filter_contaminants, filter_decoys,
    transform, zero_as_missing
  )
  ps_attach_peptide_assay(object, peptide_object, "Spectronaut peptides")
}

ps_process_skyline <- function(data, method, platform, sample_metadata,
                               sample_id_prefix, duplicate_method,
                               filter_contaminants, filter_decoys,
                               transform, zero_as_missing) {
  protein <- ps_find_exact_column(
    data,
    c("Protein Name", "ProteinName", "Protein Accession", "Protein"),
    TRUE,
    "Skyline protein column"
  )
  peptide <- ps_find_exact_column(
    data,
    c("Peptide Modified Sequence", "Modified Sequence", "Peptide Sequence", "PeptideSequence"),
    TRUE,
    "Skyline peptide column"
  )
  sample <- ps_find_exact_column(
    data, c("Replicate Name", "File Name", "Run"), TRUE, "Skyline replicate/run column"
  )
  intensity <- ps_find_exact_column(
    data, c("Total Area", "Area", "Intensity"), TRUE, "Skyline area column"
  )
  gene <- ps_find_exact_column(data, c("Gene", "Gene Name", "Gene Symbol"))
  description <- ps_find_exact_column(data, c("Protein Description", "Description"))
  peptide_counts <- ps_group_unique_count(data, protein, peptide)
  data$ProteoScopeR.peptide_count <- unname(peptide_counts[as.character(data[[protein]])])
  protein_mapping <- ps_long_mapping(
    feature_id = protein, sample_id = sample, intensity = intensity,
    protein_id = protein, peptide_id = peptide, gene = gene,
    description = description, level = "protein",
    extra_feature_columns = "ProteoScopeR.peptide_count"
  )
  object <- ps_clean_platform_table(
    data, protein_mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, filter_contaminants, filter_decoys, transform, zero_as_missing
  )
  peptide_mapping <- ps_long_mapping(
    feature_id = peptide, sample_id = sample, intensity = intensity,
    protein_id = protein, peptide_id = peptide, gene = gene,
    description = description, level = "peptide"
  )
  linked <- ps_prepare_linked_peptides(data, peptide_mapping, protein)
  peptide_object <- ps_clean_platform_table(
    linked$data, linked$mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, filter_contaminants, filter_decoys, transform, zero_as_missing
  )
  ps_attach_peptide_assay(object, peptide_object, "Skyline peptides")
}

ps_process_olink <- function(data, method, platform, sample_metadata,
                             sample_id_prefix, duplicate_method, transform,
                             zero_as_missing) {
  sample_type <- ps_find_exact_column(data, c("SampleType", "Sample Type"))
  sample_qc <- ps_find_exact_column(data, c("SampleQC", "Sample QC"))
  assay_qc <- ps_find_exact_column(data, c("AssayQC", "Assay QC"))
  if (!is.null(sample_type) && any(toupper(as.character(data[[sample_type]])) == "SAMPLE", na.rm = TRUE)) {
    sample_type_values <- toupper(as.character(data[[sample_type]]))
    data <- data[!is.na(sample_type_values) & sample_type_values == "SAMPLE", , drop = FALSE]
  }
  for (column in Filter(Negate(is.null), c(sample_qc, assay_qc))) {
    values <- toupper(as.character(data[[column]]))
    if (any(values == "PASS", na.rm = TRUE)) {
      data <- data[is.na(values) | values == "PASS", , drop = FALSE]
    }
  }
  sample <- ps_find_exact_column(
    data, c("SampleID", "Sample Id", "Sample"), TRUE, "Olink sample identifier"
  )
  feature <- ps_find_exact_column(
    data, c("OlinkID", "Olink ID", "Assay"), TRUE, "Olink assay identifier"
  )
  intensity <- ps_find_exact_column(
    data, c("NPX", "Normalized NPX"), TRUE, "Olink NPX value"
  )
  protein <- ps_find_exact_column(data, c("UniProt", "UniProt ID", "Protein ID"))
  gene <- ps_find_exact_column(data, c("Assay", "Gene", "Gene Symbol"))
  description <- ps_find_exact_column(data, c("Assay Name", "Protein Name"))
  assay_type <- ps_find_exact_column(data, c("AssayType", "Assay Type"))
  if (!is.null(assay_type)) {
    controls <- grepl("ctrl|control", as.character(data[[assay_type]]), ignore.case = TRUE)
    data <- data[!controls, , drop = FALSE]
  }
  mapping <- ps_long_mapping(
    feature_id = feature, sample_id = sample, intensity = intensity,
    protein_id = protein, gene = gene, description = description,
    level = "protein",
    extra_feature_columns = Filter(
      Negate(is.null),
      c("Panel", "PlateID", "Plate Id", "Block", "AssayType", "OlinkID")
    )
  )
  ps_clean_platform_table(
    data, mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, FALSE, FALSE, transform, zero_as_missing
  )
}

ps_process_somascan <- function(input, filename, method, platform,
                                sample_metadata, sample_id_prefix,
                                duplicate_method, transform, zero_as_missing) {
  extension <- if (is.character(input) && length(input) == 1L) {
    tolower(tools::file_ext(filename %||% basename(input)))
  } else {
    ""
  }
  if (identical(extension, "adat")) {
    ps_require("SomaDataIO", "SomaScan ADAT import")
    adat <- SomaDataIO::read_adat(input)
    analytes <- SomaDataIO::getAnalytes(adat)
    if (length(analytes) < 2L) {
      stop("The ADAT file contains fewer than two analyte columns.", call. = FALSE)
    }
    adat_data <- as.data.frame(adat, stringsAsFactors = FALSE, check.names = FALSE)
    sample_column <- ps_find_exact_column(
      adat_data, c("SampleId", "SampleID", "Sample Id", "SomaId", "Soma ID", "Sample")
    )
    sample_names <- if (!is.null(sample_column)) {
      as.character(adat_data[[sample_column]])
    } else if (!is.null(rownames(adat_data))) {
      rownames(adat_data)
    } else {
      paste0("Sample", seq_len(nrow(adat_data)))
    }
    sample_names[is.na(sample_names) | !nzchar(trimws(sample_names))] <- paste0(
      "Sample", which(is.na(sample_names) | !nzchar(trimws(sample_names)))
    )
    sample_names <- make.unique(sample_names)
    sample_by_analyte <- as.matrix(data.frame(
      lapply(adat_data[analytes], ps_numeric), check.names = FALSE
    ))
    quantitative <- as.data.frame(t(sample_by_analyte), check.names = FALSE)
    names(quantitative) <- sample_names
    quantitative$ProteoScopeR.feature_id <- analytes
    quantitative <- quantitative[c("ProteoScopeR.feature_id", sample_names)]
    annotation <- tryCatch(
      as.data.frame(SomaDataIO::getAnalyteInfo(adat), stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )
    annotation_columns <- character()
    if (!is.null(annotation) && nrow(annotation) > 0L) {
      annotation_id <- ps_find_exact_column(annotation, c("AptName", "SeqId", "SomaId"))
      if (!is.null(annotation_id)) {
        annotation <- annotation[
          match(quantitative$ProteoScopeR.feature_id, as.character(annotation[[annotation_id]])),
          ,
          drop = FALSE
        ]
        annotation_columns <- setdiff(names(annotation), names(quantitative))
        quantitative <- cbind(quantitative, annotation[annotation_columns])
      }
    }
    if (is.null(sample_metadata)) {
      internal_metadata <- adat_data[setdiff(names(adat_data), analytes)]
      internal_metadata$sample_id <- sample_names
      sample_metadata <- internal_metadata
    }
    protein <- ps_find_exact_column(quantitative, c("UniProt", "UniProt ID"))
    gene <- ps_find_exact_column(
      quantitative, c("EntrezGeneSymbol", "Gene Symbol", "GeneName", "Target")
    )
    description <- ps_find_exact_column(
      quantitative, c("TargetFullName", "Target Name", "Target")
    )
    mapping <- ps_wide_mapping(
      quantitative,
      feature_id = "ProteoScopeR.feature_id",
      protein_id = protein,
      gene = gene,
      description = description,
      level = "protein",
      intensity_columns = sample_names,
      extra_feature_columns = annotation_columns
    )
    return(ps_clean_platform_table(
      quantitative, mapping, method, platform, sample_metadata, sample_id_prefix,
      duplicate_method, FALSE, FALSE, transform, zero_as_missing
    ))
  }

  data <- ps_as_platform_table(input, filename)
  feature <- ps_find_exact_column(
    data,
    c("SeqId", "AptName", "SomaId", "Feature ID", "Target"),
    TRUE,
    "SomaScan feature identifier"
  )
  protein <- ps_find_exact_column(data, c("UniProt", "UniProt ID"))
  gene <- ps_find_exact_column(data, c("EntrezGeneSymbol", "Gene Symbol", "GeneName", "Target"))
  description <- ps_find_exact_column(data, c("TargetFullName", "Target Name", "Target"))
  mapping <- ps_wide_mapping(
    data, feature_id = feature, protein_id = protein, gene = gene,
    description = description, level = "protein"
  )
  ps_clean_platform_table(
    data, mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, FALSE, FALSE, transform, zero_as_missing
  )
}

ps_process_other <- function(input, filename, method, platform, mapping,
                             sample_metadata, sample_id_prefix, duplicate_method,
                             filter_contaminants, filter_decoys, transform,
                             zero_as_missing, assay_name, level) {
  extension <- if (is.character(input) && length(input) == 1L) {
    tolower(tools::file_ext(filename %||% basename(input)))
  } else {
    ""
  }
  if (extension %in% c("rds", "rda", "rdata")) {
    object <- ps_load_r_object(
      input,
      filename = filename %||% basename(input),
      assay_name = assay_name,
      level = level %||% "protein"
    )
    object <- ps_apply_import_metadata(object, sample_metadata, sample_id_prefix)
    object$source$selection_mode <- "explicit"
    return(object)
  }
  data <- ps_as_platform_table(input, filename)
  if (is.null(mapping)) {
    mapping <- ps_suggest_mapping(
      data,
      format = "generic_matrix",
      level = level %||% "protein"
    )
  }
  if (!is.null(level) && nzchar(level)) mapping$level <- level
  ps_clean_platform_table(
    data, mapping, method, platform, sample_metadata, sample_id_prefix,
    duplicate_method, filter_contaminants, filter_decoys, transform, zero_as_missing
  )
}

ps_input_file_record <- function(role, input, filename = NULL) {
  path_input <- is.character(input) && length(input) == 1L && file.exists(input)
  data.frame(
    role = role,
    filename = filename %||% if (path_input) basename(input) else "<data.frame>",
    md5 = if (path_input) unname(tools::md5sum(input)) else NA_character_,
    stringsAsFactors = FALSE
  )
}

#' Import data through an explicitly selected platform pipeline
#'
#' This function does not detect or change the selected platform. DIA-NN and
#' Spectronaut require both a protein-group table and a peptide/precursor table;
#' the latter is retained as a linked assay in `peptide_data`.
#'
#' @param method `DDA`, `DIA`, or `affinity-based`.
#' @param platform A platform returned by [proteomics_platforms()].
#' @param protein_file Protein-group/protein input path or data frame.
#' @param peptide_file Required peptide/precursor input for DIA-NN and
#'   Spectronaut; otherwise optional and ignored.
#' @param sample_metadata Optional metadata path or data frame.
#' @param sample_metadata_filename Optional original metadata filename.
#' @param protein_filename Optional original protein filename when a data frame
#'   is supplied.
#' @param peptide_filename Optional original peptide filename.
#' @param mapping Explicit mapping for `Other format`.
#' @param duplicate_method Duplicate-ID aggregation method.
#' @param filter_contaminants Remove contaminants where the platform exposes
#'   them.
#' @param filter_decoys Remove reverse/decoy entries where available.
#' @param transform `auto`, `log2`, or `none`.
#' @param zero_as_missing Optional override. Olink preserves zero NPX values by
#'   default; other pipelines treat zeros as missing.
#' @param sample_id_prefix Optional prefix for generated sample identifiers.
#' @param assay_name Optional assay name for an R object uploaded as Other.
#' @param level Optional feature-level override for Other.
#' @return A validated `ProteoScopeData` object.
#' @export
import_platform_data <- function(method,
                                 platform,
                                 protein_file,
                                 peptide_file = NULL,
                                 sample_metadata = NULL,
                                 sample_metadata_filename = NULL,
                                 protein_filename = NULL,
                                 peptide_filename = NULL,
                                 mapping = NULL,
                                 duplicate_method = "median",
                                 filter_contaminants = TRUE,
                                 filter_decoys = TRUE,
                                 transform = c("auto", "log2", "none"),
                                 zero_as_missing = NULL,
                                 sample_id_prefix = NULL,
                                 assay_name = NULL,
                                 level = NULL) {
  method <- ps_normalize_method(method)
  platform <- ps_normalize_platform(method, platform)
  transform <- match.arg(transform)
  contract <- ps_platform_contract(method, platform)
  if (isTRUE(contract$needs_auxiliary) && is.null(peptide_file)) {
    stop(
      contract$platform_label, " requires both the protein-group and ",
      "peptide/precursor files.",
      call. = FALSE
    )
  }
  metadata <- ps_as_sample_metadata(sample_metadata, sample_metadata_filename)
  zero_as_missing <- if (is.null(zero_as_missing)) {
    !identical(platform, "olink")
  } else {
    isTRUE(zero_as_missing)
  }

  common <- list(
    method = method,
    platform = platform,
    sample_metadata = metadata,
    sample_id_prefix = sample_id_prefix,
    duplicate_method = duplicate_method,
    filter_contaminants = filter_contaminants,
    filter_decoys = filter_decoys,
    transform = transform,
    zero_as_missing = zero_as_missing
  )
  object <- if (identical(platform, "somascan")) {
    do.call(
      ps_process_somascan,
      c(
        list(input = protein_file, filename = protein_filename),
        common[c(
          "method", "platform", "sample_metadata", "sample_id_prefix",
          "duplicate_method", "transform", "zero_as_missing"
        )]
      )
    )
  } else if (identical(platform, "other")) {
    do.call(
      ps_process_other,
      c(
        list(
          input = protein_file, filename = protein_filename, mapping = mapping,
          assay_name = assay_name, level = level
        ),
        common
      )
    )
  } else {
    protein_data <- ps_as_platform_table(protein_file, protein_filename)
    if (identical(platform, "maxquant")) {
      do.call(ps_process_maxquant, c(list(data = protein_data), common))
    } else if (identical(platform, "proteome_discoverer")) {
      do.call(ps_process_proteome_discoverer, c(list(data = protein_data), common))
    } else if (identical(platform, "fragpipe")) {
      do.call(ps_process_fragpipe, c(list(data = protein_data), common))
    } else if (identical(platform, "diann")) {
      peptide_data <- ps_as_platform_table(peptide_file, peptide_filename)
      do.call(
        ps_process_diann,
        c(list(protein_data = protein_data, peptide_data = peptide_data), common)
      )
    } else if (identical(platform, "spectronaut")) {
      peptide_data <- ps_as_platform_table(peptide_file, peptide_filename)
      do.call(
        ps_process_spectronaut,
        c(list(protein_data = protein_data, peptide_data = peptide_data), common)
      )
    } else if (identical(platform, "skyline")) {
      do.call(ps_process_skyline, c(list(data = protein_data), common))
    } else if (identical(platform, "olink")) {
      do.call(
        ps_process_olink,
        c(
          list(data = protein_data),
          common[c(
            "method", "platform", "sample_metadata", "sample_id_prefix",
            "duplicate_method", "transform", "zero_as_missing"
          )]
        )
      )
    } else {
      stop("No processor is registered for platform '", platform, "'.", call. = FALSE)
    }
  }

  file_records <- list(
    ps_input_file_record("protein", protein_file, protein_filename)
  )
  if (!is.null(peptide_file)) {
    file_records[[length(file_records) + 1L]] <- ps_input_file_record(
      "peptide_or_precursor", peptide_file, peptide_filename
    )
  }
  if (!is.null(sample_metadata)) {
    file_records[[length(file_records) + 1L]] <- ps_input_file_record(
      "sample_metadata", sample_metadata, sample_metadata_filename
    )
  }
  object$source$method <- method
  object$source$platform <- contract$platform_label
  object$source$platform_key <- platform
  object$source$selection_mode <- "explicit"
  object$source$input_contract <- contract
  object$source$files <- ps_bind_rows(file_records)
  object$source$filename <- paste(object$source$files$filename, collapse = "; ")
  object$source$md5 <- object$source$files$md5
  validate_proteomics_data(object, stop_on_error = TRUE)
  ps_add_event(object, "platform_import_completed", list(
    method = method,
    platform = contract$platform_label,
    files = object$source$files$filename
  ))
}

#' Convert a canonical assay to MSstats-format long data
#' @param matrix Log2 feature-by-sample matrix.
#' @param sample_data Aligned sample metadata.
#' @param group_var Group/condition column.
#' @param subject_var Biological-replicate column.
#' @export
canonical_to_msstats <- function(matrix,
                                 sample_data,
                                 group_var = "group",
                                 subject_var = "subject") {
  matrix <- as.matrix(matrix)
  if ("sample_id" %notin% names(sample_data)) {
    stop("sample_data must contain a sample_id column.", call. = FALSE)
  }
  if (group_var %notin% names(sample_data)) {
    stop("Unknown MSstats condition column: ", group_var, call. = FALSE)
  }
  sample_data <- sample_data[match(colnames(matrix), sample_data$sample_id), , drop = FALSE]
  if (anyNA(sample_data$sample_id)) {
    stop("Sample metadata cannot be aligned to the matrix.", call. = FALSE)
  }
  grid <- expand.grid(
    feature_id = rownames(matrix),
    sample_id = colnames(matrix),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  meta_index <- match(grid$sample_id, sample_data$sample_id)
  biological_replicate <- if (subject_var %in% names(sample_data)) {
    as.character(sample_data[[subject_var]][meta_index])
  } else {
    grid$sample_id
  }
  data.frame(
    ProteinName = grid$feature_id,
    PeptideSequence = grid$feature_id,
    PrecursorCharge = 1L,
    FragmentIon = NA_character_,
    ProductCharge = NA_integer_,
    IsotopeLabelType = "L",
    Condition = as.character(sample_data[[group_var]][meta_index]),
    BioReplicate = biological_replicate,
    Run = grid$sample_id,
    Fraction = 1L,
    Intensity = 2^as.vector(matrix),
    stringsAsFactors = FALSE
  )
}

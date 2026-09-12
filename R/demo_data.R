# =============================================================================
# File: demo_data.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Reproducible realistic proteomics demonstration-data simulation.
# =============================================================================

#' Simulate a realistic quantitative proteomics dataset
#'
#' The simulation represents two independent biological groups and contains
#' batch effects, true differential proteins, intensity-dependent dropout,
#' contaminants, and peptide-level profiles. Every sample has a unique subject
#' identifier; no pairing or repeated-measures structure is implied.
#'
#' @param n_proteins Number of protein features.
#' @param replicates Number of samples per group.
#' @param seed Random seed.
#' @return A `ProteoScopeData` object.
#' @export
simulate_proteomics_data <- function(n_proteins = 600L,
                                     replicates = 5L,
                                     seed = 1701L) {
  n_proteins <- as.integer(n_proteins)
  replicates <- as.integer(replicates)
  set.seed(seed)

  groups <- rep(c("Control", "Treatment"), each = replicates)
  n_samples <- length(groups)
  sample_ids <- paste0(substr(groups, 1L, 1L), seq_len(n_samples))
  batch <- rep(c("Batch1", "Batch2"), length.out = n_samples)

  baseline <- stats::rnorm(n_proteins, mean = 24, sd = 2.6)
  effect <- rep(0, n_proteins)
  n_up <- max(10L, floor(n_proteins * 0.07))
  n_down <- max(10L, floor(n_proteins * 0.06))
  effect[seq_len(n_up)] <- stats::rnorm(n_up, 1.4, 0.25)
  effect[seq.int(n_up + 1L, n_up + n_down)] <- stats::rnorm(n_down, -1.3, 0.25)

  mat <- matrix(
    baseline,
    nrow = n_proteins,
    ncol = n_samples,
    dimnames = list(
      paste0("P", sprintf("%05d", seq_len(n_proteins))),
      sample_ids
    )
  )
  mat <- mat + matrix(stats::rnorm(length(mat), 0, 0.38), nrow = n_proteins)
  mat[, groups == "Treatment"] <- mat[, groups == "Treatment", drop = FALSE] + effect
  mat[, batch == "Batch2"] <- mat[, batch == "Batch2", drop = FALSE] + 0.45
  sample_shift <- stats::rnorm(n_samples, 0, 0.28)
  mat <- sweep(mat, 2L, sample_shift, "+")

  dropout_probability <- stats::plogis((20.8 - mat) / 1.2)
  missing <- matrix(stats::runif(length(mat)), nrow = n_proteins) < dropout_probability
  missing[, n_samples] <- missing[, n_samples] | stats::runif(n_proteins) < 0.08
  mat[missing] <- NA_real_

  feature_data <- data.frame(
    feature_id = rownames(mat),
    gene_name = paste0("GENE", seq_len(n_proteins)),
    protein_description = paste("Simulated protein", seq_len(n_proteins)),
    peptide_count = sample(1:18, n_proteins, replace = TRUE),
    contaminant = seq_len(n_proteins) > n_proteins - max(3L, floor(n_proteins * 0.01)),
    decoy = FALSE,
    protein_group_size = sample(c(1L, 1L, 1L, 2L), n_proteins, replace = TRUE),
    truth = c(
      rep("up", n_up), rep("down", n_down),
      rep("null", n_proteins - n_up - n_down)
    ),
    stringsAsFactors = FALSE,
    row.names = rownames(mat)
  )

  subject <- paste0("S", seq_len(n_samples))
  sample_data <- data.frame(
    sample_id = sample_ids,
    group = groups,
    batch = batch,
    subject = subject,
    time = rep("Endpoint", n_samples),
    treatment = groups,
    age = round(stats::rnorm(n_samples, 54, 8)),
    sex = rep(c("F", "M"), length.out = n_samples),
    dose = ifelse(groups == "Treatment", 10, 0),
    plex = batch,
    reference = seq_len(n_samples) %in% seq_len(min(2L, n_samples)),
    stringsAsFactors = FALSE,
    row.names = sample_ids
  )

  peptide_ids <- unlist(lapply(rownames(mat), function(id) paste0(id, "_pep", 1:3)))
  peptide_protein <- rep(rownames(mat), each = 3L)
  peptide_mat <- mat[peptide_protein, , drop = FALSE] +
    matrix(stats::rnorm(length(peptide_ids) * n_samples, 0, 0.3), nrow = length(peptide_ids))
  rownames(peptide_mat) <- peptide_ids
  peptide_data <- list(
    assay = peptide_mat,
    feature_data = data.frame(
      feature_id = peptide_ids,
      protein_id = peptide_protein,
      sequence = paste0("PEPTIDE", seq_along(peptide_ids)),
      stringsAsFactors = FALSE,
      row.names = peptide_ids
    )
  )

  out <- new_proteoscope_data(
    assay = mat,
    sample_data = sample_data,
    feature_data = feature_data,
    level = "protein",
    scale = "log2",
    source = list(
      format = "ProteoScopeR simulation",
      seed = seed,
      design_type = "independent",
      experimental_unit = "sample",
      repeated_measures = FALSE,
      truth = list(up = n_up, down = n_down)
    ),
    peptide_data = peptide_data
  )
  ps_add_event(
    out,
    "simulation_completed",
    list(seed = seed, design_type = "independent")
  )
}

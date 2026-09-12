# =============================================================================
# File: generate_demo_data.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Recreate the optional packaged demonstration dataset.
# =============================================================================

if (!requireNamespace("pkgload", quietly = TRUE)) {
  stop("Install pkgload before running this script.", call. = FALSE)
}

pkgload::load_all(".", quiet = TRUE)
demo_proteomics <- ProteoScopeR::simulate_proteomics_data(
  n_proteins = 600L,
  replicates = 6L,
  seed = 1701L
)

dir.create("data", showWarnings = FALSE, recursive = TRUE)
save(
  demo_proteomics,
  file = file.path("data", "demo_proteomics.rda"),
  compress = "xz",
  version = 3
)

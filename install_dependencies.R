# =============================================================================
# File: install_dependencies.R
# Project: ProteoScopeR
# Version: 1.0.0
# Date: 2026-09-10
# Author: Benbo Gao <gaobenbo@gmail.com>
# Organization: Biomedical Research Center of Sir Run Run Shaw Hospital,
#   Zhejiang University School of Medicine, Hangzhou 310016
# Copyright (c) 2026 Benbo Gao. Licensed under the MIT License.
# Purpose: Install ProteoScopeR dependencies from CRAN and Bioconductor.
# =============================================================================

if (is.null(getOption("repos")) || "@CRAN@" %in% getOption("repos")) {
  options(repos = c(CRAN = "https://cloud.r-project.org"))
}

cran_packages <- c(
  "bslib", "DT", "emmeans", "future.apply", "ggplot2", "jsonlite", "knitr",
  "lmerTest", "missForest", "pkgload", "readxl", "remotes",
  "rmarkdown", "shiny", "shinyjqui", "SomaDataIO", "testthat", "uwot",
  "yaml", "zip"
)

missing_cran <- cran_packages[!vapply(
  cran_packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)]
if (length(missing_cran) > 0L) {
  utils::install.packages(missing_cran)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  utils::install.packages("BiocManager")
}

bioconductor_packages <- c(
  "Biobase", "impute", "imputeLCMD", "limma", "MSstats", "msqrob2",
  "preprocessCore", "proDA", "QFeatures", "SummarizedExperiment", "vsn"
)

missing_bioconductor <- bioconductor_packages[!vapply(
  bioconductor_packages,
  requireNamespace,
  logical(1),
  quietly = TRUE
)]
if (length(missing_bioconductor) > 0L) {
  BiocManager::install(missing_bioconductor, ask = FALSE, update = FALSE)
}

message("ProteoScopeR dependency installation is complete.")

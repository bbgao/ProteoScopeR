# Generates a self-consistent example schema, instructions and response using the installed release.
# This uses synthetic data only. Run from a writable directory.
data <- ProteoScopeR::simulate_proteomics_data(n_proteins = 100, replicates = 4, seed = 1701)
design <- ProteoScopeR::build_design(data$sample_data)
design$contrast_strings <- "Treatment-Control"
design$contrasts <- ProteoScopeR::build_contrast_matrix(design$contrast_strings, design)
normalization <- list(selected_method = "median")
normalization$comparison <- ProteoScopeR::compare_normalizations(
  ProteoScopeR::analysis_assay(data), data$sample_data, methods = c("none", "median"))
normalization$selected_matrix <- normalization$comparison$matrices$median
missing <- list(selected_method = "none")
missing$comparison <- ProteoScopeR::compare_missing_methods(
  normalization$selected_matrix, data$sample_data, methods = c("none", "complete_case"))
cfg <- ProteoScopeR:::ps_config_from_state(data, design, normalization = normalization,
  missing = missing, differential = list(engines = "linear_model"))
ProteoScopeR::export_ai_review_package(data, cfg, design = design,
  normalization = normalization, missing = missing,
  differential = list(engines = "linear_model"), output_file = "synthetic_AI_review.zip")
# The ZIP contains the exact current schema, model instructions, and a valid
# example with singleton engine arrays. Replace template evidence before analysis.

ps_test_final_fixture <- function() {
  data <- ProteoScopeR::simulate_proteomics_data(n_proteins = 40L, replicates = 4L, seed = 1701L)
  design <- ProteoScopeR::build_design(data$sample_data)
  design$contrast_strings <- 'Treatment-Control'
  config <- ProteoScopeR:::ps_config_from_state(data, design,
    normalization = list(selected_method = 'median'),
    missing = list(selected_method = 'minprob'),
    differential = list(engines = 'linear_model'))
  config$missing_data$candidate_methods <- c('minprob', 'none')
  decisions <- data.frame(decision = 'missing_data_method', final_value = 'none', status = 'manual')
  list(data = data, config = ProteoScopeR::lock_final_config(config, decisions))
}


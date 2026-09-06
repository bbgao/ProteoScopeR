# Run from any directory:
# Rscript /path/to/ProteoScopeR_v0.2.3/case-study/reproduce_case_study.R
# An optional first argument chooses the output directory.
arguments <- base::commandArgs(trailingOnly = FALSE)
script_argument <- base::grep('^--file=', arguments, value = TRUE)
if (!base::length(script_argument)) {
  base::stop('Run this script with Rscript so its input directory can be located.')
}
script <- base::sub('^--file=', '', script_argument[[1L]])
case_dir <- base::dirname(base::normalizePath(script, mustWork = TRUE))
args <- base::commandArgs(trailingOnly = TRUE)
out <- if (base::length(args)) args[[1L]] else base::file.path(case_dir, 'reproduced')
base::dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- base::normalizePath(out, mustWork = TRUE)
if (!base::requireNamespace('ProteoScopeR', quietly = TRUE) ||
    utils::packageVersion('ProteoScopeR') < '0.2.3') {
  base::stop('Install ProteoScopeR 0.2.3 or newer before running this script.')
}
data <- base::readRDS(base::file.path(case_dir, 'input', 'ProteoScopeData_20260904.rds'))
config <- ProteoScopeR::import_proteoscope_config(
  base::file.path(case_dir, 'results', 'approved_final_config.json'), data)
base::options(ProteoScopeR.log_dir = base::file.path(out, 'log'))
state <- ProteoScopeR::run_final_analysis(data, config, workers = 1L)
base::saveRDS(state, base::file.path(out, 'approved_analysis_state.rds'))
utils::write.csv(state$differential$result$results,
  base::file.path(out, 'differential_results.csv'), row.names = FALSE)
ProteoScopeR::export_ai_interpretation_package(data, config, state$differential,
  base::file.path(out, 'final_interpretation.zip'))
ProteoScopeR::export_analysis_bundle(state$data, state$design, state$normalization,
  state$missing, state$differential, base::file.path(out, 'reproducible_bundle.zip'),
  filtering = state$filtering, final_config = config)
base::writeLines(utils::capture.output(utils::sessionInfo()),
  base::file.path(out, 'sessionInfo.txt'))
base::message('Analysis and exports saved in: ', out)

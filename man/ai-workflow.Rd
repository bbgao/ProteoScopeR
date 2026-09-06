\name{ai-workflow}
\alias{export_proteoscope_config}
\alias{import_proteoscope_config}
\alias{validate_proteoscope_config}
\alias{export_ai_review_package}
\alias{import_ai_recommendations}
\alias{validate_ai_recommendations}
\alias{lock_final_config}
\alias{export_ai_interpretation_package}
\title{Create and Validate Scientist-Controlled AI Review Packages}
\description{
Export deterministic Pass 1 evidence, validate structured recommendations,
record scientist decisions, lock an approved configuration, and export the
final interpretation package. After locking, run \code{run_final_analysis()}
or click Run approved analysis. Final export requires its execution receipt.
}
\details{
AI recommendations do not execute calculations or automatically remove
samples. Configuration checksums and decision audits connect recommendations
to the reviewed analysis state.
}
\keyword{utilities}

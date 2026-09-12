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
Pass \code{config} to \code{validate_ai_recommendations()} or
\code{import_ai_recommendations()} to enforce the reviewed candidate methods
and \code{review_id}. The Shiny importer supplies the current configuration.
The supported schema subset is checked without scalar coercion or silent
deduplication. Legacy responses without a review ID raise a provenance warning.
Model provenance is optional and missing values are reported as not recorded.
Both AI export functions accept \code{redact_sample_labels = TRUE} by default.
This pseudonymizes identifiers and omits unused sample metadata from the external
copy; it does not anonymize clinical data. Native analysis data are not modified.
Inspect every archive before external transfer. Redacted configuration copies
are non-executable and cannot replace the native locked configuration.
Scientist rationale is required for flagged-sample and modified/rejected decisions.
}
\keyword{utilities}

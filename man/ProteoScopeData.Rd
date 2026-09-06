\name{ProteoScopeData}
\alias{new_proteoscope_data}
\alias{validate_proteomics_data}
\alias{default_sample_metadata}
\alias{analysis_assay}
\alias{as_proteoscope_data}
\alias{as_summarized_experiment}
\alias{as_qfeatures}
\alias{print.ProteoScopeData}
\title{Create, Validate, Convert, and Inspect ProteoScopeData Objects}
\description{
Functions for constructing the canonical ProteoScopeR data container,
validating assay and metadata alignment, accessing the current assay, and
converting to or from supported Bioconductor containers.
}
\details{
A \code{ProteoScopeData} object contains a feature-by-sample assay, aligned
sample and feature annotations, quantification level and scale, source
metadata, optional peptide data, and provenance events.
}
\seealso{\code{\link{import_platform_data}}, \code{\link{simulate_proteomics_data}}}
\keyword{data}

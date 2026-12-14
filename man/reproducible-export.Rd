\name{reproducible-export}
\alias{export_analysis_bundle}
\alias{export_xomics_rdata}
\title{Export a Reproducible ProteoScopeR Analysis Bundle}
\description{
Create a ZIP bundle containing analysis data, parameters, validation and
a combined analysis PDF, sensitivity reports, statistical results, checksums, reproduction scripts,
package versions, and session information.
}
\details{
For xOmicsShiny export, \code{zero_nonfinite = FALSE} preserves the downstream
measurements. Set it to \code{TRUE} to replace nonfinite downstream intensities
with zero in the exported wide and long assays and derived group summaries.
The \code{zero_nonfinite} attribute of \code{MetaData} records the choice.
}
\keyword{utilities}

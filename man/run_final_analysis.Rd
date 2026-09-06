\name{run_final_analysis}
\alias{run_final_analysis}
\title{Execute a Scientist-Approved Proteomics Analysis}
\usage{run_final_analysis(data, final_config, workers = NULL)}
\arguments{
\item{data}{Original, unfiltered \code{ProteoScopeData} used for approval.}
\item{final_config}{Configuration returned by \code{lock_final_config()}.}
\item{workers}{Maximum differential-analysis workers, as in \code{run_differential()}.}
}
\description{Rebuild the approved design, apply approved sample exclusions and detection filtering, normalize the assay, handle missing values, and fit the approved statistical engines.}
\details{Screening results are never reused as final results. Missingness-aware engines receive the normalized matrix before imputation. The returned execution receipt links the locked configuration, original assay and metadata, calculated matrices and statistical results. An engine failure prevents completion of the approved run. Older screening exports without a receipt must be rerun before final interpretation export.}
\value{A list with data, design, filtering, normalization, missing, differential, input_fingerprint and final_config entries. The differential entry contains the execution receipt.}
\seealso{\code{lock_final_config}, \code{export_ai_interpretation_package}}

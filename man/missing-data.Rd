\name{missing-data}
\alias{diagnose_missingness}
\alias{impute_proteomics}
\alias{compare_missing_methods}
\title{Diagnose and Analyze Missing Proteomics Values}
\description{
Summarize missingness evidence, apply an explicit downstream strategy, and
compare sensitivity across plausible missing-data methods.
}
\details{
Mechanism classifications are evidence summaries rather than causal proofs.
Missingness-aware engines can use the retained normalized non-imputed matrix.
For \code{method = "minprob"}, version 1.0.0 calls
\code{imputeLCMD::impute.MinProb} with \code{q = 0.01} and
\code{tune.sigma = 1} by default. Set \code{minprob_q} and
\code{minprob_tune_sigma} in \code{impute_proteomics()} to change them.
The seed defaults to 1701. Algorithm identity, parameters and dependency
version are recorded in the \code{imputation_parameters} matrix attribute.
The retired \code{minprob_shift} and \code{minprob_width} arguments now
raise an error: the earlier custom Gaussian implementation is not canonical
MinProb and must not be silently substituted when replaying historical results.
}
\keyword{NA}

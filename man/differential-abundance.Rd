\name{differential-abundance}
\alias{run_differential}
\alias{ps_statistical_engine_comparison}
\title{Run and Compare Differential-Abundance Engines}
\description{
Run one or more supported statistical engines, standardize their outputs, and
summarize agreement, consensus, set membership, and threshold-specific protein
counts.
}
\details{
Multiple engines can run sequentially, with Windows PSOCK workers, or with
forked workers on Unix-like systems. Statistical-engine comparison counts each
protein once per engine and contrast at raw and adjusted p-value cutoffs of
0.05 and 0.01.
}
\keyword{models}

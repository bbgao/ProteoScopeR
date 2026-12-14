\name{normalization}
\alias{normalize_proteomics}
\alias{compare_normalizations}
\title{Normalize Proteomics Data and Compare Methods}
\description{
Apply a selected normalization method or compare several methods using
distribution, variation, correlation, mean-variance, batch, and sensitivity
metrics.
}
\details{
Available methods include none, median, global scaling, quantile, variance
stabilizing, cyclic loess, reference-based, and batch-aware approaches. No
single metric is treated as a universal best-method selector.
For log2 intensity x[i,j], median normalization subtracts the sample median
and adds the median of all finite sample medians. Global scaling uses the same
centering formula with sample offsets log2(sum(2^x[i,j])) over observed features.
Reference-channel normalization subtracts the feature-specific median of the
marked reference channels in the same plex. Internal-reference scaling adds
the mean of these reference profiles across plexes to that difference.
Batch-aware normalization fits group and batch terms on the log2 scale
and subtracts the estimated batch contribution. Confounded designs raise an error.
}
\keyword{manip}

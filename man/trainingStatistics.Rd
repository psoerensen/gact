% Scoped infrastructure help; signatures follow current exported R functions.
\name{trainingStatistics}
\alias{trainingStatistics}
\title{Form training-only holdout statistics}
\usage{
trainingStatistics(object, heldout, scale = TRUE, drop_constant = FALSE)
}
\arguments{
\item{object}{Prepared resource/statistics returned by the corresponding constructor.}
\item{heldout}{One or more partition IDs excluded completely before training transformations.}
\item{scale}{Standardize projected feature and response scatters by the residual dimension.}
\item{drop_constant}{Explicit training-only removal of zero-information features.}
}
\description{Form training-only holdout statistics.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

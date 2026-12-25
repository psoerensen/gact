% Scoped infrastructure help; signatures follow current exported R functions.
\name{subsetStatistics}
\alias{subsetStatistics}
\title{Subset prepared feature and trait coordinates}
\usage{
subsetStatistics(object, features = object$features, traits = object$traits)
}
\arguments{
\item{object}{Prepared resource/statistics returned by the corresponding constructor.}
\item{features}{Ordered unique prepared feature IDs to retain.}
\item{traits}{Trait count for planning, or ordered trait IDs for subsetting.}
}
\description{Subset prepared feature and trait coordinates.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

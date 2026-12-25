% Scoped infrastructure help; signatures follow current exported R functions.
\name{recoverStatisticsCache}
\alias{recoverStatisticsCache}
\title{Preserve and release a confirmed inactive preparation}
\usage{
recoverStatisticsCache(cache_dir, key, owner, confirm_inactive = FALSE)
}
\arguments{
\item{cache_dir}{Content-addressed cache root; original data and published entries are preserved.}
\item{key}{Complete content identity whose lock was inspected.}
\item{owner}{Complete expected owner receipt returned by inspectStatisticsCache.}
\item{confirm_inactive}{Explicit assertion that the recorded process/job has stopped. Recovery preserves interrupted data.}
}
\description{Preserve and release a confirmed inactive preparation.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

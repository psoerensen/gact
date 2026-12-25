% Scoped infrastructure help; signatures follow current exported R functions.
\name{appendStatisticsTraits}
\alias{appendStatisticsTraits}
\title{Add traits without recomputing feature cross-products}
\usage{
appendStatisticsTraits(object, layers, oldY, newY, assembly, provenance, W = NULL, cache_dir = NULL, memory_mb = 1024)
}
\arguments{
\item{object}{Prepared resource/statistics returned by the corresponding constructor.}
\item{layers}{Named labelled dense or Matrix CSC layers on one ordered observation axis.}
\item{oldY}{Original response matrix checked against its retained identity.}
\item{newY}{New complete labelled traits on the original common mask.}
\item{assembly}{Nonempty assembly/observation-axis declaration.}
\item{provenance}{Nonempty source/provenance declaration; no biological provenance is inferred.}
\item{W}{Labelled full-rank nuisance design on the identical row axis. NULL supplies an intercept.}
\item{cache_dir}{Content-addressed cache root; original data and published entries are preserved.}
\item{memory_mb}{Managed-resource/workspace admission allowance in MiB; runtime and unrelated caller objects are additional.}
}
\description{Add traits without recomputing feature cross-products.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

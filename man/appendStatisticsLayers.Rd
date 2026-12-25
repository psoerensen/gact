% Scoped infrastructure help; signatures follow current exported R functions.
\name{appendStatisticsLayers}
\alias{appendStatisticsLayers}
\title{Add annotation layers with exact cross-layer relationships}
\usage{
appendStatisticsLayers(object, old_layers, new_layers, Y, assembly, provenance, W = NULL, cache_dir = NULL,
    memory_mb = 1024)
}
\arguments{
\item{object}{Prepared resource/statistics returned by the corresponding constructor.}
\item{old_layers}{Original layers checked against their retained identity.}
\item{new_layers}{New uniquely named annotation layers on the original ordered rows.}
\item{Y}{Numeric observation-by-trait matrix with unique observation and trait labels.}
\item{assembly}{Nonempty assembly/observation-axis declaration.}
\item{provenance}{Nonempty source/provenance declaration; no biological provenance is inferred.}
\item{W}{Labelled full-rank nuisance design on the identical row axis. NULL supplies an intercept.}
\item{cache_dir}{Content-addressed cache root; original data and published entries are preserved.}
\item{memory_mb}{Managed-resource/workspace admission allowance in MiB; runtime and unrelated caller objects are additional.}
}
\description{Add annotation layers with exact cross-layer relationships.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

% Scoped infrastructure help; signatures follow current exported R functions.
\name{partitionStatistics}
\alias{partitionStatistics}
\title{Prepare raw partition moments}
\usage{
partitionStatistics(layers, Y, partition, assembly, provenance, W = NULL, mask = NULL, memory_mb = 1024)
}
\arguments{
\item{layers}{Named labelled dense or Matrix CSC layers on one ordered observation axis.}
\item{Y}{Numeric observation-by-trait matrix with unique observation and trait labels.}
\item{partition}{Nonmissing observation partition labels, for example chromosome identifiers.}
\item{assembly}{Nonempty assembly/observation-axis declaration.}
\item{provenance}{Nonempty source/provenance declaration; no biological provenance is inferred.}
\item{W}{Labelled full-rank nuisance design on the identical row axis. NULL supplies an intercept.}
\item{mask}{Optional logical common observation mask. Non-finite Y/W observations are excluded jointly.}
\item{memory_mb}{Managed-resource/workspace admission allowance in MiB; runtime and unrelated caller objects are additional.}
}
\description{Prepare raw partition moments.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

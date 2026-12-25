% Scoped infrastructure help; signatures follow current exported R functions.
\name{prepareStatistics}
\alias{prepareStatistics}
\title{Prepare reusable exact common-sample statistics}
\usage{
prepareStatistics(layers, Y, assembly, provenance, W = NULL, mask = NULL, cache_dir = NULL, memory_mb = 1024,
    scale = TRUE, route = c("auto", "Matrix", "direct", "gsea", "factor"))
}
\arguments{
\item{layers}{Named labelled dense or Matrix CSC layers on one ordered observation axis.}
\item{Y}{Numeric observation-by-trait matrix with unique observation and trait labels.}
\item{assembly}{Nonempty assembly/observation-axis declaration.}
\item{provenance}{Nonempty source/provenance declaration; no biological provenance is inferred.}
\item{W}{Labelled full-rank nuisance design on the identical row axis. NULL supplies an intercept.}
\item{mask}{Optional logical common observation mask. Non-finite Y/W observations are excluded jointly.}
\item{cache_dir}{Content-addressed cache root; original data and published entries are preserved.}
\item{memory_mb}{Managed-resource/workspace admission allowance in MiB; runtime and unrelated caller objects are additional.}
\item{scale}{Standardize projected feature and response scatters by the residual dimension.}
\item{route}{auto retains Matrix when admitted and selects exact sparse fallback for an unaffordable dense Gram; explicit Matrix/direct/gsea/factor overrides are available; gsea requires binary intercept-only input and factor requires full-rank C.}
}
\description{Prepare reusable exact common-sample statistics.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

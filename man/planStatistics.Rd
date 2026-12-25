% Scoped infrastructure help; signatures follow current exported R functions.
\name{planStatistics}
\alias{planStatistics}
\title{Inspect managed sufficient-statistic memory admission}
\usage{
planStatistics(layers, Y, nuisance_columns = 1, memory_mb = 1024, workers = 1, sampler_chains = 2,
    sampling_sweeps = 1000, traits = ncol(Y), route = c("auto", "Matrix", "direct", "gsea",
        "factor"), expected_reuse = 1)
}
\arguments{
\item{layers}{Named labelled dense or Matrix CSC layers on one ordered observation axis.}
\item{Y}{Numeric observation-by-trait matrix with unique observation and trait labels.}
\item{nuisance_columns}{Number of nuisance columns, including an explicit intercept if required.}
\item{memory_mb}{Managed-resource/workspace admission allowance in MiB; runtime and unrelated caller objects are additional.}
\item{workers}{Simultaneous independent preparations; input copies and per-worker workspaces are admitted.}
\item{sampler_chains}{Number of independent chain states for planning.}
\item{sampling_sweeps}{Sampling transitions used to estimate trace storage.}
\item{traits}{Trait count for planning, or ordered trait IDs for subsetting.}
\item{route}{auto retains Matrix when admitted and selects exact sparse fallback for an unaffordable dense Gram; explicit Matrix/direct/gsea/factor overrides are available; gsea requires binary intercept-only input and factor requires full-rank C.}
\item{expected_reuse}{Declared number of analyses; reported for inspection without inventing timing extrapolations.}
}
\description{Inspect managed sufficient-statistic memory admission.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

% Scoped infrastructure help; signatures follow current exported R functions.
\name{fitStatistics}
\alias{fitStatistics}
\title{Fit prepared statistics through the maintained gbayes interface}
\usage{
fitStatistics(object, method = "bayesC", memory_mb = 1024, control = list(), ...)
}
\arguments{
\item{object}{Prepared resource/statistics returned by the corresponding constructor.}
\item{method}{Maintained gbayes method. No new sampler is introduced.}
\item{memory_mb}{Managed-resource/workspace admission allowance in MiB; runtime and unrelated caller objects are additional.}
\item{control}{Owner controls; likelihood dimension and remaining memory are bound to preparation.}
\item{...}{Existing blr/mblr arguments, including labelled priors, seeds and continuation.}
}
\description{Fit prepared statistics through the maintained gbayes interface.}
\value{Prepared statistics, an inspectable plan, an ordinary owner fit or a verified cache/lock receipt, according to the function.}
\details{Experimental \code{learned_factors}, \code{sparse_factors}, \code{covariance_mcmc}, \code{annotation_selection} and
\code{conditional_activity} require exact dense, projected sparse or factorized complete statistics and installed
\code{gbayes_statistics}. Supply named \code{V} and \code{prior} through
\code{...}. These return single-chain experimental lists with preparation
identity. No continuation or reference-LD substitution is supported.
Local development interface. Independent observations are required; correlated-gene GLS remains with gsea. C=X'PX, S=X'PY and Q=Y'PY use one common mask and residual dimension n-rank(W). Dense C and an exact sparse-design descriptor have the same model; direct is not a truncated approximation. Cache locks are never stolen automatically. Native pointers must be reopened in each process. Memory estimates are admission estimates rather than OS peak-RSS guarantees. See development/infrastructure for qualification scope.}

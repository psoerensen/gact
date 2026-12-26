\name{prioritizeGWAS}
\alias{prioritizeGWAS}
\title{Experimental biological prioritisation on bounded GWAS score blocks}
\usage{
prioritizeGWAS(scores, ld, sets, provenance, method = "adaptive",
  held = NULL, V = NULL, layers = NULL, ridge = NULL,
  sampler = "integrated", learn = FALSE, integration = "mean",
  draws = 300L, burnin = 100L, seed = 1L, iterations = 240L,
  memory_mb = 512)
}
\arguments{
\item{scores, ld}{Finite marker by trait Z matrix and dense positive definite LD
with identical ordered marker names on both LD axes. Harmonise build, signed
alleles, ancestry and standardisation before fitting.}
\item{sets}{Named list of overlapping character marker vectors. Each needs
training support. Include held members in the same vectors.}
\item{provenance}{Nonempty description of study, alignment and sampling assumptions.}
\item{method}{Adaptive empirical Bayes (\code{adaptive}) or
\code{markerC_annotationC}, \code{markerR_annotationC},
\code{markerC_annotationR}, \code{markerR_annotationR}.
C denotes one nonzero variance and R a mixture.}
\item{held}{Optional independent chromosome list with scores and ld.
Disjoint IDs alone do not ensure independence.}
\item{V}{Labelled positive definite sampling covariance, required for multiple traits.}
\item{layers}{Named character strata in set order. The reserved label
\code{broad} permits variance selection and higher prior inclusion in MCMC.}
\item{ridge}{Named positive adaptive penalties. Default 32 per set.}
\item{sampler}{MCMC liability update, integrated, augmented or alternate.}
\item{learn}{Enable posterior marker hyperparameters and layer-specific
annotation inclusion and mixture weight learning.}
\item{integration}{Held projection by mean predictors, probit moment
approximation (moment), or averaging up to 24 evenly spaced conditional VI
fits (draw). Adaptive only accepts mean.}
\item{draws,burnin,seed}{Retained samples, discarded sweeps and reproducible seed.}
\item{iterations}{Adaptive training iteration limit.}
\item{memory_mb}{Estimated working budget in MiB. Allow additional room for R inputs and copies.}
}
\description{Requires the optional standalone gbayes package with profile support.
Fits a common score experiment with unit LD diagonal. Adaptive EB estimates
shared profiles. Posterior models use fixed shared and trait-specific loadings
for multiple traits. Use small complete regions only.}
\value{A list with fit (including pip and, for posterior models, annotation_pip
and annotation_draws), optional held estimates, provenance and ranking by trait.
Set ranks are maximum member PIPs, sensitive to set size. They are descriptive,
not posterior probabilities of causal sets. Held scores are used for inference.
This is not prospective prediction. Inspect convergence and bounded_predictors.
For a runnable example see \code{system.file("examples","prioritize.R",package="gact")}.}

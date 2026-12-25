#' Fit prepared exact statistics with the maintained gbayes sampler
#' @param object A full or subset prepareStatistics result.
#' @param method Existing gbayes method; defaults to BayesC.
#' @param memory_mb Managed preparation/statistics plus fit admission in MiB.
#' @param control Passed to gbayes, with likelihood dimension bound to preparation.
#' @param ... Existing blr/mblr arguments, including priors, seeds and continuation.
#' @return An ordinary gbayes bayesfit with the gact preparation identity.
#' @details Uses the installed owner sampler, including its summaries and exact
#' continuation contract. Numerical parity is distinct from biological calibration.
#' @export
fitStatistics <- function(object,method="bayesC",memory_mb=1024,control=list(),...) {
  if(!inherits(object,"gact_statistics"))stop("Expected prepared gact statistics.",call.=FALSE)
  if(!requireNamespace("gbayes",quietly=TRUE))stop("Install the standalone gbayes package.",call.=FALSE)
  if(!is.null(control$likelihoodDimension)&&control$likelihoodDimension!=object$dimension)
    stop("Fit likelihood dimension differs from preparation.",call.=FALSE)
  budget<-.gact_positive(memory_mb,"memory_mb")*1024^2-as.double(utils::object.size(object))
  if(budget<8192)stop("Statistics leave no fit workspace in memory_mb.",call.=FALSE)
  control$likelihoodDimension<-object$dimension
  if(!is.null(control$memoryLimit)&&(!is.numeric(control$memoryLimit)||length(control$memoryLimit)!=1||
      !is.finite(control$memoryLimit)||control$memoryLimit>budget))stop("control$memoryLimit exceeds the remaining managed budget.",call.=FALSE)
  if(is.null(control$memoryLimit))control$memoryLimit<-floor(budget)
  joint<-length(object$traits)>1L
  score<-if(joint)object$S else stats::setNames(as.vector(object$S),object$features)
  scatter<-if(joint)object$Q else as.double(object$Q)
  fun<-if(joint)gbayes::mblr else gbayes::blr
  fit<-fun(XX=object$C,Xy=score,yy=scatter,n=object$n,method=method,
    coding=list(preprocessing="residualized"),control=control,...)
  fit$provenance$gact<-list(statistics_identity=object$identity,assembly=object$metadata$assembly,
    provenance=object$metadata$provenance,observations=object$n,likelihood_dimension=object$dimension,
    feature_scales=object$feature_scales,response_scales=object$response_scales,
    inference_backend=if(inherits(object$C,"gbayes_factor_crossproducts"))"installed gbayes::blr/mblr; exact factorized coordinates" else if(inherits(object$C,"gbayes_sparse_crossproducts"))"installed gbayes::blr/mblr; exact sparse design plus low-rank nuisance" else "installed gbayes::blr/mblr; exact dense sufficient statistics")
  fit
}

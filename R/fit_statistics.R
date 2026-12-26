#' Fit prepared exact statistics with the maintained gbayes sampler
#' @param object A full or subset prepareStatistics result.
#' @param method Existing gbayes method; defaults to BayesC.
#' @param memory_mb Managed preparation/statistics plus fit admission in MiB.
#' @param control Passed to gbayes, with likelihood dimension bound to preparation.
#' @param ... Existing blr/mblr arguments, including priors, seeds and continuation.
#' @return An owner fit or experimental statistics list with the gact preparation identity.
#' @details Experimental learned_factors, sparse_factors, covariance_mcmc, annotation_selection and conditional_activity
#' use installed gbayes_statistics with named V and prior on dense, projected sparse or exact factor inputs.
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
  if(method %in% c("learned_factors","sparse_factors","conditional_activity","covariance_mcmc","annotation_selection")){
    if(!"gbayes_statistics" %in% getNamespaceExports("gbayes"))
      stop("Install a standalone gbayes with gbayes_statistics support.",call.=FALSE)
    if(!identical(object$metadata$covariance,"independent")||
       !(is.matrix(object$C)||inherits(object$C,c("gbayes_sparse_crossproducts","gbayes_factor_crossproducts")))||
       !is.matrix(object$S)||!is.matrix(object$Q))
      stop("Experimental methods require exact common-row statistics.",call.=FALSE)
    args<-list(...)
    if(length(args)!=2L||!setequal(names(args),c("V","prior")))
      stop("Supply only named V and prior for experimental statistics.",call.=FALSE)
    if("memory_limit_bytes" %in% names(control))
      stop("Use memory_mb or control$memoryLimit for managed admission.",call.=FALSE)
    control$likelihoodDimension<-NULL
    control$memory_limit_bytes<-control$memoryLimit
    control$memoryLimit<-NULL
    owner<-getExportedValue("gbayes","gbayes_statistics")
    fit<-owner(object$C,object$S,object$Q,args$V,object$dimension,object$identity,
               method,args$prior,control)
    fit$provenance$gact<-list(statistics_identity=object$identity,assembly=object$metadata$assembly,
      provenance=object$metadata$provenance,observations=object$n,likelihood_dimension=object$dimension,
      feature_scales=object$feature_scales,response_scales=object$response_scales,
      inference_backend=paste("installed gbayes_statistics, exact common rows",object$metadata$representation))
    return(fit)
  }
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

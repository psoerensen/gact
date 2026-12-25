#' Prepare unprojected partition moments for training-only holdouts
#' @param layers,Y,assembly,provenance,W,mask,memory_mb As in prepareStatistics.
#' @param partition Nonmissing observation partition labels (for example chromosomes).
#' @return Serializable raw moments. Projection/scaling is deferred until training selection.
#' @export
partitionStatistics <- function(layers,Y,partition,assembly,provenance,W=NULL,mask=NULL,memory_mb=1024) {
  if(!is.matrix(Y)||!is.numeric(Y)||!.gact_ids(rownames(Y))||!.gact_ids(colnames(Y)))stop("Invalid labelled Y.")
  early_plan<-planStatistics(layers,Y,if(is.null(W))1 else ncol(W),memory_mb,route="Matrix")
  if(!early_plan$admitted)stop("Partition preparation exceeds memory_mb.")
  layers<-.gact_layers(layers,rownames(Y))
  if(length(partition)!=nrow(Y)||anyNA(partition)||any(!nzchar(as.character(partition))))stop("Invalid observation partitions.")
  if(is.null(W))W<-matrix(1,nrow(Y),1,dimnames=list(rownames(Y),"(Intercept)"))
  if(!is.matrix(W)||!is.numeric(W)||!identical(rownames(W),rownames(Y))||!.gact_ids(colnames(W)))stop("Invalid nuisance design.")
  if(is.null(mask))mask<-rep(TRUE,nrow(Y))
  if(!is.logical(mask)||length(mask)!=nrow(Y)||anyNA(mask))stop("Invalid mask.")
  mask<-mask&rowSums(!is.finite(Y))==0&rowSums(!is.finite(W))==0
  groups<-split(which(mask),as.character(partition[mask]));if(length(groups)<2)stop("At least two nonempty observed partitions are required.")
  plan<-planStatistics(layers,Y,ncol(W),memory_mb,route="Matrix")
  p<-sum(vapply(layers,ncol,numeric(1)));t<-ncol(Y);q<-ncol(W)
  plan$partition_payload_bytes<-8*length(groups)*(p*p+p*t+t*t+p*q+q*q+q*t)
  plan$estimated_managed_peak_bytes<-plan$estimated_managed_peak_bytes+2*plan$partition_payload_bytes
  if(!is.finite(plan$estimated_managed_peak_bytes)||plan$estimated_managed_peak_bytes>plan$budget_bytes)stop("Partition moments exceed memory_mb; reduce feature blocks.")
  moments<-lapply(groups,function(at){
    raw<-.gact_moments(lapply(layers,function(x)x[at,,drop=FALSE]),Y[at,,drop=FALSE],W[at,,drop=FALSE])
    raw$WW<-crossprod(W[at,,drop=FALSE]);raw$n<-length(at);raw
  })
  metadata<-list(schema="gact-partition-moments-v1",assembly=assembly,provenance=provenance,rows=rownames(Y),mask=mask,
    partition=as.character(partition),layers=.gact_hash(layers),response=.gact_hash(Y),nuisance=.gact_hash(W),covariance="independent")
  structure(list(moments=moments,groups=groups,metadata=metadata,identity=.gact_hash(metadata),plan=plan,
    features=unlist(Map(function(k,x)paste0(k,"::",colnames(x)),names(layers),layers),use.names=FALSE),traits=colnames(Y)),class="gact_partition_statistics")
}

#' Form training-only statistics from retained raw partition moments
#' @param object partitionStatistics output.
#' @param heldout Partition IDs to exclude completely.
#' @param scale Standardize using training residual dimension.
#' @param drop_constant Explicit training-only removal of zero-information features.
#' @return Prepared training statistics; held-out observations never enter transformations.
#' @export
trainingStatistics <- function(object,heldout,scale=TRUE,drop_constant=FALSE) {
  if(!inherits(object,"gact_partition_statistics")||!length(heldout)||anyNA(heldout)||
      anyDuplicated(heldout)||!all(heldout%in%names(object$moments)))stop("Unknown/repeated held-out partition.")
  if(!is.logical(scale)||length(scale)!=1||is.na(scale)||!is.logical(drop_constant)||length(drop_constant)!=1||is.na(drop_constant))stop("Invalid transformation flags.")
  selected<-setdiff(names(object$moments),heldout);if(!length(selected))stop("No training partitions remain.")
  raw<-Reduce(function(a,b)Map(`+`,a,b),object$moments[selected]);q<-ncol(raw$WW);dimension<-raw$n-q
  if(dimension<1)stop("Training residual dimension is nonpositive.")
  factor<-tryCatch(chol(raw$WW),error=function(e)stop("Training nuisance design is rank deficient."))
  # W=U R; X'U = X'W R^-1; U'Y = R'^-1 W'Y.
  raw$H<-t(backsolve(factor,t(raw$H),transpose=TRUE));raw$WY<-forwardsolve(t(factor),raw$WY)
  info<-diag(raw$C)-rowSums(raw$H^2);threshold<-1e-10*pmax(1,abs(diag(raw$C)))
  if(any(info < -threshold))stop("Training moments lost positive-semidefinite structure.")
  keep<-if(drop_constant)info>threshold else rep(TRUE,length(info))
  if(!any(keep))stop("No variable training features.")
  raw$C<-raw$C[keep,keep,drop=FALSE];raw$S<-raw$S[keep,,drop=FALSE];raw$H<-raw$H[keep,,drop=FALSE]
  out<-.gact_project(raw,dimension,scale);features<-object$features[keep]
  dimnames(out$C)<-list(features,features);dimnames(out$S)<-list(features,object$traits);dimnames(out$Q)<-list(object$traits,object$traits)
  metadata<-list(schema="gact-statistics-training-v1",source_identity=object$identity,assembly=object$metadata$assembly,
    provenance=object$metadata$provenance,heldout=heldout,selected=selected,scale=scale,covariance="independent",keep=keep)
  rows<-sort(unlist(object$groups[selected],use.names=FALSE))
  out<-c(out,list(n=raw$n,dimension=dimension,features=features,traits=object$traits,rows=object$metadata$rows[rows],
    metadata=metadata,identity=.gact_hash(metadata),raw=raw,plan=object$plan,
    execution=list(cache_hit=FALSE,backend="raw partition moments; training-only projection/scaling",excluded=heldout)))
  class(out)<-c("gact_statistics","list");out
}

# Workflow preparation only: products use maintained Matrix/base BLAS or gsea.
.gact_hash <- function(x) {
  path<-tempfile("gact-identity-");on.exit(unlink(path))
  con<-file(path,"wb");tryCatch(serialize(x,con,version=2),finally=close(con))
  con<-file(path,"rb");on.exit(close(con),add=TRUE)
  as.character(openssl::sha256(con))
}
.gact_matrix <- function(x,rows=NULL,name="matrix",check_finite=TRUE) {
  if(isS4(x)&&!requireNamespace("Matrix",quietly=TRUE))stop("Install Matrix for sparse annotation inputs.",call.=FALSE)
  if(!(is.matrix(x)||inherits(x,"sparseMatrix"))||length(dim(x))!=2L||!nrow(x)||!ncol(x)||
      !.gact_ids(rownames(x))||!.gact_ids(colnames(x)))stop(name," needs unique labelled nonempty axes.",call.=FALSE)
  if(!is.null(rows)&&!identical(rownames(x),rows))stop(name," ordered rows differ.",call.=FALSE)
  values<-if(inherits(x,"sparseMatrix"))x@x else x
  if(check_finite&&any(!is.finite(values)))stop(name," must be finite after masking.",call.=FALSE)
  x
}
.gact_layers <- function(layers,rows) {
  if(!is.list(layers)||!.gact_ids(names(layers)))stop("Supply a uniquely named list of labelled matrix layers.",call.=FALSE)
  for(k in names(layers))layers[[k]]<-.gact_matrix(layers[[k]],rows,k)
  ids<-unlist(Map(function(k,x)paste0(k,"::",colnames(x)),names(layers),layers),use.names=FALSE)
  if(!.gact_ids(ids))stop("Qualified feature IDs collide.",call.=FALSE)
  layers
}
.gact_cross <- function(x,y=x) {
  if(inherits(x,"Matrix")||inherits(y,"Matrix"))as.matrix(Matrix::crossprod(x,y)) else crossprod(x,y)
}

#' Plan managed sufficient-statistic preparation
#' @param layers Named labelled dense/CSC matrices sharing rows.
#' @param Y Labelled common-sample response matrix.
#' @param nuisance_columns Number of nuisance columns, including an intercept.
#' @param memory_mb Managed-memory budget in MiB, excluding the R/runtime baseline.
#' @param workers Admitted simultaneous independent preparations.
#' @param sampler_chains,sampling_sweeps,traits Sampler planning dimensions.
#' @param route Explicit Matrix/direct or conservative automatic memory selection.
#' @param expected_reuse Declared repeated-analysis count for inspection.
#' @return Inspectable conservative component estimates; not an OS memory limit.
#' @export
planStatistics <- function(layers,Y,nuisance_columns=1,memory_mb=1024,workers=1,
                           sampler_chains=2,sampling_sweeps=1000,traits=ncol(Y),route=c("auto","Matrix","direct","gsea","factor"),expected_reuse=1) {
  route<-match.arg(route)
  memory_mb<-.gact_positive(memory_mb,"memory_mb")
  for(key in c("nuisance_columns","workers","sampler_chains","sampling_sweeps","traits","expected_reuse")) {
    value<-get(key);if(!is.numeric(value)||length(value)!=1||!is.finite(value)||value<1||value!=floor(value))stop(key," must be a positive count.",call.=FALSE)
  }
  if(!is.list(layers)||!length(layers)||!is.matrix(Y))stop("Supply matrix layers and Y.",call.=FALSE)
  if(any(vapply(layers,isS4,logical(1)))&&!requireNamespace("Matrix",quietly=TRUE))stop("Install Matrix for sparse annotation inputs.",call.=FALSE)
  n<-as.double(nrow(Y));p<-sum(vapply(layers,ncol,numeric(1)));t<-as.double(traits);q<-as.double(nuisance_columns)
  input<-sum(vapply(layers,function(x)as.double(utils::object.size(x)),numeric(1)))+as.double(utils::object.size(Y))
  # Raw+projected C/S/Q, block temporaries, scaling copies, R/native validation.
  components<-c(input=input,preparation=8*(7*p*p+7*p*t+7*t*t+4*n*(q+t)+5*p*q+3*q*q),
    sampler=8*(12*p*p+sampler_chains*(12*p*t+6*t*t+sampling_sweeps*(6*t+4))),
    metadata=64*(n+p+t)+1024^2)
  nnz<-sum(vapply(layers,function(x)if(inherits(x,"sparseMatrix"))length(x@x) else length(x),numeric(1)))
  sparse_components<-c(input=input,preparation=64*(nnz+n*(q+t)+p*(q+t)+t*t),
    sampler=64*(nnz+n*q+p*q+n*t+sampler_chains*((n+q+p)*t+t*t+sampling_sweeps*(6*t+4))),metadata=components[["metadata"]])
  dense_total<-workers*sum(components);direct_total<-workers*sum(sparse_components);budget<-memory_mb*1024^2
  selected<-if(route=="auto")if(dense_total<=budget)"Matrix" else if(all(vapply(layers,inherits,logical(1),"sparseMatrix")))"direct" else "Matrix" else route
  if(selected=="direct")components<-sparse_components
  if(selected=="gsea")components[["preparation"]]<-components[["preparation"]]+64*nnz+128*n
  if(selected=="factor")components[["preparation"]]<-components[["preparation"]]+24*p*p+16*p*t
  total<-workers*sum(components)
  structure(list(route=selected,reason=if(selected=="factor")"Explicit exact full-rank factor route; no truncation and no automatic promotion." else if(selected=="gsea")"Explicit eligible gsea direct multivariate raw moments; dense C storage." else if(selected=="Matrix")"Retains maintained Matrix preparation and dense C reuse when admitted." else "Exact sparse design plus implicit nuisance correction avoids an unaffordable dense C; no packed promotion.",
    expected_reuse=expected_reuse,candidate_peak_bytes=c(Matrix=dense_total,direct=direct_total),
    dimensions=c(rows=n,features=p,traits=t,nuisance=q),components_bytes=components,
    estimated_managed_peak_bytes=total,budget_bytes=budget,workers=workers,
    admitted=is.finite(total)&&total<=budget,
    limitations="Payload/workspace admission, not peak RSS; runtime, BLAS internals and unrelated objects are additional."),class="gact_statistics_plan")
}

.gact_project <- function(raw,dimension,scale) {
  # QR-derived nuisance coordinates avoid forming P or squaring W's condition number.
  sym<-function(x)(x+t(x))/2
  C<-sym(raw$C-tcrossprod(raw$H));S<-raw$S-raw$H%*%raw$WY;Q<-sym(raw$Q-crossprod(raw$WY))
  sx<-if(scale)sqrt(diag(C)/dimension) else rep(1,nrow(C))
  sy<-if(scale)sqrt(diag(Q)/dimension) else rep(1,nrow(Q))
  if(any(!is.finite(c(sx,sy)))||any(c(sx,sy)<=0))stop("Constant or numerically degenerate projected feature/response.",call.=FALSE)
  list(C=C/outer(sx,sx),S=S/outer(sx,sy),Q=Q/outer(sy,sy),feature_scales=sx,response_scales=sy)
}
.gact_moments <- function(layers,Y,U) {
  list(C=do.call(rbind,lapply(layers,function(a)do.call(cbind,lapply(layers,function(b).gact_cross(a,b))))),
    S=do.call(rbind,lapply(layers,function(a).gact_cross(a,Y))),Q=crossprod(Y),
    H=do.call(rbind,lapply(layers,function(a).gact_cross(a,U))),WY=crossprod(U,Y))
}
.gact_cached <- function(key,cache_dir,compute) {
  if(is.null(cache_dir))return(compute())
  if(!is.character(cache_dir)||length(cache_dir)!=1L||is.na(cache_dir))stop("Invalid cache_dir.",call.=FALSE)
  dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  cache_dir<-normalizePath(cache_dir,winslash="/",mustWork=TRUE)
  path<-file.path(cache_dir,key)
  load<-function() {
    receipt<-readRDS(file.path(path,"receipt.rds"));payload_file<-file.path(path,"statistics.rds")
    if(!is.null(receipt$file_sha256)&&(!identical(as.double(file.info(payload_file)$size),receipt$file_bytes)||
      !identical(.gact_file_hash(payload_file),receipt$file_sha256)))stop("Cache file integrity mismatch.",call.=FALSE)
    payload<-readRDS(payload_file)
    if(!identical(receipt$schema,"gact-statistics-cache-v1")||!identical(receipt$key,key)||
        !identical(receipt$sha256,.gact_hash(payload))||!identical(payload$identity,key))stop("Cache integrity or identity mismatch.",call.=FALSE)
    payload$execution$cache_hit<-TRUE;payload
  }
  if(dir.exists(path))return(load())
  lock<-paste0(path,".lock")
  if(!dir.create(lock,showWarnings=FALSE))stop("Preparation is locked; inspect its owner receipt before explicit recovery.",call.=FALSE)
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  saveRDS(list(pid=Sys.getpid(),host=Sys.info()[["nodename"]],started=Sys.time(),key=key),file.path(lock,"owner.rds"))
  # Another publisher may have completed just before we obtained the lock.
  if(dir.exists(path))return(load())
  value<-compute();stage<-file.path(lock,"candidate");dir.create(stage)
  saveRDS(value,file.path(stage,"statistics.rds"),compress=FALSE)
  check<-readRDS(file.path(stage,"statistics.rds"));sha<-.gact_hash(check)
  if(!identical(.gact_hash(value),sha))stop("Staged cache verification failed.",call.=FALSE)
  saveRDS(list(schema="gact-statistics-cache-v1",key=key,sha256=sha,object_bytes=as.double(utils::object.size(value)),
    file_bytes=as.double(file.info(file.path(stage,"statistics.rds"))$size),file_sha256=.gact_file_hash(file.path(stage,"statistics.rds"))),file.path(stage,"receipt.rds"))
  if(!file.rename(stage,path))stop("Atomic cache publication failed; existing results were preserved.",call.=FALSE)
  value
}

#' Prepare reusable exact common-sample statistics
#' @param layers Named labelled dense or Matrix CSC annotation layers.
#' @param Y Numeric observation-by-trait matrix with unique row/column IDs.
#' @param assembly,provenance Nonempty input identity declarations.
#' @param W Nuisance design; NULL supplies an intercept. No gene covariance is inferred.
#' @param mask Explicit common observation mask; non-finite Y/W rows are excluded.
#' @param cache_dir Optional content-addressed, atomic, read-verified cache.
#' @param memory_mb Managed-resource admission budget in MiB.
#' @param scale Standardize projected sums of squares by n-rank(W).
#' @param route Explicit Matrix/direct or conservative automatic memory selection.
#' @return Serializable C/S/Q, raw moments, transformations, mask, identities and execution receipt.
#' @details Independent observations only. Correlated-gene GLS remains in gsea.
#' No P or centered dense design is formed. Cross-layer blocks are retained.
#' Cache locking never steals a lock; interrupted locks require explicit inspection/recovery.
#' @export
prepareStatistics <- function(layers,Y,assembly,provenance,W=NULL,mask=NULL,
                              cache_dir=NULL,memory_mb=1024,scale=TRUE,route=c("auto","Matrix","direct","gsea","factor")) {
  route<-match.arg(route)
  started<-proc.time()[["elapsed"]]
  if(!is.matrix(Y)||!is.numeric(Y)||!.gact_ids(rownames(Y))||!.gact_ids(colnames(Y)))stop("Y needs unique labelled numeric axes.",call.=FALSE)
  plan<-planStatistics(layers,Y,if(is.null(W))1 else ncol(W),memory_mb,route=route)
  if(!plan$admitted)stop("Preparation exceeds memory_mb; inspect planStatistics and select bounded feature/trait blocks.",call.=FALSE)
  rows<-rownames(Y);layers<-.gact_layers(layers,rows)
  for(value in list(assembly,provenance))if(!is.character(value)||length(value)!=1||is.na(value)||!nzchar(value))stop("Declare assembly and provenance.",call.=FALSE)
  if(!is.logical(scale)||length(scale)!=1||is.na(scale))stop("scale must be logical.",call.=FALSE)
  if(is.null(W))W<-matrix(1,nrow(Y),1,dimnames=list(rows,"(Intercept)"))
  if(!is.matrix(W)||!is.numeric(W)||!identical(rownames(W),rows)||!.gact_ids(colnames(W)))stop("Invalid ordered nuisance design.",call.=FALSE)
  if(is.null(mask))mask<-rep(TRUE,nrow(Y))
  if(!is.logical(mask)||length(mask)!=nrow(Y)||anyNA(mask))stop("Invalid common observation mask.",call.=FALSE)
  mask<-mask&rowSums(!is.finite(Y))==0&rowSums(!is.finite(W))==0
  if(!plan$admitted)stop("Preparation exceeds memory_mb; inspect planStatistics and select bounded feature/trait blocks.",call.=FALSE)
  metadata<-list(schema="gact-statistics-v1",assembly=assembly,provenance=provenance,covariance="independent",
    rows=rows,mask=mask,layers=.gact_hash(layers),response=.gact_hash(Y),nuisance=.gact_hash(W),scale=scale,
    feature_layers=rep(names(layers),vapply(layers,ncol,integer(1))),representation=plan$route)
  key<-.gact_hash(metadata)
  .gact_cached(key,cache_dir,function() {
    y<-Y[mask,,drop=FALSE];w<-W[mask,,drop=FALSE];xs<-lapply(layers,function(x)x[mask,,drop=FALSE]);n<-nrow(y)
    qrW<-qr(w);if(qrW$rank!=ncol(w)||n<=ncol(w))stop("Nuisance design needs full rank and positive residual dimension.",call.=FALSE)
    if(plan$route=="direct") {
      if(!requireNamespace("gbayes",quietly=TRUE)||!"sparse_cross_products"%in%getNamespaceExports("gbayes"))stop("Install gbayes with exact sparse-design support.")
      design<-do.call(cbind,lapply(xs,function(x)Matrix::Matrix(x,sparse=TRUE)))
      features<-unlist(Map(function(k,x)paste0(k,"::",colnames(x)),names(layers),layers),use.names=FALSE);colnames(design)<-features
      descriptor<-gbayes::sparse_cross_products(design,y,W=w,scale=scale,maximum_bytes=plan$budget_bytes)
      out<-list(C=descriptor,S=descriptor$score,Q=descriptor$scatter,feature_scales=descriptor$feature_scales,response_scales=descriptor$response_scales,
        n=n,dimension=n-ncol(w),features=features,traits=colnames(y),rows=rows[mask],metadata=metadata,identity=key,raw=NULL,plan=plan,
        execution=list(cache_hit=FALSE,backend="gbayes::ProjectedSparseCrossProducts",preparation_seconds=proc.time()[["elapsed"]]-started,
          dense_gram_materialized=FALSE,threads="native chains; no R callback"))
      class(out)<-c("gact_statistics","list");return(out)
    }
    if(plan$route=="factor"&&sum(vapply(xs,ncol,integer(1)))>n-ncol(w))stop("The exact factor route requires full column rank within residual dimension.",call.=FALSE)
    U<-qr.Q(qrW)
    raw<-if(plan$route=="gsea").gact_gsea_moments(xs,y,w,U,plan$budget_bytes) else .gact_moments(xs,y,U)
    out<-.gact_project(raw,n-ncol(w),scale)
    features<-unlist(Map(function(k,x)paste0(k,"::",colnames(x)),names(layers),layers),use.names=FALSE)
    dimnames(out$C)<-list(features,features);dimnames(out$S)<-list(features,colnames(y));dimnames(out$Q)<-list(colnames(y),colnames(y))
    if(plan$route=="factor") {
      if(length(features)>n-ncol(w))stop("The gact Cholesky factor route requires full column rank within residual dimension; use Matrix/direct for singular designs.")
      factor<-tryCatch(suppressWarnings(chol(out$C,pivot=TRUE,tol=1e-12*max(diag(out$C)))),error=function(e)stop("The gact exact Cholesky factor route needs positive-definite C; use Matrix/direct or supply an exact thin factor through gbayes.",call.=FALSE))
      if(attr(factor,"rank")!=length(features))stop("The gact exact factor route needs numerically positive-definite C; no directions are truncated.",call.=FALSE)
      pivot<-attr(factor,"pivot")
      coordinates<-forwardsolve(t(factor),out$S[pivot,,drop=FALSE]);colnames(coordinates)<-colnames(y)
      factor<-factor[,order(pivot),drop=FALSE]
      rownames(factor)<-paste0("coordinate",seq_len(nrow(factor)))
      rownames(coordinates)<-rownames(factor)
      out$C<-gbayes::factor_cross_products(factor,coordinates,n=n,likelihood_dimension=n-ncol(w),scatter=out$Q,maximum_bytes=plan$budget_bytes)
    }
    out<-c(out,list(n=n,dimension=n-ncol(w),features=features,traits=colnames(y),rows=rows[mask],
      metadata=metadata,identity=key,raw=raw,plan=plan,
      execution=list(cache_hit=FALSE,backend=if(plan$route=="factor")"base Cholesky + gbayes::FactorizedCrossProducts; exact full rank" else if(plan$route=="gsea")"gsea::set_cross_products; raw multivariate moments" else "Matrix CSC/base BLAS",preparation_seconds=proc.time()[["elapsed"]]-started,
        cross_product_blocks=length(layers)^2,threads="caller BLAS policy; no outer parallelism")))
    class(out)<-c("gact_statistics","list");out
  })
}

#' Subset prepared features and traits without recomputation
#' @param object Prepared statistics.
#' @param features,traits Ordered unique IDs to retain.
#' @return Prepared statistics with original mask and transformation scale.
#' @export
subsetStatistics <- function(object,features=object$features,traits=object$traits) {
  if(!inherits(object,"gact_statistics")||!.gact_ids(features)||!.gact_ids(traits)||
      !all(features%in%object$features)||!all(traits%in%object$traits))stop("Unknown/repeated prepared IDs.",call.=FALSE)
  i<-match(features,object$features);j<-match(traits,object$traits);out<-object
  if(inherits(object$C,"gbayes_factor_crossproducts"))return(.gact_subset_factor(object,features,traits,i,j))
  if(inherits(object$C,"gbayes_sparse_crossproducts")) {
    descriptor<-object$C;descriptor$design<-descriptor$design[,i,drop=FALSE];descriptor$features<-features;descriptor$traits<-traits
    descriptor$basis<-descriptor$basis;descriptor$response<-descriptor$response[,j,drop=FALSE];descriptor$scales<-descriptor$scales[i];descriptor$diagonal<-descriptor$diagonal[i]
    descriptor$score<-descriptor$score[i,j,drop=FALSE];descriptor$scatter<-descriptor$scatter[j,j,drop=FALSE]
    descriptor$feature_scales<-descriptor$feature_scales[i];descriptor$response_scales<-descriptor$response_scales[j]
    out$C<-descriptor;out$S<-descriptor$score;out$Q<-descriptor$scatter;out$features<-features;out$traits<-traits
    out$feature_scales<-descriptor$feature_scales;out$response_scales<-descriptor$response_scales
    out$metadata$source_identity<-object$identity;out$metadata$subset<-list(features=features,traits=traits)
    out$identity<-.gact_hash(out$metadata);out$execution<-list(cache_hit=FALSE,backend="verified sparse subset; no Gram");return(out)
  }
  out$C<-out$C[i,i,drop=FALSE];out$S<-out$S[i,j,drop=FALSE];out$Q<-out$Q[j,j,drop=FALSE]
  out$raw$C<-out$raw$C[i,i,drop=FALSE];out$raw$S<-out$raw$S[i,j,drop=FALSE];out$raw$Q<-out$raw$Q[j,j,drop=FALSE]
  out$raw$H<-out$raw$H[i,,drop=FALSE];out$raw$WY<-out$raw$WY[,j,drop=FALSE]
  out$features<-features;out$traits<-traits;out$feature_scales<-out$feature_scales[i];out$response_scales<-out$response_scales[j]
  out$metadata$source_identity<-object$identity;out$metadata$subset<-list(features=features,traits=traits)
  out$identity<-.gact_hash(out$metadata);out$execution<-list(cache_hit=FALSE,backend="verified subset; no products");out
}

#' Inspect interrupted preparation locks
#' @param cache_dir Statistics cache root.
#' @return Lock owner receipts. No locks or partial data are removed automatically.
#' @export
inspectStatisticsCache <- function(cache_dir) {
  locks<-list.dirs(cache_dir,recursive=FALSE,full.names=TRUE);locks<-locks[grepl("[.]lock$",locks)]
  stats::setNames(lapply(locks,function(path)tryCatch(readRDS(file.path(path,"owner.rds")),error=function(e)list(error=conditionMessage(e)))),basename(locks))
}

#' Recover an explicitly confirmed inactive preparation
#' @param key Content identity whose lock was inspected.
#' @param owner Expected complete owner receipt from inspectStatisticsCache.
#' @param confirm_inactive Explicit caller assertion that the recorded job/process has stopped.
#' @rdname inspectStatisticsCache
#' @export
recoverStatisticsCache <- function(cache_dir,key,owner,confirm_inactive=FALSE) {
  if(!is.character(key)||length(key)!=1||!grepl("^[0-9a-f]{64}$",key)||!isTRUE(confirm_inactive))
    stop("Recovery needs a valid key and explicit confirmation that the owner is inactive.",call.=FALSE)
  lock<-file.path(cache_dir,paste0(key,".lock"));current<-readRDS(file.path(lock,"owner.rds"))
  if(!identical(current,owner))stop("Lock owner changed; inspect it again.",call.=FALSE)
  destination<-tempfile(paste0(key,".interrupted-"),tmpdir=cache_dir)
  if(!file.rename(lock,destination))stop("Could not preserve interrupted preparation.",call.=FALSE)
  invisible(destination)
}

#' Extend statistics with complete traits without recomputing C
#' @param object Existing full preparation, not a feature/trait subset.
#' @param layers,oldY Original inputs, checked against their receipts.
#' @param newY New labelled response columns on the same row axis and common mask.
#' @param assembly,provenance,W,cache_dir,memory_mb As in prepareStatistics.
#' @return Updated statistics preserving the original C and feature scales.
#' @export
appendStatisticsTraits <- function(object,layers,oldY,newY,assembly,provenance,W=NULL,
                                   cache_dir=NULL,memory_mb=1024) {
  if(inherits(object$C,"gbayes_factor_crossproducts"))stop("Append using Matrix/direct statistics, then prepare the exact factor route explicitly.",call.=FALSE)
  if(!inherits(object,"gact_statistics")||!is.null(object$metadata$source_identity)||
      !identical(.gact_hash(layers),object$metadata$layers)||!identical(.gact_hash(oldY),object$metadata$response)||
      !identical(assembly,object$metadata$assembly)||!identical(provenance,object$metadata$provenance))stop("Incremental input identities differ.",call.=FALSE)
  rows<-rownames(oldY);newY<-.gact_matrix(newY,rows,"newY",check_finite=FALSE)
  if(any(colnames(newY)%in%object$traits))stop("New trait IDs overlap.",call.=FALSE)
  if(is.null(W))W<-matrix(1,nrow(oldY),1,dimnames=list(rows,"(Intercept)"))
  if(!identical(.gact_hash(W),object$metadata$nuisance))stop("Incremental nuisance differs.",call.=FALSE)
  mask<-object$metadata$mask
  if(any(!is.finite(newY[mask,,drop=FALSE])))stop("New traits change the complete mask; prepare again.",call.=FALSE)
  route<-if(inherits(object$C,"gbayes_sparse_crossproducts"))"direct" else "Matrix"
  plan<-planStatistics(layers,oldY,ncol(W),memory_mb,traits=ncol(oldY)+ncol(newY),route=route)
  plan$estimated_managed_peak_bytes<-plan$estimated_managed_peak_bytes+as.double(utils::object.size(newY))+8*length(oldY)+8*length(newY)
  plan$estimated_managed_peak_bytes<-plan$estimated_managed_peak_bytes+as.double(utils::object.size(object))
  if(plan$estimated_managed_peak_bytes>plan$budget_bytes)stop("Incremental preparation exceeds memory_mb.",call.=FALSE)
  allY<-cbind(oldY,newY)
  metadata<-object$metadata;metadata$response<-.gact_hash(allY);key<-.gact_hash(metadata)
  .gact_cached(key,cache_dir,function() {
    if(route=="direct")return(.gact_direct_traits(object,newY,metadata,plan))
    U<-qr.Q(qr(W[mask,,drop=FALSE]));y<-newY[mask,,drop=FALSE];xs<-lapply(layers,function(x)x[mask,,drop=FALSE])
    newS<-do.call(rbind,lapply(xs,function(x).gact_cross(x,y)));crossQ<-crossprod(oldY[mask,,drop=FALSE],y)
    raw<-object$raw;raw$S<-cbind(raw$S,newS);raw$WY<-cbind(raw$WY,crossprod(U,y))
    raw$Q<-rbind(cbind(raw$Q,crossQ),cbind(t(crossQ),crossprod(y)))
    out<-object;projected<-.gact_project(raw,object$dimension,metadata$scale)
    # C and its exact original arithmetic are deliberately retained.
    out$S<-projected$S;out$Q<-projected$Q;out$response_scales<-projected$response_scales
    out$traits<-colnames(allY);out$raw<-raw;out$metadata<-metadata;out$identity<-key;out$plan<-plan
    dimnames(out$S)<-list(out$features,out$traits);dimnames(out$Q)<-list(out$traits,out$traits)
    out$execution<-list(cache_hit=FALSE,backend="Matrix CSC/base BLAS",reused_C=TRUE,new_traits=ncol(y));out
  })
}

#' Extend statistics with annotation layers and cross-layer blocks
#' @param old_layers Original layers checked against their receipt.
#' @param new_layers Additional uniquely named layers, sharing the same rows.
#' @param Y Original response matrix.
#' @rdname appendStatisticsTraits
#' @export
appendStatisticsLayers <- function(object,old_layers,new_layers,Y,assembly,provenance,W=NULL,
                                   cache_dir=NULL,memory_mb=1024) {
  if(inherits(object$C,"gbayes_factor_crossproducts"))stop("Append using Matrix/direct statistics, then prepare the exact factor route explicitly.",call.=FALSE)
  if(!inherits(object,"gact_statistics")||!is.null(object$metadata$source_identity)||
      !identical(.gact_hash(old_layers),object$metadata$layers)||!identical(.gact_hash(Y),object$metadata$response)||
      !identical(assembly,object$metadata$assembly)||!identical(provenance,object$metadata$provenance))stop("Incremental input identities differ.",call.=FALSE)
  new_layers<-.gact_layers(new_layers,rownames(Y));if(any(names(new_layers)%in%names(old_layers)))stop("Layer IDs overlap.",call.=FALSE)
  if(is.null(W))W<-matrix(1,nrow(Y),1,dimnames=list(rownames(Y),"(Intercept)"))
  if(!identical(.gact_hash(W),object$metadata$nuisance))stop("Incremental nuisance differs.",call.=FALSE)
  route<-if(inherits(object$C,"gbayes_sparse_crossproducts"))"direct" else "Matrix"
  all_layers<-c(old_layers,new_layers);plan<-planStatistics(all_layers,Y,ncol(W),memory_mb,route=route)
  plan$estimated_managed_peak_bytes<-plan$estimated_managed_peak_bytes+as.double(utils::object.size(object))
  if(plan$estimated_managed_peak_bytes>plan$budget_bytes)stop("Incremental preparation exceeds memory_mb.",call.=FALSE)
  metadata<-object$metadata;metadata$layers<-.gact_hash(all_layers)
  metadata$feature_layers<-rep(names(all_layers),vapply(all_layers,ncol,integer(1)));key<-.gact_hash(metadata)
  .gact_cached(key,cache_dir,function() {
    if(route=="direct")return(.gact_direct_layers(object,new_layers,metadata,plan))
    mask<-metadata$mask;old<-lapply(old_layers,function(x)x[mask,,drop=FALSE]);new<-lapply(new_layers,function(x)x[mask,,drop=FALSE])
    U<-qr.Q(qr(W[mask,,drop=FALSE]));next_raw<-.gact_moments(new,Y[mask,,drop=FALSE],U)
    cross<-do.call(rbind,lapply(old,function(a)do.call(cbind,lapply(new,function(b).gact_cross(a,b)))))
    raw<-object$raw;raw$C<-rbind(cbind(raw$C,cross),cbind(t(cross),next_raw$C))
    raw$S<-rbind(raw$S,next_raw$S);raw$H<-rbind(raw$H,next_raw$H)
    out<-object;projected<-.gact_project(raw,object$dimension,metadata$scale)
    out[names(projected)]<-projected;out$raw<-raw;out$metadata<-metadata;out$identity<-key;out$plan<-plan
    out$features<-unlist(Map(function(k,x)paste0(k,"::",colnames(x)),names(all_layers),all_layers),use.names=FALSE)
    dimnames(out$C)<-list(out$features,out$features);dimnames(out$S)<-list(out$features,out$traits)
    out$execution<-list(cache_hit=FALSE,backend="Matrix CSC/base BLAS",reused_old_C=TRUE,new_layers=names(new_layers));out
  })
}

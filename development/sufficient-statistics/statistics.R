# Experimental adapter: reuse M1-M6 compressed operators, not a new matrix format.
# P = I - W(W'W)^-1 W' here; non-independent GLS stays in gsea.
stat_hash <- function(x) digest::digest(x,algo='sha256',serialize=TRUE,serializeVersion=2)
stat_ids <- function(x) is.character(x)&&length(x)>0L&&!anyNA(x)&&all(nzchar(x))&&!anyDuplicated(x)
stat_prepare <- function(layers,Y,assembly,provenance,W=NULL) {
  stopifnot(is.list(layers),stat_ids(names(layers)),is.matrix(Y),is.double(Y),
    all(is.finite(Y)),stat_ids(rownames(Y)),stat_ids(colnames(Y)),
    is.character(assembly),length(assembly)==1L,nzchar(assembly),
    is.character(provenance),length(provenance)==1L,nzchar(provenance))
  n<-nrow(Y);rows<-rownames(Y)
  if(is.null(W))W<-matrix(1,n,1,dimnames=list(rows,'(Intercept)'))
  stopifnot(is.matrix(W),is.double(W),identical(rownames(W),rows),all(is.finite(W)),stat_ids(colnames(W)))
  qrW<-qr(W);if(qrW$rank!=ncol(W)||n<=ncol(W))stop('Nuisance design must have full rank and positive residual dimension')
  features<-unlist(Map(function(s,k)paste0(k,'::',names(s)),layers,names(layers)),use.names=FALSE)
  if(!stat_ids(features))stop('Duplicate or invalid feature IDs')
  ops<-Map(function(s,k){names(s)<-paste0(k,'::',names(s));annotation_operator(s,rows,
    assembly=assembly,provenance=provenance)},layers,names(layers))
  # Keep complete off-diagonal cross-layer blocks, including overlapping features.
  C<-do.call(rbind,lapply(ops,function(a)do.call(cbind,lapply(ops,function(b)op_cross(a,b)))))
  S<-do.call(rbind,lapply(ops,op_product,value=Y))
  H<-do.call(rbind,lapply(ops,op_product,value=W))
  WW<-crossprod(W);WY<-crossprod(W,Y);rawQ<-crossprod(Y)
  projectedC<-C-H%*%solve(WW,t(H));projectedS<-S-H%*%solve(WW,WY)
  projectedQ<-rawQ-crossprod(WY,solve(WW,WY));dimension<-n-ncol(W)
  # Floating-point low-rank subtraction may differ across symmetric entries.
  # Check its size before restoring exact symmetry for strict owner validation.
  symmetric<-function(a){if(max(abs(a-t(a)))>1e-10*max(1,max(abs(a))))stop('Projection lost symmetry');(a+t(a))/2}
  projectedC<-symmetric(projectedC);projectedQ<-symmetric(projectedQ)
  feature_scales<-sqrt(diag(projectedC)/dimension);response_scales<-sqrt(diag(projectedQ)/dimension)
  if(any(!is.finite(c(feature_scales,response_scales)))||any(c(feature_scales,response_scales)<=0))stop('Constant projected feature/response')
  prepared<-list(C=projectedC/outer(feature_scales,feature_scales),
    S=projectedS/outer(feature_scales,response_scales),Q=projectedQ/outer(response_scales,response_scales),
    n=n,dimension=dimension,rows=rows,features=features,traits=colnames(Y),
    feature_scales=feature_scales,response_scales=response_scales,
    metadata=list(assembly=assembly,provenance=provenance,covariance='independent',
      row_hash=stat_hash(rows),layer_hash=stat_hash(layers),response_hash=stat_hash(Y),nuisance_hash=stat_hash(W),
      layers=rep(names(layers),lengths(layers)),normalization='residual sum squares / (n-rank W)',common_complete_mask=TRUE),
    raw=list(C=C,S=S,Q=rawQ,H=H,WW=WW,WY=WY))
  dimnames(prepared$C)<-list(features,features);dimnames(prepared$S)<-list(features,colnames(Y))
  dimnames(prepared$Q)<-list(colnames(Y),colnames(Y))
  prepared$identity<-stat_hash(prepared$metadata);prepared
}
stat_save <- function(x,path) {
  if(file.exists(path))stop('Refusing to overwrite retained cache')
  envelope<-list(schema='experimental-sufficient-statistics-v1',payload=x,sha256=stat_hash(x))
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(pattern='statistics-',tmpdir=dirname(path));on.exit(unlink(tmp))
  saveRDS(envelope,tmp);if(!file.rename(tmp,path))stop('Cache rename failed')
  invisible(envelope$sha256)
}
stat_load <- function(path,expected_identity) {
  e<-readRDS(path)
  if(!identical(e$schema,'experimental-sufficient-statistics-v1')||
    !identical(e$sha256,stat_hash(e$payload))||!identical(e$payload$identity,expected_identity))
    stop('Cache content or expected identity mismatch')
  e$payload
}
stat_subset <- function(x,features=x$features,traits=x$traits) {
  if(!stat_ids(features)||!stat_ids(traits)||!all(features%in%x$features)||!all(traits%in%x$traits))stop('Unknown or repeated subset IDs')
  i<-match(features,x$features);j<-match(traits,x$traits)
  list(C=x$C[i,i,drop=FALSE],S=x$S[i,j,drop=FALSE],Q=x$Q[j,j,drop=FALSE],
    n=x$n,dimension=x$dimension,features=features,traits=traits,source_identity=x$identity,
    feature_scales=x$feature_scales[i],response_scales=x$response_scales[j])
}
# Addition returns just the newly required blocks. Old C/S remain reusable.
# Original Y is needed for old/new response scatter; its receipt is checked.
stat_append_traits <- function(x,layers,oldY,newY,assembly,provenance,W=NULL) {
  if(!identical(stat_hash(oldY),x$metadata$response_hash)||!identical(rownames(newY),x$rows)||
    any(colnames(newY)%in%x$traits)||!identical(stat_hash(layers),x$metadata$layer_hash))stop('Incremental trait identities differ')
  # A fresh transformed design is needed only for X'newY. XX is not recomputed.
  if(is.null(W))W<-matrix(1,x$n,1,dimnames=list(x$rows,'(Intercept)'))
  if(!identical(stat_hash(W),x$metadata$nuisance_hash)||assembly!=x$metadata$assembly||
    provenance!=x$metadata$provenance||any(!is.finite(newY))||!stat_ids(colnames(newY)))stop('Incremental preprocessing/mask differs')
  ops<-Map(function(s,k){names(s)<-paste0(k,'::',names(s));annotation_operator(s,x$rows,
    assembly=assembly,provenance=provenance)},layers,names(layers))
  rawS<-do.call(rbind,lapply(ops,op_product,value=newY));WY<-crossprod(W,newY)
  projectedS<-rawS-x$raw$H%*%solve(x$raw$WW,WY)
  qnew<-crossprod(newY)-crossprod(WY,solve(x$raw$WW,WY))
  qcross<-crossprod(oldY,newY)-crossprod(x$raw$WY,solve(x$raw$WW,WY))
  scale<-sqrt(diag(qnew)/x$dimension)
  if(any(!is.finite(scale))||any(scale<=0))stop('Constant new response')
  result<-x;result$S<-cbind(x$S,projectedS/outer(x$feature_scales,scale))
  cross<-qcross/outer(x$response_scales,scale)
  result$Q<-rbind(cbind(x$Q,cross),cbind(t(cross),qnew/outer(scale,scale)))
  result$traits<-c(x$traits,colnames(newY));result$response_scales<-c(x$response_scales,scale)
  dimnames(result$Q)<-list(result$traits,result$traits)
  result$raw$S<-cbind(x$raw$S,rawS);result$raw$Q<-crossprod(cbind(oldY,newY));result$raw$WY<-cbind(x$raw$WY,WY)
  result$metadata$response_hash<-stat_hash(cbind(oldY,newY));result$identity<-stat_hash(result$metadata);result
}
# Chromosome moments are raw/unscaled. Sum/downdate before *training-only*
# centering, scaling and screening; never subtract globally scaled statistics.
stat_chr_moments <- function(X,Y,chromosome) {
  stopifnot(nrow(X)==nrow(Y),length(chromosome)==nrow(X),!anyNA(chromosome))
  lapply(split(seq_len(nrow(X)),chromosome),function(i){
    x<-X[i,,drop=FALSE];y<-Y[i,,drop=FALSE]
    list(n=length(i),C=as.matrix(crossprod(x)),S=as.matrix(crossprod(x,y)),Q=crossprod(y),sx=colSums(x),sy=colSums(y))})
}
stat_training <- function(moments,heldout) {
  if(!heldout%in%names(moments))stop('Unknown held-out chromosome')
  train<-moments[names(moments)!=heldout]
  a<-Reduce(function(x,y)Map(`+`,x,y),train);n<-a$n
  C<-a$C-tcrossprod(a$sx)/n;S<-a$S-a$sx%o%a$sy/n;Q<-a$Q-tcrossprod(a$sy)/n
  keep<-diag(C)>1e-10
  scales<-sqrt(diag(C)[keep]/(n-1));ys<-sqrt(diag(Q)/(n-1))
  list(C=C[keep,keep,drop=FALSE]/outer(scales,scales),S=S[keep,,drop=FALSE]/outer(scales,ys),
    Q=Q/outer(ys,ys),n=n,dimension=n-1,keep=keep,centers=a$sx[keep]/n,scales=scales,
    response_centers=a$sy/n,response_scales=ys)
}
stat_append_layers <- function(x,old_layers,new_layers,Y,assembly,provenance,W=NULL) {
  if(!identical(stat_hash(old_layers),x$metadata$layer_hash)||!identical(stat_hash(Y),x$metadata$response_hash)||
    any(names(new_layers)%in%names(old_layers))||assembly!=x$metadata$assembly||provenance!=x$metadata$provenance)
    stop('Incremental layer identities differ')
  if(is.null(W))W<-matrix(1,x$n,1,dimnames=list(x$rows,'(Intercept)'))
  if(!identical(stat_hash(W),x$metadata$nuisance_hash))stop('Incremental nuisance differs')
  next_layer<-stat_prepare(new_layers,Y,assembly,provenance,W)
  make<-function(layers)Map(function(s,k){names(s)<-paste0(k,'::',names(s));annotation_operator(s,x$rows,
    assembly=assembly,provenance=provenance)},layers,names(layers))
  old<-make(old_layers);new<-make(new_layers)
  cross<-do.call(rbind,lapply(old,function(a)do.call(cbind,lapply(new,function(b)op_cross(a,b)))))
  adjusted<-(cross-x$raw$H%*%solve(x$raw$WW,t(next_layer$raw$H)))/outer(x$feature_scales,next_layer$feature_scales)
  result<-x;result$C<-rbind(cbind(x$C,adjusted),cbind(t(adjusted),next_layer$C));result$S<-rbind(x$S,next_layer$S)
  result$features<-c(x$features,next_layer$features);result$feature_scales<-c(x$feature_scales,next_layer$feature_scales)
  result$raw$C<-rbind(cbind(x$raw$C,cross),cbind(t(cross),next_layer$raw$C));result$raw$S<-rbind(x$raw$S,next_layer$raw$S)
  result$raw$H<-rbind(x$raw$H,next_layer$raw$H)
  result$metadata$layer_hash<-stat_hash(c(old_layers,new_layers));result$metadata$layers<-c(x$metadata$layers,next_layer$metadata$layers)
  result$identity<-stat_hash(result$metadata);result
}

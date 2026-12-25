# Exact updates to the serializable sparse owner descriptor; no dense Gram.
.gact_direct_traits <- function(object,newY,metadata,plan) {
  descriptor<-object$C;U<-descriptor$basis;y<-newY[object$metadata$mask,,drop=FALSE]
  projected<-y-U%*%crossprod(U,y)
  scales<-if(metadata$scale)sqrt(colSums(projected^2)/object$dimension) else rep(1,ncol(y))
  if(any(!is.finite(scales))||any(scales<=0))stop("Constant new response.")
  response<-sweep(projected,2,scales,"/")
  score<-as.matrix(Matrix::crossprod(descriptor$design,response))/descriptor$scales
  cross<-crossprod(descriptor$response,response)
  descriptor$scatter<-rbind(cbind(descriptor$scatter,cross),cbind(t(cross),crossprod(response)))
  descriptor$response<-cbind(descriptor$response,response);descriptor$score<-cbind(descriptor$score,score)
  descriptor$traits<-colnames(descriptor$response);descriptor$response_scales<-c(descriptor$response_scales,scales)
  out<-object;out$C<-descriptor;out$S<-descriptor$score;out$Q<-descriptor$scatter;out$traits<-descriptor$traits
  out$response_scales<-descriptor$response_scales;out$metadata<-metadata;out$identity<-.gact_hash(metadata);out$plan<-plan
  out$execution<-list(cache_hit=FALSE,backend="exact sparse trait addition",reused_C=TRUE,reused_nuisance_basis=TRUE,new_traits=ncol(y));out
}
.gact_direct_layers <- function(object,new_layers,metadata,plan) {
  descriptor<-object$C;mask<-object$metadata$mask;xs<-lapply(new_layers,function(x)Matrix::Matrix(x[mask,,drop=FALSE],sparse=TRUE))
  design<-do.call(cbind,xs);features<-unlist(Map(function(k,x)paste0(k,"::",colnames(x)),names(new_layers),new_layers),use.names=FALSE);colnames(design)<-features
  H<-as.matrix(Matrix::crossprod(design,descriptor$basis));diagonal<-as.double(Matrix::colSums(design^2))-rowSums(H^2)
  scales<-if(metadata$scale)sqrt(diagonal/object$dimension) else rep(1,length(diagonal))
  if(any(!is.finite(scales))||any(scales<=0)||any(diagonal<=0))stop("Constant new projected feature.")
  score<-as.matrix(Matrix::crossprod(design,descriptor$response))/scales
  descriptor$design<-cbind(descriptor$design,design);descriptor$features<-c(descriptor$features,features)
  descriptor$score<-rbind(descriptor$score,score);descriptor$scales<-c(descriptor$scales,scales)
  descriptor$feature_scales<-c(descriptor$feature_scales,scales);descriptor$diagonal<-c(descriptor$diagonal,diagonal/scales^2)
  out<-object;out$C<-descriptor;out$S<-descriptor$score;out$features<-descriptor$features;out$feature_scales<-descriptor$feature_scales
  out$metadata<-metadata;out$identity<-.gact_hash(metadata);out$plan<-plan
  out$execution<-list(cache_hit=FALSE,backend="exact sparse layer addition",reused_old_C=TRUE,reused_nuisance_basis=TRUE,new_layers=names(new_layers));out
}

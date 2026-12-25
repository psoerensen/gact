.gact_subset_factor <- function(object,features,traits,i,j) {
  F<-object$C$factor[,i,drop=FALSE];z<-object$C$response[,j,drop=FALSE]
  original_score<-object$S[i,j,drop=FALSE]
  if(nrow(F)>ncol(F)) {
    q<-qr(F,tol=1e-12);rank<-q$rank
    R<-qr.R(q)[seq_len(rank),order(q$pivot),drop=FALSE]
    z<-crossprod(qr.Q(q)[,seq_len(rank),drop=FALSE],z);F<-R
  }
  rownames(F)<-rownames(z)<-paste0("coordinate",seq_len(nrow(F)))
  descriptor<-gbayes::factor_cross_products(F,z,n=object$n,likelihood_dimension=object$dimension,
    scatter=object$Q[j,j,drop=FALSE],maximum_bytes=object$plan$budget_bytes)
  error<-max(abs(descriptor$score-original_score))
  if(error>1e-10*max(1,max(abs(original_score))))stop("Cannot certify an exact factor subset; prepare it from the original observations.")
  out<-object;out$C<-descriptor;out$S<-original_score;out$Q<-descriptor$scatter;out$features<-features;out$traits<-traits
  out$feature_scales<-out$feature_scales[i];out$response_scales<-out$response_scales[j];out$raw<-NULL
  out$metadata$source_identity<-object$identity;out$metadata$subset<-list(features=features,traits=traits)
  out$identity<-.gact_hash(out$metadata);out$execution<-list(cache_hit=FALSE,backend="exact factor subset via base QR; no truncation");out
}

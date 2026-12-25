.gact_gsea_moments <- function(layers,Y,W,U,maximum_bytes) {
  if(ncol(W)!=1L||any(W[,1]!=W[1,1])||W[1,1]==0)stop("The direct gsea route requires an intercept-only nuisance space; general nuisance/GLS needs its maintained pathway contract.")
  if(!requireNamespace("gsea",quietly=TRUE)||!"set_cross_products"%in%getNamespaceExports("gsea"))stop("Install gsea with direct multivariate set preparation.")
  xs<-lapply(layers,function(x)Matrix::Matrix(x,sparse=TRUE))
  sets<-list();rows<-rownames(Y)
  for(k in names(xs)) {
    x<-methods::as(xs[[k]],"CsparseMatrix")
    if(!inherits(x,"dsparseMatrix"))x<-methods::as(x,"dMatrix")
    if(any(x@x!=1))stop("The direct gsea route requires binary zero/one memberships.")
    for(j in seq_len(ncol(x))) {
      at<-if(x@p[j]==x@p[j+1])integer() else seq.int(x@p[j]+1L,x@p[j+1L])
      sets[[paste0(k,"::",colnames(x)[j])]]<-rows[x@i[at]+1L]
    }
  }
  result<-gsea::set_cross_products(sets,Y,universe=rows,center=FALSE,scale_features=FALSE,scale_response=FALSE,
    maximum_matrix_bytes=maximum_bytes)
  # Raw gsea moments, then the same checked gact nuisance/scaling contract.
  root<-sqrt(nrow(Y))
  list(C=result$XX,S=result$Xy,Q=result$yy,H=do.call(rbind,lapply(xs,function(x).gact_cross(x,U))),WY=crossprod(U,Y))
}

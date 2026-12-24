# Real gene intervals with synthetic marker/response axes, weighted features and composition.
args<-commandArgs(TRUE);stopifnot(length(args)==4L)
dyn.load(normalizePath(args[1]));source(args[2])
if(dir.exists(args[4]))stop("Refusing existing output")
dir.create(args[4],recursive=TRUE)
set.seed(20261224)
genes<-readRDS(file.path(args[3],"GRCh38_genesplus_annotation.rds"))
genes<-genes[genes$chr==1 & is.finite(genes$start)&is.finite(genes$stop),]
genes<-genes[order(genes$start),];genes<-genes[seq_len(min(128,nrow(genes))),]
# Synthetic positions on the genuine gene coordinate range, with boundary points.
positions<-sort(unique(c(seq(min(genes$start),max(genes$stop),length.out=2048),
                         genes$start,genes$stop)))
marker_ids<-paste0("synthetic-marker-",seq_along(positions))
membership<-lapply(seq_len(nrow(genes)),function(i)
 marker_ids[positions>=genes$start[i]&positions<genes$stop[i]])
names(membership)<-genes$EnsemblID
nonempty<-lengths(membership)>0;membership<-membership[nonempty]
gene_ids<-names(membership)
rawgo<-readRDS(file.path(args[3],"go.rds"))
pathways<-lapply(rawgo,function(x)intersect(unique(x),gene_ids))
pathways<-pathways[lengths(pathways)>0]
pathways<-head(pathways,32L)
stopifnot(length(pathways)>1L)
relation<-annotation_operator(pathways,gene_ids,assembly="GRCh38",
 provenance="Real GO memberships on real chr1 genes")
G<-op_extract(relation,gene_ids)
Z<-matrix(rnorm(length(marker_ids)*4),length(marker_ids),4,
 dimnames=list(marker_ids,paste0("simulated-trait",1:4)))
results<-list()
timed<-function(expr) {
 code<-substitute(expr);env<-parent.frame()
 median(replicate(3,{start<-Sys.time();for(i in 1:10)eval(code,env);as.numeric(difftime(Sys.time(),start,units="secs"))/10}))
}
for(layout in c("sparse","packed","runs","adaptive")) {
 op<-annotation_operator(membership,marker_ids,layout,assembly="GRCh38",
 provenance="Real gene intervals; synthetic ordered marker positions")
 X<-op_extract(op,marker_ids)
 actual<-composed_transpose(op,relation,Z)
 explicit<-crossprod(X%*%G,Z)
 err<-max(abs(actual-explicit))
 stopifnot(err<1e-8,all(actual==composed_transpose(op,relation,Z,4L)))
 # Explicit binary union differs from arithmetic counts where genes overlap.
 union<-((X%*%G)>0)*1
 results[[length(results)+1L]]<-data.frame(layout,operation="composed-counts",
  rows=nrow(X),columns=ncol(G),max_abs_error=err,seconds=timed(composed_transpose(op,relation,Z)),
  native_payload_bytes=sum(.Call("study_info",op$pointer)[,2]),
  count_union_difference=max(abs(explicit-crossprod(union,Z))))
 # Bound XX' to 128 selected marker rows.
 bounded<-op_extract(op,head(marker_ids,128))
 probe<-matrix(rnorm(ncol(X)*2),ncol(X),2,dimnames=list(colnames(X),c("a","b")))
 left<-op_product(op,probe,FALSE)
 stopifnot(max(abs(op_product(op,left)-crossprod(X,X%*%probe)))<1e-8)
 basis<-matrix(0,length(marker_ids),128L,dimnames=list(marker_ids,paste0("probe",1:128)))
 basis[cbind(1:128,1:128)]<-1
 selected_xxt<-op_product(op,op_product(op,basis),FALSE)[1:128,,drop=FALSE]
 stopifnot(max(abs(selected_xxt-tcrossprod(bounded)))<1e-10)
 implicit_gram<-crossprod(G,op_cross(op)%*%G)
 explicit_design<-X%*%G
 direct_beta<-solve(crossprod(explicit_design)+diag(3,ncol(G)),explicit)
 implicit_beta<-solve(implicit_gram+diag(3,ncol(G)),actual)
 predictions<-op_product(op,op_product(relation,implicit_beta,FALSE),FALSE)
 stopifnot(max(abs(implicit_beta-direct_beta))<1e-8,
           max(abs(predictions-explicit_design%*%direct_beta))<1e-8,
           max(abs((Z-predictions)-(Z-explicit_design%*%direct_beta)))<1e-8)
}
# Signed weights and dense continuous values are simulated, on the real interval membership.
weight<-lapply(membership,function(x)runif(length(x),-.5,1.5))
weighted<-annotation_operator(membership,marker_ids,"sparse",weight,assembly="GRCh38",provenance="Simulated signed weights")
W<-op_extract(weighted,marker_ids)
for(team in c(1L,4L)) {
 a<-op_product(weighted,Z,TRUE,team);stopifnot(max(abs(a-crossprod(W,Z)))<1e-8)
 results[[length(results)+1L]]<-data.frame(layout=paste0("weighted-sparse-",team),operation="XtY",
 rows=nrow(W),columns=ncol(W),max_abs_error=max(abs(a-crossprod(W,Z))),seconds=timed(op_product(weighted,Z,TRUE,team)),
 native_payload_bytes=sum(.Call("study_info",weighted$pointer)[,2]),count_union_difference=NA_real_)
}
continuous_sets<-setNames(rep(list(marker_ids),8),paste0("continuous-",1:8))
continuous_weights<-lapply(continuous_sets,function(x)rnorm(length(x)))
continuous<-annotation_operator(continuous_sets,marker_ids,"dense",continuous_weights,
 assembly="GRCh38",provenance="Simulated continuous annotations")
D<-op_extract(continuous,marker_ids)
stopifnot(max(abs(op_product(continuous,Z)-crossprod(D,Z)))<1e-8)
write.csv(do.call(rbind,results),file.path(args[4],"supplement.csv"),row.names=FALSE)
cat("PASS genomic interval, implicit count composition, cross-products and weighted/continuous checks\n")

args <- commandArgs(TRUE)
stopifnot(length(args)==4L)
dyn.load(normalizePath(args[1]));source(args[2])
input <- readRDS(args[3]);out<-args[4]
if(dir.exists(out))stop("Refusing existing output")
dir.create(out,recursive=TRUE)
set.seed(20261224)
layer <- c(input$sets$GO[seq_len(12)],input$sets$Reactome[seq_len(12)])
names(layer)<-paste0("annotation-",seq_along(layer))
members <- unique(unlist(layer,use.names=FALSE))
rows <- unique(c(members,sample(input$rows,min(4096,length(input$rows)))))
layer <- layer[lengths(layer)>0]
op <- annotation_operator(layer,rows,assembly="gene-ID-universe",provenance="GO + Reactome real memberships")
X <- op_extract(op,rows)
keep <- colSums(X)>0 & colSums(X)<nrow(X)
layer <- layer[keep];X<-X[,keep,drop=FALSE]
op <- annotation_operator(layer,rows,assembly="gene-ID-universe",provenance="GO + Reactome real memberships")
transformed <- op_transform(op,TRUE,TRUE)
F <- scale(X);dimnames(F)<-dimnames(X)
truth <- matrix(rnorm(ncol(F)*2,sd=.1),ncol(F),2,
                dimnames=list(colnames(F),c("simulated-trait1","simulated-trait2")))
Y <- F%*%truth+matrix(rnorm(nrow(F)*2),nrow(F),2)
Y <- scale(Y,center=TRUE,scale=FALSE);dimnames(Y)<-list(rows,colnames(truth))
score <- transform_product(transformed,Y)
reference_score <- crossprod(F,Y)
gram <- crossprod(F)
center <- transformed$center;scales<-transformed$scale
compressed_gram <- (op_cross(op)-length(rows)*(center%o%center))/outer(scales,scales)
near <- function(a,b,tolerance=1e-8) {
 error<-max(abs(a-b));stopifnot(is.finite(error),error<=tolerance*max(1,max(abs(b))));error
}
lambda<-3
timed <- function(expression) {
 start<-Sys.time();value<-force(expression)
 list(value=value,seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
}
dense <- timed(solve(gram+diag(lambda,ncol(F)),reference_score))
compressed <- timed(.Call("study_ridge",op$pointer,score,as.double(center),as.double(scales),lambda))
dimnames(compressed$value)<-dimnames(dense$value)
sufficient <- timed(solve(compressed_gram+diag(lambda,ncol(F)),score))
checks<-data.frame(check=c("score","gram","compressed-ridge","sufficient-ridge","predictions","residuals"),
 max_abs_error=c(near(score,reference_score),near(compressed_gram,gram),
 near(compressed$value,dense$value),near(sufficient$value,dense$value),
 near(transform_product(transformed,compressed$value,FALSE),F%*%dense$value),
 near(Y-transform_product(transformed,compressed$value,FALSE),Y-F%*%dense$value)))
owner <- timed(.Call("study_owner_statistics",op$pointer,Y[,1,drop=FALSE]))
checks <- rbind(checks,data.frame(check=c("gsea-gram","gsea-score"),
 max_abs_error=c(near(owner$value[[1]],gram),near(owner$value[[2]],reference_score[,1]))))
# Joint BayesC, existing installed gbayes with explicit fixed cross-trait covariance.
library(gbayes)
trait_names<-colnames(Y)
vb<-diag(.01,2);dimnames(vb)<-list(trait_names,trait_names)
ve<-diag(1,2);dimnames(ve)<-dimnames(vb)
fit <- function(xx,xy) gbayes::mblr(xx,xy,crossprod(Y),nrow(Y),method="bayesC",
  pi=rep(.25,4),vb=vb,ve=ve,updateB=FALSE,updateE=FALSE,updatePi=FALSE,
  nit=100,nburn=20,nchains=1,ncores=1,seed=20261224)
bayes_dense<-timed(fit(gram,reference_score))
bayes_compressed<-timed(fit(compressed_gram,score))
coeff_dense<-coef(bayes_dense$value);coeff_compressed<-coef(bayes_compressed$value)
checks<-rbind(checks,data.frame(check="joint-BayesC-coefficients",
 max_abs_error=near(coeff_compressed,coeff_dense,1e-7)))
write.csv(checks,file.path(out,"correctness.csv"),row.names=FALSE)
write.csv(data.frame(route=c("dense-ridge","compressed-operator-ridge","sufficient-ridge","dense-BayesC","compressed-statistics-BayesC","gsea-preparation"),
 seconds=c(dense$seconds,compressed$seconds,sufficient$seconds,bayes_dense$seconds,bayes_compressed$seconds,owner$seconds)),
 file.path(out,"timings.csv"),row.names=FALSE)
saveRDS(list(rows=nrow(X),features=ncol(X),traits=2,seed=20261224,lambda=lambda,
 response="Simulated gene-level statistics on real GO/Reactome memberships",
 iterations=100,burnin=20,prior_covariance=vb,residual_covariance=ve,pattern_weights=rep(.25,4),
 dll_md5=tools::md5sum(args[1]),gbayes_version=as.character(packageVersion("gbayes")),
 peak_bytes=.Call("study_memory"),session=capture.output(sessionInfo())),
 file.path(out,"identity.rds"))
cat("PASS multivariate ridge and joint BayesC parity:",nrow(X),"genes",ncol(X),"features\n")

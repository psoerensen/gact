file<-file.path(suite,'packages/gsea/tests/testthat/test-direct-bayesian-workflows.R')
expressions<-parse(file)
eval(expressions[[1]]) # shared fixture
near<-function(a,b)stopifnot(isTRUE(all.equal(a,b,tolerance=1e-9)))
rejects<-function(expr)stopifnot(inherits(try(force(expr),silent=TRUE),'try-error'))
f<-direct_workflow_fixture();Y<-cbind(T1=f$stat$score,T2=cos(seq_len(nrow(f$stat))));rownames(Y)<-f$stat$gene
for(method in c('bayesC','bayesR'))for(sc in c(TRUE,FALSE))for(joint in c(TRUE,FALSE)) {
 y<-if(joint)Y else Y[,1,drop=FALSE]
 a<-magma(y,f$sets,method=method,nit=50,nburn=10,nrun=1,control=list(scale_features=sc,scale_response=sc))
 b<-magma(y,f$X,method=method,nit=50,nburn=10,nrun=1,control=list(scale_features=sc,scale_response=sc))
 stopifnot(a$timing$native[[1]]$preparation_route=='direct_set_cross_products',b$timing$native[[1]]$preparation_route=='projected_design')
 near(a$pathways,b$pathways);near(a$parameters,b$parameters)
}
for(center in c(TRUE,FALSE))for(sf in c(TRUE,FALSE))for(sy in c(TRUE,FALSE)) {
 s<-set_cross_products(f$sets,Y[rev(rownames(Y)),,drop=FALSE],rownames(Y),center,sf,sy)
 x<-scale(f$X,center,sf);y<-scale(Y,center,sy)
 near(s$XX,crossprod(x));near(s$Xy,crossprod(x,y));near(s$yy,crossprod(y))
 stopifnot(identical(dimnames(s$Xy),list(names(f$sets),colnames(Y))))
}
bad<-Y;bad[1,2]<-NA_real_;rejects(set_cross_products(f$sets,bad))
bad<-Y;colnames(bad)<-c('a','a');rejects(set_cross_products(f$sets,bad))
rejects(set_cross_products(f$sets,Y,maximum_matrix_bytes=(9+6+4)*8-1))
rejects(magma(Y,list(all=rownames(Y)),method='bayesC',nit=5,nburn=0,nrun=1))
covariates<-matrix(sin(seq_len(nrow(Y))*.37),ncol=1,dimnames=list(rownames(Y),'covariate'))
a<-magma(Y,f$sets,method='bayesC',nit=20,nburn=5,nrun=1,control=list(),sampling=list(gene_covariance='independent'))
stat<-lapply(seq_len(ncol(Y)),function(h)data.frame(gene=rownames(Y),score=Y[,h]));names(stat)<-colnames(Y)
prior<-list(effect_covariance=diag(.02,2));dimnames(prior$effect_covariance)<-list(colnames(Y),colnames(Y))
ve<-diag(1,2);dimnames(ve)<-dimnames(prior$effect_covariance)
b<-gsea(stat,f$sets,'bayesc',covariates=covariates,sampling=list(gene_covariance='independent',trait_covariance=ve),
 prior=prior,control=list(sampling_sweeps=20,burnin=5,seeds=10))
stopifnot(b$timing$native[[1]]$preparation_route=='projected_design')
cat('Focused sourced R-adapter checks completed; this is not an installed-package check.\n')

args<-commandArgs(TRUE)
if(length(args)!=2)stop('Usage: qualify-statistics-routes.R RETAINED_FIXTURE NEW_OUTPUT')
library(gact);library(Matrix);library(gbayes)
out<-args[2];if(dir.exists(out))stop('Retained output exists');dir.create(out,recursive=TRUE)
d<-readRDS(args[1]);ids<-rownames(d$stat)
sets<-d$sets;ix<-lapply(sets,function(s)sort(match(intersect(unique(s),ids),ids)))
X<-sparseMatrix(i=unlist(ix,use.names=FALSE),j=rep(seq_along(ix),lengths(ix)),x=1,dims=c(length(ids),length(ix)),dimnames=list(ids,names(ix)))
# Select 64 actual features with independent intercept-projected columns.
# This changes the feature subset explicitly, not the factor rank or model.
rawC<-as.matrix(crossprod(X))-tcrossprod(as.double(colSums(X)))/nrow(X)
ch<-suppressWarnings(chol(rawC,pivot=TRUE,tol=1e-10*max(diag(rawC))))
stopifnot(attr(ch,'rank')>=64L);selected<-attr(ch,'pivot')[seq_len(64)]
write.csv(data.frame(feature=colnames(X)[selected]),file.path(out,'selected-features.csv'),row.names=FALSE)
X<-X[,selected,drop=FALSE]
Y<-d$stat;storage.mode(Y)<-'double';layers<-list(Reactome=X)
result<-data.frame();stats<-list();fits<-list()
for(route in c('Matrix','direct','gsea','factor')) {
  start<-Sys.time();z<-prepareStatistics(layers,Y,'retained historical axis','recovered source; original frozen fixture unlocated',route=route)
  prep<-as.numeric(difftime(Sys.time(),start,units='secs'));stats[[route]]<-z
  if(route!='Matrix')stopifnot(max(abs(z$S-stats$Matrix$S))<1e-8,max(abs(z$Q-stats$Matrix$Q))<1e-8)
  dense<-if(route=='factor')crossprod(z$C$factor) else if(route=='direct')as.matrix(crossprod(z$C$design)-tcrossprod(as.matrix(crossprod(z$C$design,z$C$basis))))/outer(z$C$scales,z$C$scales) else z$C
  error<-max(abs(dense-stats$Matrix$C));stopifnot(error<1e-8)
  vb<-matrix(c(.02,.005,.005,.02),2,2,dimnames=list(colnames(Y),colnames(Y)));ve<-matrix(c(1,.2,.2,1),2,2,dimnames=dimnames(vb))
  start<-Sys.time();fit<-fitStatistics(z,method='bayesC',nit=200,nburn=40,nchains=2,ncores=1,seed=10,vb=vb,ve=ve,pi=rep(.25,4),updateB=FALSE,updateE=FALSE,updatePi=FALSE)
  fitsec<-as.numeric(difftime(Sys.time(),start,units='secs'));fits[[route]]<-fit
  parity<-if(route=='Matrix')0 else max(abs(coef(fit)-coef(fits$Matrix)))
  pip<-if(route=='Matrix')0 else max(abs(extract(fit,'pips')-extract(fits$Matrix,'pips')))
  variance<-if(route=='Matrix')0 else max(abs(extract(fit,'effectVariance')-extract(fits$Matrix,'effectVariance')))
  stopifnot(parity<1e-8,pip<1e-8,variance<1e-8)
  result<-rbind(result,data.frame(route,rows=nrow(Y),features=ncol(X),traits=ncol(Y),preparation_seconds=prep,fit_seconds=fitsec,C_max_error=error,posterior_mean_max_error=parity,pip_max_error=pip,posterior_variance_max_error=variance))
  write.csv(result,file.path(out,'routes.csv'),row.names=FALSE)
}
write.csv(result,file.path(out,'routes.csv'),row.names=FALSE)

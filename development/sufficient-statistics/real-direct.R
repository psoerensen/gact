out <- Sys.getenv('STUDY_OUTPUT','build/sufficient-statistics/real-direct-v3')
if(dir.exists(out))stop('Refusing existing result directory')
dir.create(out,recursive=TRUE)
library(Matrix)
library(gbayes)
time_call <- function(expr){start<-Sys.time();value<-force(expr);list(value=value,seconds=as.numeric(difftime(Sys.time(),start,units='secs')))}
near <- function(a,b,tol=1e-8){e<-max(abs(a-b));stopifnot(is.finite(e),e<tol*max(1,max(abs(b))));e}
source_root<-Sys.getenv('STUDY_SOURCE','build/sufficient-statistics/retained-source')
a<-readRDS(file.path(source_root,'GWAS1_vegas.rds'))
b<-readRDS(file.path(source_root,'GWAS2_vegas.rds'))
raw<-readRDS(file.path(source_root,'reactome2ensg.rds'))
ids<-intersect(a$Gene,b$Gene)
Y<-cbind(GWAS1=a$Z[match(ids,a$Gene)],GWAS2=b$Z[match(ids,b$Gene)])
rownames(Y)<-ids
sets<-lapply(raw[lengths(raw)>50],function(s)intersect(unique(s),ids))
ann<-readRDS(file.path(source_root,'genesplus_annotation.rds'))
chr<-ann$chr[match(ids,ann$EnsemblID)]
stopifnot(nrow(Y)==17955L,length(sets)==1324L,all(is.finite(Y)),length(unique(chr))==22L,
          !anyNA(chr),!anyDuplicated(ids))
saveRDS(list(stat=Y,sets=sets,chromosome=chr,recovery='Retained source data, original frozen RDS unlocated'),file.path(out,'recovered-fixture.rds'))
single<-time_call(set_cross_products(sets,setNames(Y[,1],ids)))
direct<-time_call(set_cross_products(sets,Y))
mapped<-match(unlist(sets,use.names=FALSE),ids)
X<-sparseMatrix(i=mapped,j=rep(seq_along(sets),lengths(sets)),x=1,
  dims=c(length(ids),length(sets)),dimnames=list(ids,names(sets)))
sparse<-time_call({
 mu<-colMeans(X);sx<-sqrt((colSums(X)-length(ids)*mu^2)/(length(ids)-1))
 y<-scale(Y);list(XX=(as.matrix(crossprod(X))-length(ids)*tcrossprod(mu))/outer(sx,sx),
 Xy=(as.matrix(crossprod(X,y))-mu%o%colSums(y))/sx,yy=crossprod(y))})
checks<-data.frame(check=c('scalar-C','scalar-S','sparse-C','sparse-S','sparse-Q'),
 error=c(near(direct$value$XX,single$value$XX),near(direct$value$Xy[,1],single$value$Xy),
 near(direct$value$XX,sparse$value$XX),near(direct$value$Xy,sparse$value$Xy),near(direct$value$yy,sparse$value$yy)))
# Matched historical joint controls; existing dense projected constructor remains the oracle.
dense<-time_call(as.matrix(X))
fit_direct<-time_call(magma(Y,sets,method='bayesC',pi=.01,nit=1000,nburn=200,nrun=2,seed=10,
  control=list(threads=1,maximum_preparation_bytes=1536*1024^2,memory_limit_bytes=1536*1024^2)))
fit_projected<-time_call(magma(Y,dense$value,method='bayesC',pi=.01,nit=1000,nburn=200,nrun=2,seed=10,
  control=list(threads=1,maximum_preparation_bytes=1536*1024^2,memory_limit_bytes=1536*1024^2)))
saveRDS(list(direct=fit_direct,projected=fit_projected),file.path(out,'timed-fits.rds'))
stopifnot(fit_direct$value$timing$native[[1]]$preparation_route=='direct_set_cross_products',
          fit_projected$value$timing$native[[1]]$preparation_route=='projected_design')
checks<-rbind(checks,data.frame(check=c('posterior-mean','posterior-PIP','posterior-variance'),error=c(
 near(fit_direct$value$pathways$mean,fit_projected$value$pathways$mean),
 near(fit_direct$value$pathways$pip,fit_projected$value$pathways$pip),
 near(fit_direct$value$pathways$variance,fit_projected$value$pathways$variance))))
write.csv(checks,file.path(out,'checks.csv'),row.names=FALSE)
timings<-data.frame(route=c('scalar-direct-statistics','joint-direct-statistics','Matrix-sparse-low-rank-statistics',
 'dense-materialization','joint-direct-workflow','joint-projected-workflow'),
 seconds=c(single$seconds,direct$seconds,sparse$seconds,dense$seconds,fit_direct$seconds,fit_projected$seconds),
 preparation_seconds=c(single$value$preparation_seconds,direct$value$preparation_seconds,sparse$seconds,dense$seconds,
 fit_direct$value$timing$preparation_seconds,fit_projected$value$timing$preparation_seconds),
 fit_seconds=c(rep(NA_real_,4),fit_direct$value$timing$blr_fit_seconds,fit_projected$value$timing$blr_fit_seconds))
write.csv(timings,file.path(out,'timings.csv'),row.names=FALSE)
saveRDS(list(direct=fit_direct$value,projected=fit_projected$value),file.path(out,'fits.rds'))
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
print(checks);print(timings)

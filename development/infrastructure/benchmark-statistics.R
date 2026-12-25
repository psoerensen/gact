args<-commandArgs(TRUE)
if(length(args)!=4)stop("Usage: benchmark-statistics.R RETAINED_FIXTURE ANNOTATIONS NEW_OUTPUT Matrix|direct")
library(gact);library(Matrix);library(gbayes)
fixture<-normalizePath(args[1],mustWork=TRUE);annotations<-normalizePath(args[2],mustWork=TRUE);out<-args[3];route<-match.arg(args[4],c("Matrix","direct"))
if(dir.exists(out))stop("Retained output exists");dir.create(out,recursive=TRUE)
data<-readRDS(fixture);Y<-data$stat;storage.mode(Y)<-"double";ids<-rownames(Y)
stopifnot(nrow(Y)==17955L,ncol(Y)==2L,length(data$sets)==1324L)
times<-checks<-data.frame();start_workflow<-Sys.time()
timed<-function(expr){start<-Sys.time();value<-force(expr);list(value=value,seconds=as.numeric(difftime(Sys.time(),start,units="secs")))}
record<-function(label,run){times<<-rbind(times,data.frame(route,operation=label,seconds=run$seconds));write.csv(times,file.path(out,"timings.csv"),row.names=FALSE);run$value}
near<-function(a,b,label,tolerance=1e-8){error<-max(abs(a-b));stopifnot(is.finite(error),error<tolerance*max(1,max(abs(b))));checks<<-rbind(checks,data.frame(check=label,max_abs_error=error));write.csv(checks,file.path(out,"checks.csv"),row.names=FALSE)}
ga<-list(dirs=c(gsets=dirname(fixture)))
sets<-lapply(data$sets,function(s)intersect(unique(s),ids));mapped<-lapply(sets,function(s)sort(match(s,ids)))
X<-record("1324-feature Matrix CSC construction",timed(sparseMatrix(i=unlist(mapped,use.names=FALSE),j=rep(seq_along(mapped),lengths(mapped)),x=1,
  dims=c(length(ids),length(sets)),dimnames=list(ids,names(sets)))))
layers<-list(Reactome=X);assembly<-"historical hsa gene-ID axis";provenance<-"Recovered retained sources; original frozen output.rds unlocated"
plan<-planStatistics(layers,Y,memory_mb=1536,route=route);saveRDS(plan,file.path(out,"plan.rds"))
ss<-record("full two-trait preparation",timed(prepareStatistics(layers,Y,assembly,provenance,memory_mb=1536,route=route)))
# Independent maintained Matrix raw overlap/implicit intercept reference.
mu<-Matrix::colMeans(X);sx<-sqrt((Matrix::colSums(X^2)-nrow(X)*mu^2)/(nrow(X)-1));ys<-scale(Y)
Sref<-as.matrix(crossprod(X,ys))/sx
near(ss$S,Sref,"full S");near(ss$Q,crossprod(ys),"full Q")
cache<-file.path(out,"cache")
saved<-record("verified cache prepare/write",timed(prepareStatistics(layers,Y,assembly,provenance,cache_dir=cache,memory_mb=1536,route=route)))
loaded<-record("verified cache read/reuse",timed(prepareStatistics(layers,Y,assembly,provenance,cache_dir=cache,memory_mb=1536,route=route)))
stopifnot(loaded$execution$cache_hit);near(loaded$S,ss$S,"cache S")
reopened<-record("bounded cache reopen without original design",timed(readStatistics(cache,ss$identity,memory_mb=1536)));near(reopened$S,ss$S,"standalone cache S")
one<-record("initial single trait preparation",timed(prepareStatistics(layers,Y[,1,drop=FALSE],assembly,provenance,memory_mb=1536,route=route)))
extended<-record("incremental second trait",timed(appendStatisticsTraits(one,layers,Y[,1,drop=FALSE],Y[,2,drop=FALSE],assembly,provenance,memory_mb=1536)))
near(extended$S,ss$S,"trait addition S");near(extended$Q,ss$Q,"trait addition Q")
rm(saved,loaded,reopened,one,extended);gc()
# Matched fixed-prior computational comparison, not a biological discovery fit.
fitargs<-list(method="bayesC",nit=1000,nburn=200,nthin=1,nchains=2,ncores=1,seed=10,
  updateB=FALSE,updateE=FALSE,updatePi=FALSE,control=list(retainDiagnostics=FALSE),memory_mb=1536)
scalar_ss<-subsetStatistics(ss,traits=colnames(Y)[1]);scalar<-record("full 1324-feature scalar fit",timed(do.call(fitStatistics,c(list(object=scalar_ss,vb=.02,ve=1,pi=.01),fitargs))))
vb<-matrix(c(.02,.005,.005,.02),2,2,dimnames=list(colnames(Y),colnames(Y)));ve<-matrix(c(1,.2,.2,1),2,2,dimnames=list(colnames(Y),colnames(Y)))
joint<-record("full 1324-feature joint fit",timed(do.call(fitStatistics,c(list(object=ss,vb=vb,ve=ve,pi=c(.9801,.0099,.0099,.0001)),fitargs))))
write.csv(data.frame(feature=ss$features,scalar_mean=as.vector(coef(scalar)),scalar_pip=as.vector(extract(scalar,"pips")),scalar_variance=as.vector(extract(scalar,"effectVariance")),
  mean1=coef(joint)[,1],mean2=coef(joint)[,2],pip1=extract(joint,"pips")[,1],pip2=extract(joint,"pips")[,2],variance1=extract(joint,"effectVariance")[,1],variance2=extract(joint,"effectVariance")[,2]),file.path(out,"posterior-parity.csv"),row.names=FALSE)
full_parallel_args<-fitargs;full_parallel_args$ncores<-2
full_parallel<-record("full 1324-feature joint two-chain parallel fit",timed(do.call(fitStatistics,c(list(object=ss,vb=vb,ve=ve,pi=c(.9801,.0099,.0099,.0001)),full_parallel_args))))
near(coef(full_parallel),coef(joint),"full parallel posterior");stopifnot(identical(full_parallel$final,joint$final))
# Bounded repeat/parallel/restart workload: same real rows and first 64 pathways.
small<-subsetStatistics(ss,features=ss$features[1:64]);short<-fitargs;short$nit<-40;short$nburn<-10
first<-record("64-feature initial fit",timed(do.call(fitStatistics,c(list(object=small,vb=vb,ve=ve,pi=rep(.25,4)),short))))
again<-record("64-feature repeated fit",timed(do.call(fitStatistics,c(list(object=small,vb=vb,ve=ve,pi=rep(.25,4)),short))))
near(coef(first),coef(again),"repeated posterior")
parallel<-short;parallel$ncores<-2
two<-record("64-feature two-chain parallel fit",timed(do.call(fitStatistics,c(list(object=small,vb=vb,ve=ve,pi=rep(.25,4)),parallel))))
near(coef(two),coef(first),"parallel posterior");stopifnot(identical(two$final,first$final))
checkpoint<-file.path(out,"checkpoint.rds");saveRDS(first,checkpoint);first<-readRDS(checkpoint)
resumed<-record("64-feature checkpoint continuation 30 transitions",timed(fitStatistics(small,method="bayesC",nit=30,continuation=first,ncores=2,memory_mb=1536)))
long<-short;long$nit<-70
whole<-record("64-feature uninterrupted 70 transitions",timed(do.call(fitStatistics,c(list(object=small,vb=vb,ve=ve,pi=rep(.25,4)),long))))
stopifnot(identical(resumed$final,whole$final));near(as.double(extract(resumed,"effects",state="final")),as.double(extract(whole,"effects",state="final")),"checkpoint final effects",1e-13)
# Real 22-chromosome raw moments with training-only standardization. Use 64
# features for the held-out comparison, recording all exclusions explicitly.
selected<-X[,1:64];part<-record("64-feature 22-chromosome raw moments",timed(partitionStatistics(list(Reactome=selected),Y,data$chromosome,assembly,provenance,memory_mb=1536)))
train<-record("chromosome 1 holdout from raw moments",timed(trainingStatistics(part,"1",drop_constant=TRUE)))
keep<-data$chromosome!=1;features<-sub("^Reactome::","",train$features)
fresh<-record("chromosome 1 holdout fresh preparation",timed(prepareStatistics(list(Reactome=selected[keep,features,drop=FALSE]),Y[keep,,drop=FALSE],assembly,provenance,memory_mb=1536,route="Matrix")))
near(train$C,fresh$C,"chromosome holdout C");near(train$S,fresh$S,"chromosome holdout S");near(train$Q,fresh$Q,"chromosome holdout Q")
# Four real annotation layers, the same bounded 16-per-layer shape as S1-S8.
raw<-list(Reactome=sets,GO=readRDS(file.path(annotations,"go.rds")),STRING=readRDS(file.path(annotations,"string2ensg.rds")),STITCH=readRDS(file.path(annotations,"stitch2ensg.rds")))
make<-function(s){s<-lapply(s,function(x)intersect(unique(x),ids));s<-s[lengths(s)>5&lengths(s)<length(ids)];s<-head(s,16);i<-lapply(s,function(x)sort(match(x,ids)));sparseMatrix(i=unlist(i,use.names=FALSE),j=rep(seq_along(i),lengths(i)),x=1,dims=c(length(ids),length(s)),dimnames=list(ids,names(s)))}
multi<-lapply(raw,make);a<-prepareStatistics(multi[1:2],Y,assembly,provenance,route=route)
added<-record("incremental two annotation layers",timed(appendStatisticsLayers(a,multi[1:2],multi[3:4],Y,assembly,provenance,memory_mb=1536)))
all<-record("four-layer fresh preparation",timed(prepareStatistics(multi,Y,assembly,provenance,memory_mb=1536,route=route)))
near(added$S,all$S,"layer addition S");if(route=="Matrix")near(added$C,all$C,"layer addition C")
set.seed(20261224);scaling<-data.frame()
for(t in c(1,2,8,16)) {
  response<-if(t<=2)Y[,seq_len(t),drop=FALSE] else cbind(Y,matrix(rnorm(nrow(Y)*(t-2)),nrow(Y),t-2,dimnames=list(ids,paste0("simulated",seq_len(t-2)))))
  run<-timed(prepareStatistics(multi,response,assembly,paste(provenance,"trait scaling; extra responses simulated"),route=route))
  scaling<-rbind(scaling,data.frame(rows=nrow(Y),features=sum(vapply(multi,ncol,integer(1))),traits=t,layers=4,seconds=run$seconds,estimated_managed_peak_bytes=run$value$plan$estimated_managed_peak_bytes))
}
write.csv(scaling,file.path(out,"scaling.csv"),row.names=FALSE)
sha<-function(path){con<-file(path,"rb");on.exit(close(con));as.character(openssl::sha256(con))}
write.csv(data.frame(file=basename(fixture),sha256=sha(fixture),rows=nrow(Y),traits=ncol(Y),features=ncol(X),memberships=length(X@x)),file.path(out,"fixture.csv"),row.names=FALSE)
write.csv(data.frame(route,cache_bytes=sum(file.info(list.files(cache,recursive=TRUE,full.names=TRUE))$size),workflow_seconds=as.numeric(difftime(Sys.time(),start_workflow,units="secs"))),file.path(out,"storage.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"));cat("Complete installed gact workflow:",route,"\n")

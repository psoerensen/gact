args<-commandArgs(TRUE)
if(length(args)!=1||dir.exists(args[1]))stop('Usage: qualify-cache-concurrency.R NEW_OUTPUT')
out<-args[1];dir.create(out,recursive=TRUE);out<-normalizePath(out,winslash='/')
library(gact);library(Matrix)
set.seed(20261225);n<-200;ids<-paste0('row',seq_len(n))
X<-Matrix(matrix(rbinom(n*30,1,.1),n,30,dimnames=list(ids,paste0('set',1:30))),sparse=TRUE)
Y<-matrix(rnorm(n*2),n,2,dimnames=list(ids,c('a','b')))
cluster<-parallel::makePSOCKcluster(2,outfile=file.path(out,'workers.log'))
result<-tryCatch(parallel::parLapply(cluster,1:2,function(worker,paths,design,response,out) {
  .libPaths(paths);library(gact)
  file.create(file.path(out,paste0('ready-',worker)))
  start<-Sys.time()
  while(!all(file.exists(file.path(out,paste0('ready-',1:2))))) {
    if(as.numeric(difftime(Sys.time(),start,units='secs'))>20)stop('Worker barrier timeout')
    Sys.sleep(.01)
  }
  tryCatch({z<-prepareStatistics(list(x=design),response,'controlled axis','seed20261225',cache_dir=file.path(out,'cache'))
    list(outcome=if(z$execution$cache_hit)'verified cache hit' else 'published',identity=z$identity)},
    error=function(e){if(!grepl('locked',conditionMessage(e)))stop(e);list(outcome='excluded by atomic lock',identity=NA_character_)})
},paths=.libPaths(),design=X,response=Y,out=out),finally=parallel::stopCluster(cluster))
stopifnot(sum(vapply(result,function(x)x$outcome=='published',logical(1)))==1)
published<-result[[which(vapply(result,function(x)x$outcome=='published',logical(1)))]]$identity
z<-readStatistics(file.path(out,'cache'),published)
fresh<-prepareStatistics(list(x=X),Y,'controlled axis','seed20261225')
stopifnot(identical(z$C,fresh$C),identical(z$S,fresh$S),identical(z$Q,fresh$Q),length(inspectStatisticsCache(file.path(out,'cache')))==0)
write.csv(data.frame(worker=1:2,outcome=vapply(result,`[[`,character(1),'outcome'),verified_C_S_Q=TRUE),file.path(out,'concurrency.csv'),row.names=FALSE)

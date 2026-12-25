workflow_start<-Sys.time()
out<-Sys.getenv('STUDY_OUTPUT','build/sufficient-statistics/reuse-study-v2')
if(dir.exists(out))stop('Refusing existing output')
dir.create(out,recursive=TRUE)
source(Sys.getenv('STUDY_STATISTICS','build/sufficient-statistics/statistics.R'))
dyn.load(normalizePath(Sys.getenv('STUDY_OPERATORS','build/multilayer-study/receiving-build/annotation_operators.dll')))
source(Sys.getenv('STUDY_M_SOURCE','../gact/development/multilayer-matrix/operators.R'))
Rcpp::sourceCpp(Sys.getenv('STUDY_OWNER_FIT','build/sufficient-statistics/owner_fit.cpp'),cacheDir=cache,rebuild=FALSE)
fixture<-readRDS(Sys.getenv('STUDY_FIXTURE','build/sufficient-statistics/reconstructed-output.rds'))
Y<-fixture$stat;storage.mode(Y)<-'double';rows<-rownames(Y);chr<-as.character(fixture$chromosome)
annotation_root<-Sys.getenv('STUDY_ANNOTATIONS')
stopifnot(dir.exists(annotation_root),!anyNA(chr),length(unique(chr))==22L)
raw<-list(Reactome=fixture$sets,GO=readRDS(file.path(annotation_root,'go.rds')),
 STRING=readRDS(file.path(annotation_root,'string2ensg.rds')),STITCH=readRDS(file.path(annotation_root,'stitch2ensg.rds')))
layers<-lapply(raw,function(s){s<-lapply(s,function(x)intersect(unique(x),rows));s<-s[lengths(s)>5 & lengths(s)<length(rows)];s[seq_len(min(16,length(s)))]})
assembly<-'hsa.0.0.1 gene-ID universe';provenance<-'Retained GWAS1/GWAS2 Z plus real annotation memberships; frozen historical RDS unlocated'
timed<-function(expr){start<-Sys.time();value<-force(expr);list(value=value,seconds=as.numeric(difftime(Sys.time(),start,units='secs')))}
checks<-data.frame(check=character(),max_abs_error=double());times<-data.frame(route=character(),seconds=double())
near<-function(a,b,label,tol=1e-8){error<-max(abs(a-b));stopifnot(is.finite(error),error<tol*max(1,max(abs(b))));
 checks<<-rbind(checks,data.frame(check=label,max_abs_error=error));invisible(error)}
add_time<-function(label,run){times<<-rbind(times,data.frame(route=label,seconds=run$seconds));run$value}
prepared<-add_time('compressed-four-layer-preparation',timed(stat_prepare(layers,Y,assembly,provenance)))
flat<-unlist(lapply(names(layers),function(k){s<-layers[[k]];names(s)<-paste0(k,'::',names(s));s}),recursive=FALSE)
X<-vapply(flat,function(s)as.double(rows%in%s),numeric(length(rows)));rownames(X)<-rows
dense<-add_time('dense-four-layer-statistics',timed({F<-scale(X);V<-scale(Y);list(C=crossprod(F),S=crossprod(F,V),Q=crossprod(V))}))
for(name in c('C','S','Q'))near(prepared[[name]],dense[[name]],paste0('compressed-dense-',name))
cachepath<-file.path(out,'statistics.rds');add_time('cache-write',timed(stat_save(prepared,cachepath)))
restored<-add_time('cache-read-verified',timed(stat_load(cachepath,prepared$identity)))
stopifnot(identical(prepared,restored))
bad<-try(stat_load(cachepath,'wrong identity'),silent=TRUE);stopifnot(inherits(bad,'try-error'))
envelope<-readRDS(cachepath);envelope$payload$S[1,1]<-envelope$payload$S[1,1]+1;corrupt<-file.path(out,'deliberately-corrupt-cache.rds');saveRDS(envelope,corrupt)
stopifnot(inherits(try(stat_load(corrupt,prepared$identity),silent=TRUE),'try-error'))
part<-stat_subset(prepared,rev(prepared$features[1:12]),rev(prepared$traits))
near(part$S,prepared$S[part$features,part$traits,drop=FALSE],'feature-trait-subset')
one<-stat_prepare(layers,Y[,1,drop=FALSE],assembly,provenance)
added<-add_time('incremental-trait-no-Gram',timed(stat_append_traits(one,layers,Y[,1,drop=FALSE],Y[,2,drop=FALSE],assembly,provenance)))
for(name in c('C','S','Q'))near(added[[name]],prepared[[name]],paste0('append-trait-',name))
base<-stat_prepare(layers[1:2],Y,assembly,provenance)
added<-add_time('incremental-two-layers',timed(stat_append_layers(base,layers[1:2],layers[3:4],Y,assembly,provenance)))
for(name in c('C','S','Q'))near(added[[name]],prepared[[name]],paste0('append-layer-',name))
changed<-Y[,2,drop=FALSE];changed[1,1]<-NA_real_
stopifnot(inherits(try(stat_append_traits(one,layers,Y[,1,drop=FALSE],changed,assembly,provenance),silent=TRUE),'try-error'))
# Exact low-rank nuisance correction with gene-length / marker-count covariates.
ann<-readRDS(file.path(Sys.getenv('STUDY_SOURCE','build/sufficient-statistics/retained-source'),'genesplus_annotation.rds'))
scores<-readRDS(file.path(Sys.getenv('STUDY_SOURCE','build/sufficient-statistics/retained-source'),'GWAS1_vegas.rds'))
W<-cbind('(Intercept)'=1,log_length=log(ann$length[match(rows,ann$EnsemblID)]),log_marker_count=log1p(scores$m[match(rows,scores$Gene)]));rownames(W)<-rows
adjusted<-stat_prepare(layers,Y,assembly,provenance,W)
RX<-qr.resid(qr(W),X);RY<-qr.resid(qr(W),Y);df<-nrow(Y)-ncol(W)
xs<-sqrt(colSums(RX^2)/df);ys<-sqrt(colSums(RY^2)/df)
near(adjusted$C,crossprod(sweep(RX,2,xs,'/')),'nuisance-C')
near(adjusted$S,crossprod(sweep(RX,2,xs,'/'),sweep(RY,2,ys,'/')),'nuisance-S')
near(adjusted$Q,crossprod(sweep(RY,2,ys,'/')),'nuisance-Q')
group<-rep(seq_along(layers),lengths(layers));covariance<-lapply(seq_along(layers),function(i)matrix(c(.02,.004,.004,.01)*i,2,2));names(covariance)<-names(layers)
fits<-list()
for(mode in c('C-fixed','R-fixed','C-group-learned','R-group-learned','C-residual-learned')){
 run<-timed(study_group_fit(prepared$C,prepared$S,prepared$Q,prepared$dimension,as.integer(group),covariance,
   learn_groups=grepl('group-learned',mode),learn_residual=grepl('residual-learned',mode),bayesr=startsWith(mode,'R'),sweeps=500,burnin=100))
 fits[[mode]]<-add_time(paste0('four-layer-',mode),run)
 stopifnot(all(is.finite(fits[[mode]]$mean)),all(is.finite(fits[[mode]]$pip)))
}
saveRDS(fits,file.path(out,'group-fits.rds'))
write.csv(data.frame(model=names(fits),maximum_chain_pip_range=vapply(fits,`[[`,numeric(1),'maximum_chain_pip_range'),
 fit_seconds=vapply(fits,`[[`,numeric(1),'fit_seconds')),file.path(out,'fit-diagnostics.csv'),row.names=FALSE)
# Exact existing factorized cross-products; this is a full thin QR, not truncated PCA.
F<-scale(X);qrX<-qr(F,LAPACK=FALSE,tol=1e-12);R<-qr.R(qrX);R<-R[,order(qrX$pivot),drop=FALSE]
coords<-as.vector(crossprod(qr.Q(qrX),scale(Y)[,1]))
factored<-study_factor_fit(prepared$C,R,coords,prepared$S[,1])
near(factored$dense_mean,factored$factor_mean,'factorized-scalar-posterior',1e-6)
near(factored$dense_pip,factored$factor_pip,'factorized-scalar-PIP',1e-6)
write.csv(data.frame(route=c('dense-bind','factor-bind','dense-fit','factor-fit'),seconds=unlist(factored[5:8])),file.path(out,'factor-timings.csv'),row.names=FALSE)
write.csv(checks,file.path(out,'checks.csv'),row.names=FALSE);write.csv(times,file.path(out,'timings.csv'),row.names=FALSE)
saveRDS(list(prepared=prepared,layers=layers,X=X,Y=Y,chromosome=chr,W=W),file.path(out,'prepared-study.rds'))
write.csv(data.frame(layer=names(layers),features=lengths(layers),memberships=vapply(layers,function(x)sum(lengths(x)),numeric(1))),file.path(out,'dimensions.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
write.csv(data.frame(workflow_seconds=as.numeric(difftime(Sys.time(),workflow_start,units='secs')),
 peak_working_set_bytes=.Call('study_memory'),cache_bytes=file.info(cachepath)$size),file.path(out,'resources.csv'),row.names=FALSE)
print(checks);print(times)

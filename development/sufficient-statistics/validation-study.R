workflow_start<-Sys.time()
out<-Sys.getenv('STUDY_OUTPUT','build/sufficient-statistics/validation-study')
if(dir.exists(out))stop('Refusing existing output')
dir.create(out,recursive=TRUE)
source(Sys.getenv('STUDY_STATISTICS','build/sufficient-statistics/statistics.R'))
dyn.load(normalizePath(Sys.getenv('STUDY_OPERATORS','build/multilayer-study/receiving-build/annotation_operators.dll')))
source(Sys.getenv('STUDY_M_SOURCE','../gact/development/multilayer-matrix/operators.R'))
Rcpp::sourceCpp(Sys.getenv('STUDY_OWNER_FIT','build/sufficient-statistics/owner_fit.cpp'),cacheDir=cache,rebuild=FALSE)
fixture<-readRDS(Sys.getenv('STUDY_FIXTURE','build/sufficient-statistics/reconstructed-output.rds'))
Y<-fixture$stat;storage.mode(Y)<-'double';rows<-rownames(Y);chr<-as.character(fixture$chromosome)
raw<-list(Reactome=fixture$sets,GO=readRDS(file.path(Sys.getenv('STUDY_ANNOTATIONS'),'go.rds')))
# Fixed candidate pools in retained annotation order. No outcome/presence screen
# is used to choose these candidates. Every fold screens its training counts.
layers<-lapply(raw,function(s)lapply(s[seq_len(32)],function(x)intersect(unique(x),rows)))
sets<-unlist(lapply(names(layers),function(k){s<-layers[[k]];names(s)<-paste0(k,'::',names(s));s}),recursive=FALSE)
library(Matrix)
X<-sparseMatrix(i=match(unlist(sets,use.names=FALSE),rows),j=rep(seq_along(sets),lengths(sets)),x=1,
 dims=c(length(rows),length(sets)),dimnames=list(rows,names(sets)))
timed<-function(expr){start<-Sys.time();value<-force(expr);list(value=value,seconds=as.numeric(difftime(Sys.time(),start,units='secs')))}
moment_run<-timed(stat_chr_moments(X,Y,chr));moments<-moment_run$value
metrics<-data.frame();folds<-data.frame();predictions<-list()
checks<-data.frame(check=character(),max_abs_error=double())
near<-function(a,b,label){e<-max(abs(a-b));stopifnot(is.finite(e),e<1e-8*max(1,max(abs(b))));checks<<-rbind(checks,data.frame(check=label,max_abs_error=e))}
for(held in names(moments)) {
 start<-Sys.time();p<-stat_training(moments,held);training<-chr!=held;testing<-!training
 # Prove fold moments equal independently prepared training matrices.
 xd<-as.matrix(X[training,p$keep,drop=FALSE]);yd<-Y[training,,drop=FALSE]
 near(p$C,crossprod(scale(xd)),paste0('chr-',held,'-C'))
 near(p$S,crossprod(scale(xd),scale(yd)),paste0('chr-',held,'-S'))
 near(p$Q,crossprod(scale(yd)),paste0('chr-',held,'-Q'))
 if(held==names(moments)[1]) {
   changed<-Y;changed[testing,]<-changed[testing,]+100
   control<-stat_training(stat_chr_moments(X,changed,chr),held)
   stopifnot(identical(control,p))
 }
 prep_seconds<-as.numeric(difftime(Sys.time(),start,units='secs'))
 candidates<-colnames(p$C);present<-p$centers*p$n>5
 for(arm in c('Reactome','GO','combined')) {
   i<-which(present & if(arm=='combined')TRUE else startsWith(candidates,paste0(arm,'::')))
   if(!length(i))next
   C<-p$C[i,i,drop=FALSE];S<-p$S[i,,drop=FALSE]
   Z<-sweep(sweep(as.matrix(X[testing,p$keep,drop=FALSE])[,i,drop=FALSE],2,p$centers[i],'-'),2,p$scales[i],'/')
   group_names<-sub('::.*','',colnames(C));group_labels<-unique(group_names)
   group<-as.integer(match(group_names,group_labels))
   covariance<-lapply(group_labels,function(k)matrix(c(.02,.004,.004,.02),2,2));names(covariance)<-group_labels
   for(model in c('single-C','joint-C',if(arm=='combined')'joint-R')) {
     run<-timed({
       if(model=='single-C') {
         B<-vapply(seq_len(ncol(Y)),function(h){fit<-gbayes::blr(C,setNames(S[,h],rownames(C)),p$Q[h,h],p$n,
           method='bayesC',pi=.1,vb=.02,ve=1,updateB=FALSE,updateE=FALSE,updatePi=FALSE,
           nit=500,nburn=100,nchains=2,ncores=1,seed=20261224);as.vector(coef(fit))},numeric(nrow(C)))
         diag<-NA_real_
       } else {fit<-study_group_fit(C,S,p$Q,p$dimension,group,covariance,sweeps=500,burnin=100,bayesr=model=='joint-R');
         B<-fit$mean;diag<-fit$maximum_chain_pip_range}
       prediction<-sweep(sweep(Z%*%B,2,p$response_scales,'*'),2,p$response_centers,'+')
       list(prediction=prediction,pip_range=diag)
     })
     key<-paste(arm,model,sep='/');if(is.null(predictions[[key]]))predictions[[key]]<-matrix(NA_real_,nrow(Y),ncol(Y),dimnames=dimnames(Y))
     predictions[[key]][testing,]<-run$value$prediction
     folds<-rbind(folds,data.frame(chromosome=held,arm=arm,model=model,training_genes=p$n,testing_genes=sum(testing),
       features=length(i),traits=2,preparation_seconds=prep_seconds,fit_prediction_seconds=run$seconds,pip_range=run$value$pip_range))
   }
 }
 cat('Completed chromosome',held,'\n');flush.console()
}
baseline<-matrix(NA_real_,nrow(Y),ncol(Y),dimnames=dimnames(Y))
for(held in names(moments))baseline[chr==held,]<-matrix(colMeans(Y[chr!=held,,drop=FALSE]),sum(chr==held),ncol(Y),byrow=TRUE)
predictions[['training-mean/null']]<-baseline
for(key in names(predictions))for(h in 1:2){observed<-Y[,h];predicted<-predictions[[key]][,h];stopifnot(all(is.finite(predicted)))
 metrics<-rbind(metrics,data.frame(arm_model=key,trait=colnames(Y)[h],genes=length(observed),
   correlation=cor(observed,predicted),rmse=sqrt(mean((observed-predicted)^2)),
   calibration_slope=unname(coef(lm(observed~predicted))[2]),predicted_variance=var(predicted),observed_variance=var(observed)))}
metrics$delta_rmse_vs_training_mean<-metrics$rmse-metrics$rmse[match(paste('training-mean/null',metrics$trait),paste(metrics$arm_model,metrics$trait))]
write.csv(metrics,file.path(out,'heldout-metrics.csv'),row.names=FALSE);write.csv(folds,file.path(out,'folds.csv'),row.names=FALSE)
write.csv(checks,file.path(out,'heldout-checks.csv'),row.names=FALSE);saveRDS(predictions,file.path(out,'heldout-predictions.rds'))
write.csv(data.frame(stage='chromosome-raw-moments-once',seconds=moment_run$seconds),file.path(out,'preparation.csv'),row.names=FALSE)
# Known-truth complementary check: simulated independent binary features and
# Gaussian responses. No simulated row is described as biological validation.
set.seed(20261224);sim<-data.frame()
for(replicate in seq_len(20)) {
 n<-512;p<-12;t<-2;F<-scale(matrix(rbinom(n*p,1,.2),n,p));colnames(F)<-paste0('x',1:p)
 V<-matrix(c(.02,.004,.004,.02),2,2);truth<-matrix(rnorm(p*t),p,t)%*%chol(V)
 active<-matrix(rbinom(p*t,1,.1),p,t);truth<-truth*active
 Ysim<-F%*%truth+matrix(rnorm(n*t),n,t);Ysim<-scale(Ysim,center=TRUE,scale=FALSE);colnames(Ysim)<-c('S1','S2')
 C<-crossprod(F);S<-crossprod(F,Ysim);Q<-crossprod(Ysim)
 fit<-study_group_fit(C,S,Q,n-1L,rep(1L,p),list(simulated=V),sweeps=1000,burnin=200,seed=20261224+replicate*2)
 sd<-sqrt(fit$variance);covered<-abs(fit$mean-truth)<=1.96*sd
 sim<-rbind(sim,data.frame(replicate=replicate,coefficient_rmse=sqrt(mean((fit$mean-truth)^2)),
   moment_interval_coverage=mean(covered),active_pip=if(any(active))mean(fit$pip[active==1])else NA_real_,
   null_pip=mean(fit$pip[active==0]),maximum_chain_pip_range=fit$maximum_chain_pip_range))
}
write.csv(sim,file.path(out,'simulation-calibration.csv'),row.names=FALSE)
# Restricted patterns grow linearly; changing allowed states changes the prior.
# These derived/noisy traits are synthetic even though the feature geometry is real.
set.seed(20261225);manyY<-matrix(rnorm(nrow(Y)*32),nrow(Y),32)+Y[,1]%o%seq(.05,.4,length.out=32)
dimnames(manyY)<-list(rows,paste0('synthetic-',1:32))
small_layers<-lapply(layers,function(x)x[1:4])
common<-stat_prepare(small_layers,manyY,'hsa.0.0.1 gene-ID universe','Real annotations; synthetic 32-trait scaling probe')
scaling<-data.frame()
for(t in c(8,16,32)) {
 z<-stat_subset(common,traits=common$traits[seq_len(t)]);v<-diag(.02,t);covariances<-list(Reactome=v,GO=v)
 run<-timed(study_group_fit(z$C,z$S,z$Q,z$dimension,rep(1:2,each=4),covariances,sweeps=50,burnin=10,restricted=TRUE))
 scaling<-rbind(scaling,data.frame(features=nrow(z$C),traits=t,patterns=run$value$patterns,
  fit_seconds=run$seconds,maximum_chain_pip_range=run$value$maximum_chain_pip_range))
}
write.csv(scaling,file.path(out,'restricted-scaling.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
write.csv(data.frame(workflow_seconds=as.numeric(difftime(Sys.time(),workflow_start,units='secs')),
 peak_working_set_bytes=.Call('study_memory'),moment_cache_bytes=as.numeric(object.size(moments))),file.path(out,'resources.csv'),row.names=FALSE)
print(metrics);print(colMeans(sim[,-1],na.rm=TRUE));print(scaling)

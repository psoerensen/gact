# Run through bootstrap.R; all paths may be overridden for a retained study.
out<-Sys.getenv('STUDY_CHECK_OUTPUT','build/sufficient-statistics/commit-review')
if(dir.exists(out))stop('Refusing existing check output')
dir.create(out,recursive=TRUE)
Rcpp::sourceCpp(Sys.getenv('STUDY_OWNER_FIT','../gact/development/sufficient-statistics/owner_fit.cpp'),cacheDir=cache,rebuild=FALSE)
checks<-data.frame(check=character(),max_abs_error=double())
pass<-function(label,error=0){checks<<-rbind(checks,data.frame(check=label,max_abs_error=error))}
rejects<-function(label,call){stopifnot(inherits(try(force(call),silent=TRUE),'try-error'));pass(label)}
features<-c('feature-a','feature-b');traits<-c('trait-a','trait-b')
C<-matrix(c(7,1,1,7),2,2,dimnames=list(features,features))
S<-matrix(c(1,.2,-.3,1.4),2,2,dimnames=list(features,traits))
Q<-diag(7,2);dimnames(Q)<-list(traits,traits);groups<-c(1L,1L);covariance<-list(layer=diag(.02,2))
fit<-function(C=C0,S=S0,Q=Q0,...)study_group_fit(C,S,Q,7,groups,covariance,sweeps=20,burnin=5,...)
C0<-C;S0<-S;Q0<-Q
valid<-fit();stopifnot(all(is.finite(valid$mean)),identical(dimnames(valid$mean),list(features,traits)));pass('valid-labelled-fit')
bad<-S;rownames(bad)<-rev(features);rejects('reject-reordered-score-axis',fit(S=bad))
bad<-C;colnames(bad)<-rev(features);rejects('reject-reordered-Gram-axis',fit(C=bad))
bad<-Q;colnames(bad)<-rev(traits);rejects('reject-reordered-scatter-axis',fit(Q=bad))
bad<-S;dimnames(bad)<-NULL;rejects('reject-unlabelled-score',fit(S=bad))
bad<-Q;bad[1,2]<-NA_real_;rejects('reject-nonfinite-scatter',fit(Q=bad))
rejects('reject-negative-sweeps',study_group_fit(C,S,Q,7,groups,covariance,sweeps=-1))
rejects('reject-negative-burnin',study_group_fit(C,S,Q,7,groups,covariance,burnin=-1))
rejects('reject-negative-seed',fit(seed=-1))
rejects('reject-invalid-dimension',study_group_fit(C,S,Q,Inf,groups,covariance))
stopifnot(all(is.finite(fit(seed=.Machine$integer.max)$mean)));pass('largest-R-integer-seed')
F<-chol(C);colnames(F)<-features;score<-S[,1];coordinates<-as.vector(solve(t(F),score))
factor<-study_factor_fit(C,F,coordinates,score)
error<-max(abs(factor$dense_mean-factor$factor_mean));stopifnot(error<1e-8);pass('factor-dense-means',error)
error<-max(abs(factor$dense_pip-factor$factor_pip));stopifnot(error<1e-8);pass('factor-dense-PIPs',error)
bad<-F;colnames(bad)<-rev(features);rejects('reject-reordered-factor-axis',study_factor_fit(C,bad,coordinates,score))
rejects('reject-factor-shape',study_factor_fit(C,F[,1,drop=FALSE],coordinates,score))
# Reuse the retained measured fixture without overwriting its original evidence.
retained<-Sys.getenv('STUDY_REUSE_OUTPUT','build/sufficient-statistics/receiving-reuse')
x<-readRDS(file.path(retained,'prepared-study.rds'));old<-readRDS(file.path(retained,'group-fits.rds'))[['C-fixed']]
covariance<-lapply(seq_along(x$layers),function(i)matrix(c(.02,.004,.004,.01)*i,2,2));names(covariance)<-names(x$layers)
reference<-study_group_fit(crossprod(scale(x$X)),crossprod(scale(x$X),scale(x$Y)),crossprod(scale(x$Y)),
 nrow(x$Y)-1L,as.integer(rep(seq_along(x$layers),lengths(x$layers))),covariance,sweeps=500,burnin=100)
for(name in c('mean','variance','pip')){error<-max(abs(reference[[name]]-old[[name]]));stopifnot(error<1e-8);pass(paste0('retained-group-',name),error)}
write.csv(checks,file.path(out,'checks.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'session.txt'))
print(checks)

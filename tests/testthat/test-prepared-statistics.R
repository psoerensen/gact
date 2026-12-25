fixture_statistics <- function() {
  set.seed(412)
  n<-60L;rows<-paste0("g",seq_len(n));features<-paste0("f",1:8)
  x<-matrix(rbinom(n*8,1,.2),n,8,dimnames=list(rows,features))
  y<-matrix(rnorm(n*3),n,3,dimnames=list(rows,paste0("t",1:3)))
  w<-cbind(intercept=1,age=seq(-1,1,length.out=n));rownames(w)<-rows
  list(layers=list(binary=Matrix::Matrix(x[,1:5],sparse=TRUE),weighted=x[,6:8]*.3),Y=y,W=w,X=x)
}
test_that("normal sparse design route retains the best maintained CSC implementation", {
  local_mocked_bindings(getFeatureSets=function(...)list(a=c("g1","g2"),b=c("g2","g3","g3")),.package="gact")
  x<-designMatrixDB(list(),feature="reactome",rowFeatureID=paste0("g",1:4),format="sparse")
  expect_s4_class(x,"dgCMatrix")
  expect_equal(as.matrix(x),matrix(c(1,1,0,0,0,1,1,0),4,2,dimnames=list(paste0("g",1:4),c("a","b"))))
  expect_error(designMatrixDB(list(),feature="x",scale=TRUE,format="sparse"),"implicit")
})
test_that("C/S/Q agrees with explicit nuisance projection including cross layers", {
  skip_if_not_installed("Matrix")
  f<-fixture_statistics();f$Y[2,2]<-NA_real_;mask<-rep(TRUE,60);mask[9]<-FALSE
  z<-prepareStatistics(f$layers,f$Y,"GRCh38","seed-412",W=f$W,mask=mask)
  keep<-mask&rowSums(!is.finite(f$Y))==0
  x<-do.call(cbind,lapply(f$layers,function(x)as.matrix(x)[keep,,drop=FALSE]));y<-f$Y[keep,,drop=FALSE]
  q<-qr(f$W[keep,]);a<-qr.resid(q,x);b<-qr.resid(q,y);d<-nrow(y)-2
  sx<-sqrt(colSums(a*a)/d);sy<-sqrt(colSums(b*b)/d)
  expect_equal(unname(z$C),unname(crossprod(a)/outer(sx,sx)),tolerance=1e-10)
  expect_equal(unname(z$S),unname(crossprod(a,b)/outer(sx,sy)),tolerance=1e-10)
  expect_equal(unname(z$Q),unname(crossprod(b)/outer(sy,sy)),tolerance=1e-10)
  expect_equal(z$dimension,56)
  expect_identical(z$metadata$mask,keep)
  expect_error(prepareStatistics(f$layers,f$Y,"x","x",memory_mb=.001),"exceeds")
  plan<-planStatistics(f$layers,f$Y,workers=2);expect_true(plan$admitted)
  expect_gt(plan$estimated_managed_peak_bytes,planStatistics(f$layers,f$Y)$estimated_managed_peak_bytes)
})
test_that("atomic caches verify reuse, concurrent exclusion and explicit interrupted recovery", {
  f<-fixture_statistics();cache<-tempfile();dir.create(cache);on.exit(unlink(cache,recursive=TRUE))
  prepare<-function()prepareStatistics(f$layers,f$Y,"GRCh38","seed-412",W=f$W,cache_dir=cache)
  a<-prepare();b<-prepare();expect_false(a$execution$cache_hit);expect_true(b$execution$cache_hit);expect_equal(a$C,b$C)
  standalone<-readStatistics(cache,a$identity);expect_equal(standalone$C,a$C);expect_true(standalone$execution$cache_hit)
  expect_error(readStatistics(cache,a$identity,memory_mb=.001),"exceeds")
  lock<-file.path(cache,paste0(a$identity,".lock"));published<-file.path(cache,a$identity)
  retained<-paste0(published,".retained");expect_true(file.rename(published,retained));dir.create(lock)
  owner<-list(pid=123,host="stopped-test",started="fixture",key=a$identity);saveRDS(owner,file.path(lock,"owner.rds"))
  expect_error(prepare(),"locked");expect_length(inspectStatisticsCache(cache),1)
  expect_error(recoverStatisticsCache(cache,a$identity,owner),"confirmation")
  expect_error(recoverStatisticsCache(cache,a$identity,list(),TRUE),"owner changed")
  preserved<-recoverStatisticsCache(cache,a$identity,owner,TRUE);expect_true(dir.exists(preserved))
  c<-prepare();expect_equal(c$C,a$C);expect_false(c$execution$cache_hit)
  payload<-file.path(published,"statistics.rds");bad<-readRDS(payload);bad$C[1,1]<-123;saveRDS(bad,payload)
  expect_error(prepare(),"integrity")
  f$Y[1,1]<-f$Y[1,1]+.1;d<-prepare();expect_false(d$execution$cache_hit);expect_false(identical(d$identity,a$identity))
})
test_that("trait and layer additions retain old C and match full preparation", {
  f<-fixture_statistics();old<-lapply(f$layers,function(x)x[,1:2,drop=FALSE])
  a<-prepareStatistics(old,f$Y[,1:2],"GRCh38","seed-412",W=f$W)
  b<-appendStatisticsTraits(a,old,f$Y[,1:2],f$Y[,3,drop=FALSE],"GRCh38","seed-412",W=f$W)
  reference<-prepareStatistics(old,f$Y,"GRCh38","seed-412",W=f$W)
  expect_identical(b$C,a$C);expect_true(b$execution$reused_C)
  for(k in c("C","S","Q"))expect_equal(b[[k]],reference[[k]],tolerance=1e-10)
  extra<-list(extra=f$layers$weighted[,3,drop=FALSE])
  c<-appendStatisticsLayers(b,old,extra,f$Y,"GRCh38","seed-412",W=f$W)
  full<-prepareStatistics(c(old,extra),f$Y,"GRCh38","seed-412",W=f$W)
  for(k in c("C","S","Q"))expect_equal(c[[k]],full[[k]],tolerance=1e-10)
  expect_identical(c$identity,full$identity)
  sub<-subsetStatistics(c,rev(c$features[1:2]),rev(c$traits[1:2]))
  expect_identical(sub$C,c$C[rev(1:2),rev(1:2)]);expect_equal(sub$S,c$S[rev(1:2),rev(1:2)])
  expect_error(subsetStatistics(c,rep(c$features[1],2)),"repeated")
  changed<-f$W;changed[1,2]<-changed[1,2]+1
  expect_error(appendStatisticsTraits(a,old,f$Y[,1:2],f$Y[,3,drop=FALSE],"GRCh38","seed-412",W=changed),"nuisance")
})

test_that("eligible direct gsea preparation reuses raw multivariate moments", {
  skip_if_not_installed("gsea")
  f<-fixture_statistics();layers<-list(binary=f$layers$binary)
  a<-prepareStatistics(layers,f$Y,"GRCh38","seed412",route="gsea")
  b<-prepareStatistics(layers,f$Y,"GRCh38","seed412",route="Matrix")
  for(key in c("C","S","Q"))expect_equal(a[[key]],b[[key]],tolerance=1e-10)
  expect_match(a$execution$backend,"gsea::set_cross_products")
  first<-prepareStatistics(layers,f$Y[,1:2],"GRCh38","seed412",route="gsea")
  extended<-appendStatisticsTraits(first,layers,f$Y[,1:2],f$Y[,3,drop=FALSE],"GRCh38","seed412")
  expect_equal(extended$S,a$S,tolerance=1e-10);expect_equal(extended$Q,a$Q,tolerance=1e-10)
  expect_error(prepareStatistics(layers,f$Y,"GRCh38","seed412",W=f$W,route="gsea"),"intercept")
  expect_error(prepareStatistics(f$layers,f$Y,"GRCh38","seed412",route="gsea"),"binary")
})

test_that("incremental traits preserve an explicitly excluded observation mask", {
  f<-fixture_statistics();keep<-rep(TRUE,nrow(f$Y));keep[1:2]<-FALSE
  routes<-"Matrix"
  if(requireNamespace("gbayes",quietly=TRUE)&&"sparse_cross_products"%in%getNamespaceExports("gbayes"))
    routes<-c(routes,"direct")
  for(route in routes) {
    a<-prepareStatistics(f$layers,f$Y[,1:2],"GRCh38","seed-412",W=f$W,mask=keep,route=route)
    extra<-f$Y[,3,drop=FALSE];extra[!keep,1]<-NA_real_
    b<-appendStatisticsTraits(a,f$layers,f$Y[,1:2],extra,"GRCh38","seed-412",W=f$W)
    full<-prepareStatistics(f$layers,cbind(f$Y[,1:2],extra),"GRCh38","seed-412",W=f$W,mask=keep,route=route)
    expect_identical(unname(b$metadata$mask),keep)
    expect_equal(b$S,full$S,tolerance=1e-10);expect_equal(b$Q,full$Q,tolerance=1e-10)
    extra[which(keep)[1],1]<-NA_real_
    expect_error(appendStatisticsTraits(a,f$layers,f$Y[,1:2],extra,"GRCh38","seed-412",W=f$W),"complete mask")
  }
})

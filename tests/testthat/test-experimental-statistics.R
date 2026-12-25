test_that("experimental factor fits reuse installed common-row statistics",{
  skip_if_not_installed("gbayes")
  skip_if_not("gbayes_statistics" %in% getNamespaceExports("gbayes"))
  set.seed(431)
  rows<-paste0("r",1:32)
  x<-matrix(rbinom(96,1,.4),32,3,dimnames=list(rows,letters[1:3]))
  y<-matrix(rnorm(64),32,2,dimnames=list(rows,c("one","two")))
  s<-prepareStatistics(list(L=x),y,"build","fixture",route="Matrix")
  V<-diag(2)
  dimnames(V)<-list(s$traits,s$traits)
  prior<-list(factor_ids="one")
  control<-list(draws=25,burnin=8,seed=12)
  owner<-getExportedValue("gbayes","gbayes_statistics")
  for(method in c("sparse_factors","learned_factors","conditional_activity")){
    if(method=="conditional_activity")prior<-list(inclusion=c(one=.1,two=.2),variance=c(one=.2,two=.1))
    z<-fitStatistics(s,method,V=V,prior=prior,control=control)
    ref<-owner(s$C,s$S,s$Q,V,s$dimension,s$identity,method,prior,control)
    expect_identical(z$mean,ref$mean)
    expect_identical(z$provenance$gact$statistics_identity,s$identity)
  }
  expect_error(fitStatistics(s,method,V=V,prior=prior,control=list(memory_limit_bytes=1000)),"admission")
  bad<-s
  bad$metadata$covariance<-"unverified"
  expect_error(fitStatistics(bad,method,V=V,prior=prior),"dense exact")
  s$Q<-NULL
  expect_error(fitStatistics(s,method,V=V,prior=prior),"dense exact")
})

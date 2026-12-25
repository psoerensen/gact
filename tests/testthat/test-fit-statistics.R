test_that("gact fitting delegates scalar and joint statistics to ordinary owner interfaces", {
  skip_if_not_installed("gbayes")
  set.seed(19);rows<-paste0("r",1:50)
  x<-matrix(rbinom(200,1,.3),50,4,dimnames=list(rows,paste0("f",1:4)))
  y<-matrix(rnorm(100),50,2,dimnames=list(rows,c("a","b")))
  object<-prepareStatistics(list(binary=x),y,"GRCh38","seed19")
  controls<-list(retainDiagnostics=FALSE)
  for(joint in c(FALSE,TRUE)) {
    z<-if(joint)object else subsetStatistics(object,traits="a")
    fit<-fitStatistics(z,method="bayesC",nit=30,nburn=10,nchains=1,ncores=1,seed=72,
      vb=if(joint)matrix(c(.01,0,0,.01),2,2,dimnames=list(z$traits,z$traits)) else .01,ve=if(joint)matrix(c(1,0,0,1),2,2,dimnames=list(z$traits,z$traits)) else 1,pi=if(joint)rep(.25,4) else .2,updateB=FALSE,updateE=FALSE,updatePi=FALSE,control=controls)
    expected<-if(joint)gbayes::mblr else gbayes::blr
    oracle<-expected(XX=z$C,Xy=if(joint)z$S else stats::setNames(as.vector(z$S),z$features),
      yy=if(joint)z$Q else as.double(z$Q),n=z$n,method="bayesC",nit=30,nburn=10,nchains=1,ncores=1,
      seed=72,vb=if(joint)matrix(c(.01,0,0,.01),2,2,dimnames=list(z$traits,z$traits)) else .01,ve=if(joint)matrix(c(1,0,0,1),2,2,dimnames=list(z$traits,z$traits)) else 1,pi=if(joint)rep(.25,4) else .2,updateB=FALSE,updateE=FALSE,updatePi=FALSE,
      coding=list(preprocessing="residualized"),control=c(controls,list(likelihoodDimension=z$dimension,memoryLimit=100*1024^2)))
    expect_equal(stats::coef(fit),stats::coef(oracle),tolerance=1e-12)
    expect_identical(fit$provenance$gact$statistics_identity,z$identity)
  }
  expect_error(fitStatistics(object,control=list(likelihoodDimension=50)),"dimension")
  expect_error(fitStatistics(object,memory_mb=.001),"workspace")
})

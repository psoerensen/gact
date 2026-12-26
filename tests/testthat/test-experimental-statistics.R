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
  for(method in c("sparse_factors","learned_factors","conditional_activity","covariance_mcmc")){
    if(method=="covariance_mcmc")prior<-list(covariance=list(null=V*0,slab=V*.02),weights=c(null=.7,slab=.3))
    if(method=="conditional_activity")prior<-list(inclusion=c(one=.1,two=.2),variance=c(one=.2,two=.1))
    z<-fitStatistics(s,method,V=V,prior=prior,control=control)
    ref<-owner(s$C,s$S,s$Q,V,s$dimension,s$identity,method,prior,control)
    expect_identical(z$mean,ref$mean)
    expect_identical(z$provenance$gact$statistics_identity,s$identity)
  }
  expect_error(fitStatistics(s,method,V=V,prior=prior,control=list(memory_limit_bytes=1000)),"admission")
  bad<-s
  bad$metadata$covariance<-"unverified"
  expect_error(fitStatistics(bad,method,V=V,prior=prior),"exact common-row")
  s$Q<-NULL
  # A separate response scatter is mandatory even with fixed residual covariance.
  expect_error(fitStatistics(s,method,V=V,prior=prior),"exact common-row")
})

test_that("gact samplers reuse owner operators without changing the model",{
  skip_if_not_installed("gbayes")
  skip_if_not("gbayes_statistics" %in% getNamespaceExports("gbayes"))
  set.seed(431)
  rows<-paste0("r",1:32)
  x<-matrix(rbinom(96,1,.4),32,3,dimnames=list(rows,letters[1:3]))
  y<-matrix(rnorm(64),32,2,dimnames=list(rows,c("one","two")))
  V<-diag(2)
  dimnames(V)<-list(colnames(y),colnames(y))
  fit<-function(route){
    z<-prepareStatistics(list(L=x),y,"build","fixture",route=route)
    fitStatistics(z,"sparse_factors",V=V,prior=list(factor_ids="g"),
                  control=list(seed=45,burnin=12,draws=40))
  }
  ref<-fit("Matrix")
  for(route in c("direct","factor")){
    z<-fit(route)
    expect_equal(z$mean,ref$mean,tolerance=1e-9)
    expect_identical(z$direct_activity,ref$direct_activity)
    expect_match(z$provenance$gact$inference_backend,route)
  }
})

test_that("joint annotation selection respects the prepared marker axis",{
  skip_if_not_installed("gbayes")
  skip_if_not("gbayes_statistics" %in% getNamespaceExports("gbayes"))
  owner <- getExportedValue("gbayes","gbayes_statistics")
  skip_if_not(any(grepl("annotation_selection",deparse(body(owner)),fixed=TRUE)))
  set.seed(154)
  x <- matrix(rbinom(120,1,.4),40,3,dimnames=list(paste0("r",1:40),letters[1:3]))
  y <- matrix(rnorm(80),40,2,dimnames=list(rownames(x),c("u","v")))
  V <- diag(2)
  dimnames(V) <- list(colnames(y),colnames(y))
  fit <- function(route){
    s <- prepareStatistics(list(L=Matrix::Matrix(x,sparse=TRUE)),y,"GRCh38","fixture",route=route)
    prior <- list(offset=c(u=-1,v=-1),variance=c(u=.2,v=.1),
      members=list(group=rownames(s$S)[1:2]),
      loadings=matrix(1,2,1,dimnames=list(s$traits,"shared")),
      rho=matrix(.3,1,1,dimnames=list("group","shared")))
    ctl <- list(seed=918,burnin=50,draws=150)
    z <- fitStatistics(s,"annotation_selection",V=V,prior=prior,control=ctl)
    ref <- owner(s$C,s$S,s$Q,V,s$dimension,s$identity,"annotation_selection",prior,ctl)
    expect_identical(z$annotation_pip,ref$annotation_pip)
    expect_identical(z$provenance$gact$statistics_identity,s$identity)
    z
  }
  d <- fit("Matrix")
  for(route in c("direct","factor")){
    z <- fit(route)
    expect_equal(z$mean,d$mean,tolerance=1e-9)
    expect_identical(z$annotation_pip,d$annotation_pip)
  }
})

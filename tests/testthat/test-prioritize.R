test_that("regional models use the installed posterior and preserve held axes",{
  skip_if_not_installed("gbayes")
  ids <- paste0("r",1:16)
  x <- matrix(sin(1:32),16,2,dimnames=list(ids,c("a","b")))
  C <- diag(16);dimnames(C) <- list(ids,ids)
  V <- diag(2);dimnames(V) <- list(colnames(x),colnames(x))
  sets <- list(first=ids[c(1:6,10,14)],second=ids[4:16])
  train <- 1:9;test <- 10:16
  z <- list(scores=x[train,],ld=C[train,train],sets=sets,provenance="example",
    held=list(scores=x[test,],ld=C[test,test]),V=V,draws=20,burnin=5,seed=8)
  for(method in c("adaptive","markerC_annotationC","markerR_annotationC",
                 "markerC_annotationR","markerR_annotationR")){
    z$method <- method
    fit <- do.call(prioritizeGWAS,z)
    expect_identical(dimnames(fit$held$pip),dimnames(x[test,]))
    expect_true(all(fit$held$pip>=0&fit$held$pip<=1))
    expect_equal(fit$ranking$a$sets[["first"]],max(fit$held$pip[c("r10","r14"),"a"]))
    if(method!="adaptive")expect_identical(rownames(fit$fit$annotation_pip),names(sets))
  }
  z$learn <- TRUE
  for(mode in c("mean","moment","draw")){
    z$integration <- mode
    fit <- do.call(prioritizeGWAS,z)
    expect_equal(length(fit$fit$posterior$marker_draws),20)
    expect_true(all(fit$held$variance>=-1e-10))
    expect_identical(fit$held$pip,do.call(prioritizeGWAS,z)$held$pip)
  }
  z$held$scores[1,1] <- 9
  expect_identical(fit$fit$pip,do.call(prioritizeGWAS,z)$fit$pip)
  z$held <- list(scores=x[train,],ld=C[train,train])
  expect_error(do.call(prioritizeGWAS,z),"overlap")
})

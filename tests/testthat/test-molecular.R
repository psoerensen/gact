test_that("signed values require observed evidence and compatible allele axes",{
  ga <- list(assembly="GRCh38",rsids=paste0("rs",1:6))
  m <- data.frame(marker=ga$rsids,ea="A",nea="C")
  e <- data.frame(id=c("liver","heart"),phenotype="g",tissue=c("liver","heart"),
    assay="RNA",study="s",cohort="c",ancestry="EUR",units="log",sampling="unknown",
    reporting="selected",donors="unknown")
  x <- data.frame(marker=m$marker[1:5],id="liver",ea="C",nea="A",
    state=c("observed","observed","missing","omitted","untested"),
    beta=c(.4,0,NA,NA,NA),se=c(.2,.3,NA,NA,NA),z=c(2,0,NA,NA,NA),
    n=c(90,NA,NA,NA,NA),af=c(.1,1,NA,NA,NA))
  write <- function(x,path=tempfile())prepareMolecularDB(ga,"t",path,m[6:1,],e,x,"test")
  path <- tempfile()
  a <- write(x,path)$molecular$t
  v <- readMolecularDB(a,6:1,2:1)
  expect_identical(v$state[,2][[1]],"unknown")
  expect_equal(unname(v$state[,2]),c("unknown",rev(x$state)))
  expect_true(all(is.na(v$beta[,1])))
  expect_equal(unname(v$beta[,2]),c(rep(NA_real_,4),0,-.4))
  expect_equal(v$se[[12]],.2)
  expect_equal(v$af[[12]],.9)
  expect_equal(v$z[[12]],-2)
  expect_true(is.na(v$n[[11]]))
  expect_identical(readMolecularDB(registerMolecularDB(ga,path)$molecular$t,6:1,2:1),v)
  for(bad in list(0,7,1.1,c(1,1),NA_integer_))expect_error(readMolecularDB(a,bad,1))
  expect_error(readMolecularDB(a,1,1,memory_mb=1e-8))
  expect_error(write(rbind(x,x)))
  expect_error(write(transform(x,ea="T")))
  expect_error(write(transform(x,se=-se)))
  expect_error(write(transform(x,state="unknown")))
  expect_error(molecularInfo(unserialize(serialize(a,NULL))))
  writeBin(as.raw(0),file.path(path,"beta","x"))
  expect_error(molecularInfo(a))
  expect_error(registerMolecularDB(ga,path))
})

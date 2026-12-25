test_that("partition holdouts recompute all transformations from training observations only", {
  set.seed(7);n<-80;rows<-paste0("r",1:n);x<-matrix(rbinom(n*5,1,.4),n,5,dimnames=list(rows,paste0("f",1:5)))
  y<-matrix(rnorm(n*2),n,2,dimnames=list(rows,c("a","b")));w<-cbind(intercept=1,age=seq(-2,2,length.out=n));rownames(w)<-rows
  chromosome<-rep(as.character(1:4),each=20)
  partitions<-partitionStatistics(list(binary=x),y,chromosome,"GRCh38","seed7",W=w)
  for(chr in as.character(1:4)) {
    a<-trainingStatistics(partitions,chr);at<-chromosome!=chr
    b<-prepareStatistics(list(binary=x[at,,drop=FALSE]),y[at,,drop=FALSE],"GRCh38","seed7",W=w[at,,drop=FALSE])
    for(key in c("C","S","Q"))expect_equal(a[[key]],b[[key]],tolerance=1e-10)
    expect_identical(a$rows,rows[at]);expect_equal(a$dimension,58)
  }
  expect_error(trainingStatistics(partitions,"5"),"Unknown")
  expect_error(partitionStatistics(list(binary=x),y,chromosome,"x","x",memory_mb=.001),"exceed")
  altered<-y;altered[chromosome=="1",]<-altered[chromosome=="1",]*1e5
  altered_parts<-partitionStatistics(list(binary=x),altered,chromosome,"GRCh38","altered",W=w)
  expect_equal(trainingStatistics(altered_parts,"1")$C,trainingStatistics(partitions,"1")$C)
  expect_equal(trainingStatistics(altered_parts,"1")$S,trainingStatistics(partitions,"1")$S)
})

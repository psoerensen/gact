test_that("marker memberships preserve axes, coverage and logical identity",{
  d <- tempfile()
  dir.create(d)
  ids <- paste0("rs",1:132)
  ga <- list(assembly="GRCh38",rsids=ids,dirs=c(gsets=d))
  sets <- list(first=c("rs132","rs1","rs1"),empty=character(),third=c("rs65","rs1"))
  saveRDS(sets,file.path(d,"go2rsids.rds"))
  expected <- matrix(c(1,0,1,0,0,0,0,1,1),3)
  identity <- NULL
  for(storage in c("unit","csc","packed"))for(orientation in c("entity","feature")){
    path <- tempfile()
    a <- prepareMembershipDB(ga,"GO",path,covered=c(1:130,132),provenance="test",
                             storage=storage,orientation=orientation)$memberships$GO
    if(is.null(identity))identity <- a$meta$identity
    expect_identical(a$meta$identity,identity)
    actual <- readMembershipDB(a,c(132,65,1),1:3)
    expect_equal(unname(as.matrix(actual)),expected)
    expect_equal(sum(readMembershipDB(a,2,3:1)),0)
    for(bad in list(0,NA,131,133,1.5,c(1,1)))expect_error(readMembershipDB(a,bad,1))
    expect_error(readMembershipDB(a,1,c(1,1)))
    expect_error(readMembershipDB(a,1,4))
    expect_error(readMembershipDB(a,1,1,memory_mb=1e-8))
    expect_error(registerMembershipDB(within(ga,rsids <- rev(rsids)),path))
    expect_error(membershipInfo(unserialize(serialize(a,NULL))))
    writeBin(as.raw(0),a$stamp$paths[1])
    expect_error(registerMembershipDB(ga,path))
    expect_error(readMembershipDB(a,1,1))
  }
})
test_that("quantitative annotated entities round-trip without rounding",{
  a <- Matrix::sparseMatrix(i=c(1,3),j=c(2,1),x=c(-pi,2.1),
    dimnames=list(letters[1:3],c("x","y")))
  ga <- list(assembly="GRCh38")
  make <- function(storage)prepareMembershipDB(ga,"layer",tempfile(),letters[1:3],
    1:3,"test",storage,"entity",a,axis="entity")$memberships$layer
  expect_error(make("packed"))
  expect_identical(as.matrix(readMembershipDB(make("csc"),3:1,2:1)),as.matrix(a[3:1,2:1]))
})

test_that("GTEx resolution requires a consistent assembly and an explicit policy", {
  expect_error(downloadDB(list(assembly="GRCh37"),"gtex",release="v10"), "GRCh38")
  expect_error(downloadDB(list(assembly="GRCh38"),"gtex",release="v7"), "GRCh38")
  expect_error(downloadDB(list(assembly="GRCh38",dbdir=tempdir()),"gtex",
                          resources="allpairs"))
  x <- gact:::.gtex_map(c("G1.1","G2.1","G2.2","G3.2","G4.3","G4.3_PAR_Y"),
                        c("G1","G2","G3.2"))
  expect_identical(x$status,c("stable","ambiguous","ambiguous","exact","unmatched","unmatched"))
  expect_identical(x$position,c(1L,NA_integer_,NA_integer_,3L,NA_integer_,NA_integer_))
})

test_that("forward lookup preserves unsupported and conflicting GTEx records", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root,recursive=TRUE))
  paths <- file.path(root,c("markers.txt.gz","cpra.txt.gz"))
  data.table::fwrite(data.frame(rsids=c("rs1","rs2"),chr=1,pos=1:2,ea="A",nea="G",eaf=.3),paths[1])
  data.table::fwrite(data.frame(cpra=c("1_1_A_G","1_2_A_G")),paths[2])
  index <- gact:::.gact_cached_gwas_index(paths,gact:::.gact_gwas_stamp(paths),root,TRUE)
  file <- file.path(root,"reference.gz")
  ids <- c("chr1_1_G_A_b38","chr1_2_A_G_b38","chr1_3_C_T_b38","chr1_4_CA_C_b38")
  data.table::fwrite(data.frame(variant_id=ids,chr="chr1",pos=1:4,ref=c("G","A","C","CA"),
    alt=c("A","G","T","C"),num_alt=1,rs="rs1",old="."),file,sep="\t")
  table <- .Call(gact:::C_gact_variant_table,index,file,root)
  expect_identical(.Call(gact:::C_gact_variant_rows,table,ids,1L),c(1L,-3L,-1L,-4L))
  expect_identical(.Call(gact:::C_gact_variant_rows,table,character(),1L),c(1L,1L,0L,1L,1L))
  expect_error(.Call(gact:::C_gact_variant_rows,table,"absent",1L),"missing")
})

test_that("decimal recovery uses ingestion precision", {
  x <- .Call(gact:::C_gact_gwas_decimal,c("2.877e-03","-0.1","",NA_character_))
  # Nearest binary64 to 2877/10^6. R's decimal literal can differ by one ulp.
  expect_identical(x[1:2],c(0x1.791819d2391d5p-9,-.1))
  expect_true(all(is.na(x[3:4])))
  expect_error(.Call(gact:::C_gact_gwas_decimal,"nonsense"),"invalid")
})

test_that("study supplements keep their own masks and ordered columns", {
  root <- tempfile()
  on.exit(unlink(root,recursive=TRUE))
  d <- file.path(root,"science","v1")
  dir.create(d,recursive=TRUE)
  ids <- c("GWAS1","GWAS2","GWAS3")
  matrix <- file.path(root,"matrix")
  dir.create(matrix)
  writeLines(c("study_id","GWAS1","GWAS2","GWAS3"),file.path(matrix,"studies.tsv"))
  writeLines(c("rsids","a","b"),file.path(matrix,"markers.tsv"))
  hash <- gact:::.packed_ld_hash
  digest <- stats::setNames(strrep("a",64),file.path(matrix,"z.f64.bin"))
  ga <- list(dbdir=root,research=list(studies=data.frame(study_id=ids)),
    rsids=c("a","b"),dirs=c(matrix=matrix),aligned_sources=digest)
  data.table::fwrite(data.frame(markers_sha256=hash(file.path(matrix,"markers.tsv")),
    studies_sha256=hash(file.path(matrix,"studies.tsv")),z_sha256=unname(digest)),
    file.path(d,"axis.tsv"),sep="\t")
  data.table::fwrite(data.frame(study_id=ids[c(3,1)],field="beta",column=1:2,
    observed=c(2,1),missing=c(0,1)),file.path(d,"fields.tsv"),sep="\t")
  f <- file.path(d,"beta.f64.bin")
  writeBin(c(1,-2,NA_real_,0),f,endian="little")
  files <- list.files(d)
  data.table::fwrite(data.frame(file=files,sha256=vapply(file.path(d,files),hash,"")),
    file.path(d,"checksums.tsv"),sep="\t")
  writeLines(hash(file.path(d,"checksums.tsv")),file.path(d,"seal"))
  x <- openMarkerStat(ga,field="beta")
  z <- readMarkerStat(x,rows=2:1,studyID=c("GWAS1","GWAS3"))
  expect_identical(as.numeric(z),c(0,NA_real_,-2,1))
  expect_identical(attr(z,"field"),"beta")
  expect_error(readMarkerStat(x,1,"GWAS2"),"Unknown")
  closeMarkerStat(x)
  expect_error(openMarkerStat(ga,field="n"),"Unknown")
  writeBin(rep(1,4),f,endian="little")
  expect_error(openMarkerStat(ga,field="beta"),"changed")
})

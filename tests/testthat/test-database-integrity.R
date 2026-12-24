test_that("legacy descriptors reopen and report core and optional resources separately", {
  root <- tempfile("gact-db-fixture-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  ga <- suppressWarnings(createDB("hsa.0.0.1", root))
  ga$dirs <- ga$dirs[!names(ga$dirs) %in% c("results", "reference")]
  descriptor <- file.path(ga$dbdir, "GAlist_hsa.0.0.1.rds")
  saveRDS(ga, descriptor)
  missing <- validateDB(descriptor)
  expect_false(missing$ok)
  expect_identical(missing$build, "GRCh37")
  expect_setequal(missing$issues$component[missing$issues$severity == "error"], "marker")
  expect_setequal(missing$issues$component[missing$issues$severity == "info"], c("results", "reference"))

  ga$rsids <- "rs1"
  markers <- data.frame(rsids = "rs1", chr = 1L, pos = 10L, ea = "A", nea = "G", eaf = .2)
  data.table::fwrite(markers, file.path(ga$dirs[["marker"]], "markers.txt.gz"))
  data.table::fwrite(data.frame(cpra = "1_10_A_G"), file.path(ga$dirs[["marker"]], "cpra.txt.gz"))
  saveRDS(ga, descriptor)
  expect_true(validateDB(descriptor)$ok)
  expect_error(gact:::.gact_catalog_build(within(ga, assembly <- "GRCh38")), "consistent GRCh37")
})

test_that("published study collections stage complete files and protect existing inventories", {
  root <- tempfile("gact-db-fixture-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  ga <- createDB("hsa.GRCh37.0.0.1", root)
  gstat <- ga$dirs[["gstat"]]
  incomplete <- TRUE
  local_mocked_bindings(download_zenodo = function(doi, path, parallel) {
    write.csv2(data.frame(id = "GWAS1", file = "GWAS1.txt"),
               file.path(path, "GWAS_information.csv"), row.names = FALSE)
    if (!incomplete) data.table::fwrite(data.frame(rsids = "rs1"), file.path(path, "GWAS1.txt.gz"))
  }, .package = "gact")
  failed <- downloadDB(ga, "gstat")
  expect_true(any(failed$downloads$status == "failed"))
  expect_length(list.files(gstat, all.files = TRUE, no.. = TRUE), 0L)
  incomplete <- FALSE
  installed <- downloadDB(ga, "gstat")
  expect_identical(installed$study$id, "GWAS1")
  expect_true(file.exists(installed$studyfiles[["GWAS1"]]))
  files <- list.files(gstat, full.names = TRUE)
  before <- tools::md5sum(files)
  blocked <- downloadDB(installed, "gstat")
  expect_match(tail(blocked$downloads$message, 1L), "inventory already exists")
  expect_identical(tools::md5sum(files), before)
})

test_that("annotation features preserve row order and binary memberships", {
  root <- tempfile("gact-db-fixture-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  saveRDS(list(pathwayA = c("g2", "g1", "g2"), pathwayB = "g3"),
          file.path(root, "reactome2ensg.rds"))
  ga <- list(dirs = c(gsets = root))
  result <- designMatrixDB(ga, "Pathways", rowFeatureID = c("g3", "g2", "g1", "other"))
  expected <- matrix(c(0, 1, 1, 0, 1, 0, 0, 0), ncol = 2,
    dimnames = list(c("g3", "g2", "g1", "other"), c("pathwayA", "pathwayB")))
  expect_identical(result, expected)
})

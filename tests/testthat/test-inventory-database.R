test_that("inventory distinguishes observed files, recipes and release sources", {
  root <- tempfile("gact-inventory-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  ga <- createDB("hsa.GRCh38.0.0.1", root)
  ga$rsids <- c("rs1", "rs2")
  marker <- ga$dirs[["marker"]]
  gstat <- ga$dirs[["gstat"]]
  writeLines("marker", file.path(marker, "markers.txt.gz"))
  file.create(file.path(marker, "g1000_eur.bed"))
  writeLines(c("1 rs1 0 1 A G", "1 rs2 0 2 G T"), file.path(marker, "g1000_eur.bim"))
  writeLines("sample family 0 0 0 0", file.path(marker, "g1000_eur.fam"))
  dir.create(file.path(gstat, "matrix"))
  writeLines(c("study_id", "GWAS2"), file.path(gstat, "matrix", "studies.tsv"))
  writeBin(c(1, NA_real_), file.path(gstat, "matrix", "z.f64.bin"))
  ga$study <- list(id = c("GWAS1", "GWAS2", "GWAS3"), trait = rep("Trait", 3),
                   study_n_total = c(NA_real_, 200, NA_real_), n = c(100, NA, NA))
  ga$studyfiles <- c(GWAS1 = file.path(gstat, "GWAS1.txt.gz"))
  writeLines("study", ga$studyfiles)
  write.csv2(ga$study, file.path(gstat, "GWAS_information.csv"), row.names = FALSE)
  recipes <- file.path(ga$dbdir, "recipes")
  dir.create(recipes, showWarnings = FALSE)
  ready <- basename(gact:::.gact_verified_recipe_path(recipes, "GCST1", strrep("a", 32)))
  data.table::fwrite(data.frame(accession = c("GCST1", "GCST2", "GCST3"), ancestry = "EUR",
    input_md5 = strrep("a", 32), build = "GRCh37",
    recipe_file = c(ready, "../other.json", "changed.json")),
    file.path(recipes, "recipes.tsv"), sep = "\t")
  fields <- c("chr", "pos", "ea", "nea", "b", "seb", "p")
  jsonlite::write_json(list(verified = TRUE, accession = "GCST1", ancestry = "EUR",
    type = "quantitative", build = "GRCh37", filename = "study.tsv.gz",
    input_md5 = strrep("a", 32), input_url = "", effect_scale = "beta", p_scale = "p",
    mapping = setNames(as.list(fields), fields), validation = list(ok = TRUE),
    inspection = list(profile_reused = TRUE, headers = fields)),
    file.path(recipes, ready), auto_unbox = TRUE)
  writeLines("{}", file.path(recipes, "changed.json"))
  saveRDS(list(A = c("g1", "g1", "g2"), B = c("g1", NA)),
          file.path(ga$dirs[["gsets"]], "reactome2ensg.rds"))
  descriptor <- file.path(ga$dbdir, "GAlist.rds")
  saveRDS(ga, descriptor)
  before <- tools::md5sum(list.files(ga$dbdir, recursive = TRUE, full.names = TRUE))
  inventory <- inventoryDB(descriptor, recipe_dir = recipes)
  expect_identical(inventory$studies$storage, c("full", "z", NA_character_))
  expect_identical(inventory$studies$status, c("installed", "installed", "missing"))
  expect_identical(inventory$studies$sample_size, c(100, 200, NA_real_))
  expect_identical(inventory$recipes$status, c("prepared", "missing", "needs review"))
  expect_identical(inventory$recipes$recipe_file, c(ready, NA_character_, "changed.json"))
  expect_identical(inventory$recipes$source_build, rep("GRCh37", 3L))
  expect_equal(inventory$references$markers, c(2, 2, NA_real_, NA_real_))
  expect_equal(inventory$references$samples, c(NA_real_, 1, NA_real_, NA_real_))
  expect_equal(sum(inventory$references$resource == "LD regions"), 2)
  expect_equal(subset(inventory$annotations, resource == "Reactome pathways")$memberships, 3)
  expect_true(all(inventory$sources$status == "available"))
  expect_true(all(is.na(inventoryDB(ga, counts = FALSE)$annotations$features)))
  expect_identical(tools::md5sum(names(before)), before)
})

test_that("legacy Ensembl routes retain the two filename layouts", {
  root <- tempfile("gact-ensembl-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  ga <- createDB("hsa.GRCh37.0.0.1", root)
  calls <- NULL
  local_mocked_bindings(download.file = function(url, destfile, mode) {
    calls <<- rbind(calls, data.frame(url, destfile, mode))
    file.create(destfile)
  }, .package = "utils")
  downloadDB_old(ga, "ensembl")
  old <- calls
  calls <- NULL
  out <- downloadDB_v0(ga, "ensembl")
  expect_identical(old$url, calls$url)
  expect_identical(old$mode, rep("wb", 6))
  expect_identical(dirname(old$destfile), rep(unname(ga$dirs[["gsets"]]), 6))
  expect_identical(dirname(calls$destfile), rep(unname(ga$dirs[["ensembl"]]), 6))
  expect_true("GRCh37.Regulatory_Build.regulatory_features.gff.gz" %in% basename(old$destfile))
  expect_true(any(grepl("20201218[.]gff[.]gz$", calls$destfile)))
  expect_identical(tail(out$downloads$status, 1L), "success")
})

test_that("removal rejects a summary path targeting the default Z matrix", {
  root <- tempfile("gact-removal-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  ga <- createDB("hsa.GRCh38.0.0.1", root)
  ga$study <- list(id = "GWAS1", trait = "Trait")
  gstat <- ga$dirs[["gstat"]]
  dir.create(file.path(gstat, "matrix"))
  binary <- file.path(gstat, "matrix", "z.f64.bin")
  writeBin(1, binary)
  ga$studyfiles <- c(GWAS1 = binary)
  write.csv2(ga$study, file.path(gstat, "GWAS_information.csv"), row.names = FALSE)
  before <- tools::md5sum(binary)
  expect_error(removeStatDB(ga, "GWAS1"), "regular files")
  expect_identical(tools::md5sum(binary), before)
})

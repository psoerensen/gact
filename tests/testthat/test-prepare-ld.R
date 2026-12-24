test_that("compact LD coexists with float32 and preserves prepared scores", {
  skip_without_cm_ld()
  skip_if_not("storage" %in% names(formals(gbase::gprep)), "gbase lacks compact LD storage")
  x <- ldscore_fixture()
  on.exit(unlink(x$root, recursive = TRUE))
  original <- prepareLD(x$ga, r2 = 1e-5, progress = FALSE)
  compact <- prepareLD(original, r2 = 1e-5, storage = "int16_bitmap", progress = FALSE)
  expect_identical(getLDscores(compact), getLDscores(original))
  a <- readRDS(original$ldPanels$EUR$descriptor)
  b <- readRDS(compact$ldPanels$EUR$descriptor)
  expect_identical(a$sparseLD$version, 1L)
  expect_identical(b$sparseLD$version, 2L)
  expect_silent(gbase::verify_ld(b))
  altered <- b
  altered$ldscores[[1]][1] <- altered$ldscores[[1]][1] + 0.01
  expect_error(gbase::verify_ld(altered), "scores changed")
  ids <- b$rsidsLD[[1]]
  expect_lt(max(abs(gbase::ld_region(b, ids) - gbase::ld_region(a, ids))), 1.54e-5)
  payload <- c("row_ptr", "col_idx", "values")
  expect_identical(unname(b$sparseLD$checksums[payload]),
    unname(tools::md5sum(unlist(b$ldfiles[payload], use.names = FALSE))))
  expect_identical(prepareLD(compact, r2 = 1e-5, storage = "int16_bitmap", verify = TRUE,
    progress = FALSE), compact)
})

test_that("prepareLD persists signed LD and matching scores for both builds", {
  skip_without_cm_ld()
  for (build in c("GRCh37", "GRCh38")) {
    x <- ldscore_fixture(build)
    tryCatch({
      # Reverse rs2 dosages, keeping BIM A1 aligned to the catalog.
      writeBin(as.raw(c(0x6c, 0x1b, 0x01, 0x38, 0xcb, 0xff, 0x39, 0x38, 0x38)),
               paste0(x$prefix, ".bed"))
      inputs <- list.files(x$root, full.names = TRUE)
      before <- tools::md5sum(inputs)
      ga <- prepareLD(x$ga, progress = FALSE)
      expect_identical(tools::md5sum(inputs), before)
      expect_identical(ga$ldPanels$EUR$assembly, build)
      gl <- readRDS(ga$ldPanels$EUR$descriptor)
      mapped <- all(c("gprep_mapped", "open_mapped_Glist") %in% getNamespaceExports("gbase"))
      expect_identical(inherits(gl, "gs_mapped_genotypes"), mapped)
      payload <- c("row_ptr", "col_idx", "values")
      paths <- unlist(gl$ldfiles[payload], use.names = FALSE)
      actual <- unname(tools::md5sum(paths))
      receipt <- jsonlite::read_json(ga$ldscorePanels$EUR$manifest)
      expect_identical(unname(gl$sparseLD$checksums[payload]), actual)
      expect_identical(unlist(receipt$sparse$checksums[basename(paths)], use.names = FALSE), actual)
      expect_identical(prepareLD(ga, verify = TRUE, progress = FALSE), ga)
      expect_silent(gbase::verify_ld(gl))
      ids <- unlist(gl$rsidsLD, use.names = FALSE)
      expect_identical(ids, paste0("rs", 1:6))
      region <- gbase::ld_region(gl, ids)
      genotype <- cbind(c(2, 1, 0, 2), c(0, 1, 2, 0), rep(0, 4), c(NA, 1, 0, 2))
      centered <- sweep(genotype, 2, colMeans(genotype, na.rm = TRUE))
      centered[is.na(centered)] <- 0
      scale <- sqrt(colSums(centered^2))
      centered[, scale > 0] <- sweep(centered[, scale > 0], 2, scale[scale > 0], "/")
      expected <- diag(6)
      expected[1:4, 1:4] <- crossprod(centered)
      expected[1, 4] <- expected[4, 1] <- 0 # 1.001 cM apart
      diag(expected) <- 1
      expect_equal(unname(region), expected, tolerance = 1e-6)
      expect_equal(unname(region[1, 2]), -1, tolerance = 1e-6)
      scores <- getLDscores(ga, ancestry = "EUR", version = "1000G")
      expect_equal(unname(scores), rowSums(expected^2), tolerance = 1e-6)
      expect_equal(scores, gbase::getLDscores(gl), tolerance = 1e-6)
      hashes <- tools::md5sum(list.files(x$root, full.names = TRUE))
      expect_message(again <- prepareLD(ga), "reusing verified")
      expect_identical(again, ga)
      expect_identical(tools::md5sum(names(hashes)), hashes)
      cat("corrupt", file = gl$ldfiles$values, append = TRUE)
      expect_error(prepareLD(ga, progress = FALSE), "checksum")
      rm(gl, ids, region, scores)
      invisible(gc())
      expect_silent(prepareLD(ga, overwrite = TRUE, progress = FALSE))
    }, finally = unlink(x$root, recursive = TRUE))
  }
})

test_that("older sparse receipts upgrade only after matching every checksum", {
  skip_without_cm_ld()
  x <- ldscore_fixture()
  on.exit(unlink(x$root, recursive = TRUE))
  ga <- prepareLD(x$ga, progress = FALSE)
  path <- ga$ldscorePanels$EUR$manifest
  legacy <- jsonlite::read_json(path)
  legacy$file_stamps <- legacy$sparse$directory <- NULL
  jsonlite::write_json(legacy, path, auto_unbox = TRUE)
  original <- readLines(path)

  payload <- unname(unlist(readRDS(ga$ldPanels$EUR$descriptor)$ldfiles[c("row_ptr", "col_idx", "values")]))
  bytes <- readBin(payload[3], "raw", n = file.size(payload[3]))
  writeBin(rev(bytes), payload[3])
  expect_error(prepareLD(ga, progress = FALSE), "checksum")
  expect_identical(readLines(path), original)
  writeBin(bytes, payload[3])

  md5 <- tools::md5sum
  reads <- character()
  testthat::local_mocked_bindings(md5sum = function(files) {
    reads <<- c(reads, basename(files))
    md5(files)
  }, .package = "tools")
  expect_identical(prepareLD(ga, progress = FALSE), ga)
  expect_setequal(intersect(reads, basename(payload)), basename(payload))
  upgraded <- jsonlite::read_json(path)
  expect_identical(upgraded$sparse$checksums, legacy$sparse$checksums)
  expect_named(upgraded$file_stamps, c("inputs", "output", "sparse"))
  reads <- character()
  expect_identical(prepareLD(ga, progress = FALSE), ga)
  expect_length(reads, 0L)
})

test_that("prepared ancestry panels are found by the existing matrix writer", {
  skip_without_cm_ld()
  x <- ldscore_fixture()
  on.exit(unlink(x$root, recursive = TRUE))
  pops <- c("EUR", "AFR", "EAS", "SAS", "AMR")
  for (pop in tolower(pops[-1])) for (suffix in c(".bed", ".bim", ".fam"))
    file.copy(paste0(x$prefix, suffix), file.path(x$root, paste0("g1000_", pop, suffix)))
  ga <- prepareLD(x$ga, ancestry = pops, progress = FALSE)
  expect_identical(names(ga$ldPanels), pops)
  stats <- data.frame(rsids = paste0("rs", 1:5), chr = c(1, 1, 1, 1, 2),
    pos = c(10L, 2000000L, 3000000L, 4000000L, 10L), ea = "A", nea = "G", z = 1:5)
  path <- file.path(x$root, "stats.tsv")
  data.table::fwrite(stats, path, sep = "\t")
  ga$studies <- data.frame(id = paste0("GWAS", 1:5), ancestry = pops)
  ga$studyfiles <- setNames(rep(path, 5), ga$studies$id)
  explicit <- writeMarkerStat(ga, out_dir = file.path(x$root, "explicit"), progress = FALSE)
  ga$ldPanels <- NULL
  discovered <- writeMarkerStat(ga, out_dir = file.path(x$root, "discovered"), progress = FALSE)
  expect_identical(read.delim(explicit$ld)$ancestry, pops)
  expect_setequal(read.delim(discovered$ld)$ancestry, pops)
  expect_true(all(read.delim(discovered$ld)$matched == 5L))
})
test_that("older gbase interfaces report the required genetic-distance capability", {
  testthat::local_mocked_bindings(gprep = function(Glist = NULL) stop("Unexpected call"),
                                 .package = "gbase")
  expect_error(prepareLD(NULL), "gbase release with genetic-distance LD")
  expect_error(prepareLDSC(NULL), "gbase release with genetic-distance annotation LD")
})

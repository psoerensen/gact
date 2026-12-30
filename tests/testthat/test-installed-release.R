test_that("a source build reopens annotations from gsets with an ordinary GAlist", {
  root <- tempfile()
  on.exit(unlink(root, recursive = TRUE))
  v <- "hsa.GRCh38.0.0.1"
  ga <- createDB(v, root)
  ga$rsids <- c("rs1", "rs2")
  for (k in c("markers.txt.gz", "cpra.txt.gz")) writeLines("fixture", file.path(ga$dirs[["marker"]], k))
  saveRDS(ga, file.path(ga$dbdir, paste0("GAlist_", v, ".rds")))
  f <- file.path(root, "flags.tsv")
  data.table::fwrite(data.frame(id="rs2", feature="a", value=1), f, sep="\t")
  a <- ingestAnnotation(ga, f, "flags", "variant", "rsid", "binary")
  expect_true(dir.exists(file.path(ga$dirs[["gsets"]], "annotations", "flags")))
  b <- gact(task="open", version=v, dbdir=root)
  expect_identical(b$annotations$flags, a$annotations$flags)
  expect_error(createDB(v, root), "already exists")
})

test_that("the independent research release opens through the regular registry", {
  v <- "hsa.grch38.0.0.2.research"
  root <- tempfile()
  on.exit(unlink(root, recursive = TRUE))
  ga <- createDB(v, root)
  expect_identical(ga$assembly, "GRCh38")
  expect_false(isTRUE(ga$metadata$linked))
  ga$rsids <- c("rs1", "rs2")
  for (k in c("markers.txt.gz", "cpra.txt.gz"))
    writeLines("fixture", file.path(ga$dirs[["marker"]], k))
  saveRDS(ga, file.path(ga$dbdir, paste0("GAlist_", v, ".rds")))
  expect_identical(gact(task="open", version=v, dbdir=root)$version, v)
  expect_error(gact(task="install", version=v, hardlink=TRUE), "hardlink")
  expect_error(gact(task="install", version="hsa.grch38.0.0.1.research"),
               "Prepared installation requires")
  expect_error(gact(task="open", version="hsa.grch38.0.0.3.research"), "not defined")
})

test_that("research-2 omits only the pinned alternative and its download records", {
  keys <- as.vector(outer(c("AFR","AMR","CSA","EAS","EUR","EUR_18m_variants","MID"),
                          1:22, paste, sep="/"))
  tag <- "ec54b8d3f5d0d676b70b72b52f545a4f"
  keep <- file.path(tag, "default.rds")
  omit <- c(paste0("Glist_1000G_eur_filtered.ld-", tag, ".rds"),
            file.path("g1000_eur.metadata-e3100c0eaaba8c6d47d456252748e22c",
                      "0", as.character(1:34)))
  x <- list(ldPanels=list(EUR=list(descriptor=keep)),
            packedLD=setNames(as.list(keys),keys),
            ldPanelAlternatives=list(EUR=list(window1cm=list(descriptor=omit[1]))),
            research=list(resources=data.frame(path=c(keep,omit))),
            downloads=data.frame(dest_file=c(keep,omit[1])))
  y <- gact:::.research2_origin(x)
  expect_identical(y$packedLD,x$packedLD)
  expect_identical(y$research$resources$path,keep)
  expect_identical(y$downloads$dest_file,keep)
  expect_null(y$ldPanelAlternatives$EUR)
  x$ldPanels$EUR$descriptor <- omit[1]
  expect_error(gact:::.research2_origin(x))
  x$packedLD <- x$packedLD[-1]
  expect_error(gact:::.research2_origin(x), "seven packed")
})

test_that("installation copies check identity and reject destination reuse", {
  d <- tempfile()
  dir.create(d)
  on.exit(unlink(d, recursive=TRUE))
  src <- file.path(d, "src")
  out <- file.path(d, "out")
  writeLines("data", src)
  h <- gact:::.packed_ld_hash(src)
  gact:::.install_copy(src, out, hash=h)
  expect_error(gact:::.install_copy(src, out), "exists")
  expect_error(gact:::.install_copy(src, file.path(d, "other"), hash="wrong"), "verification")
  expect_identical(readLines(out), "data")
})

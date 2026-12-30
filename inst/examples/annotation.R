# Pass an open research database and a new private workspace.
# Values below are illustrative and never enter the reference database.
annotation_example <- function(ga, work) {
  stopifnot(dir.create(work, recursive = TRUE))
  add <- function(d, name, entity, identifier, type, ...) {
    path <- file.path(work, paste0(name, ".tsv"))
    data.table::fwrite(d, path, sep = "\t", na = "NA")
    ingestAnnotation(ga, path, name, entity, identifier, type,
                     assembly = "GRCh38", directory = work, ...)
  }
  m <- data.table::fread(file.path(ga$dirs[["matrix"]], "markers.tsv"), nrows = 3)
  ids <- paste(m$chr, m$pos, m$ea, m$nea, sep = "_")
  scores <- data.frame(id = rev(ids), feature = "score", value = c(-1,0,2))
  ga <- add(scores, "Scores", "variant", "cpra", "quantitative")
  stopifnot(identical(as.numeric(readMembershipDB(ga$memberships$Scores, 1:3, 1)), c(2,0,-1)))
  ga <- add(data.frame(id = m$rsids, feature = "flag", value = c(1,0,0)),
            "Flags", "variant", "rsid", "binary")
  # The p vector is in exactly the covered order. No ID join is needed.
  flags <- readMembershipDB(ga$memberships$Flags, 1:3, 1)
  test <- hgtestDB(p = c(.01,.5,.5), sets = list(flag = which(as.numeric(flags) == 1)))
  stopifnot(abs(test[["P-value"]] - 1/3) < 1e-12)
  g <- membershipInfo(ga$memberships$Genesplus)$features[1:2]
  ga <- add(data.frame(id = g, feature = "score", value = c(0,3)),
            "GenesDemo", "gene", "ensembl", "quantitative")
  links <- annotationLinks(ga, "GenesDemo")
  stopifnot(setequal(links$edges$set_position, 1:2))
  r <- membershipInfo(ga$memberships[["Regulatory Regions"]])$features[1]
  ga <- add(data.frame(id = r, feature = "flag", value = 1),
            "RegDemo", "regulatory", "ensembl", "binary")
  stopifnot(annotationLinks(ga, "RegDemo")$edges$set_position == 1L)
  e <- data.frame(id = "demo", phenotype = g[1], tissue = "example", assay = "RNA",
    study = "fixture", cohort = "fixture", ancestry = "unknown", units = "log",
    sampling = "unknown", reporting = "selected", donors = "unknown")
  record <- data.frame(marker = m$rsids[1], id = "demo", state = "observed",
    ea = m$nea[1], nea = m$ea[1], beta = .5, se = .2, z = 2.5, af = .2)
  ga <- add(record, "SignedDemo", "variant", "rsid", "molecular", entities = e)
  signed <- readMolecularDB(ga$molecular$SignedDemo, 1, 1)
  stopifnot(signed$beta == -.5, signed$z == -2.5, signed$af == .8)
  inventoryDB(ga, counts = FALSE)$registered
}

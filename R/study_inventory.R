# Optional evidence on the existing linked study axis. The saved descriptor
# and the physical Z matrix remain authoritative for identities and columns.
.study_root <- function(ga) {
  if (length(ga$research$science)) return(ga$research$science)
  if (is.null(ga$research) || is.null(ga$dbdir)) return(NULL)
  d <- file.path(if (isTRUE(ga$research$local)) ga$dirs[["gstat"]] else ga$dbdir,"science","v1")
  if (dir.exists(d)) d
}

.study_check <- function(root, files = NULL) {
  manifest <- file.path(root,"checksums.tsv")
  stopifnot(identical(readLines(file.path(root,"seal")), .packed_ld_hash(manifest)))
  x <- utils::read.delim(manifest,colClasses="character")
  stopifnot(.gact_ids(x$file),all(basename(x$file)==x$file))
  if (is.null(files)) files <- x$file
  expected <- x$sha256[match(files,x$file)]
  if (anyNA(expected) || !all(expected == vapply(file.path(root,files),.packed_ld_hash,"")))
    stop("Unknown or changed study supplement.")
  invisible(x)
}

.study_inventory <- function(ga, out) {
  root <- .study_root(ga)
  if (is.null(root)) return(out)
  tables <- c("metadata","availability","relationships","groups","coverage","regions","fields","axis")
  .study_check(root,paste0(tables,".tsv"))
  read <- function(k) data.table::fread(file.path(root,paste0(k,".tsv")),sep="\t",
    data.table=FALSE,na.strings="NA",integer64="double",showProgress=FALSE)
  extra <- read("metadata")
  ids <- out$studies$study_id
  original <- extra$study_id
  stopifnot(.gact_ids(original),all(original %in% ids),
            length(original)==length(ids) || isTRUE(ga$research$local))
  m <- match(original,ids)
  stopifnot(identical(extra$accession,out$studies$accession[m]),
            all(extra$column == out$studies$column[m]))
  extra <- extra[match(ids,original),,drop=FALSE]
  axis <- .installed_axis(ga, read("axis"))
  matrix <- .gact_matrix_directory(ga,NULL)
  stopifnot(identical(axis$z_sha256,unname(ga$aligned_sources[file.path(matrix,"z.f64.bin")])),
    identical(axis$studies_sha256,.packed_ld_hash(file.path(matrix,"studies.tsv"))),
    identical(axis$information_sha256,
      .packed_ld_hash(file.path(ga$dirs[["gstat"]],"GWAS_information.csv"))))
  out$studies <- cbind(out$studies,extra[setdiff(names(extra),names(out$studies))])
  out$availability <- read("availability")
  out$relationships <- read("relationships")
  out$groups <- read("groups")
  out$group_coverage <- read("coverage")
  out$region_coverage <- read("regions")
  out$fields <- read("fields")
  stopifnot(identical(original,out$availability$study_id),all(out$fields$study_id %in% ids),
            all(out$groups$study_id %in% ids),all(out$relationships$study_id %in% ids),
            all(out$relationships$related_id %in% ids))
  out
}

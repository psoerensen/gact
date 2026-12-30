.check_field_axis <- function(ga,a) {
  matrix <- .gact_matrix_directory(ga,NULL)
  if(!identical(.gact_matrix_stamp(a$paths),a$stamp)||
     !identical(.packed_ld_hash(file.path(matrix,"markers.tsv")),a$markers)||
     !identical(.release_hash(a$paths),a$sha256))
    stop("Changed numerical field or incompatible allele axis.")
  ids <- utils::read.delim(file.path(matrix,"studies.tsv"))$study_id
  if(!identical(ids[seq_along(a$ids)],a$ids)) stop("Changed GWAS study order.")
}

.select_field <- function(ga,k,id,source) {
  stopifnot(grepl("^[a-z][a-z0-9_]*$",k), k!="z")
  old <- ga$fieldAlternatives[[k]][[id]]
  if(is.null(source)) {
    if(is.null(old)) {
      root <- .study_root(ga)
      if(id!="v1"||!length(root)||!file.exists(file.path(root,paste0(k,".f64.bin"))))
        stop("Unknown field release.")
      .study_check(root,c("fields.tsv","axis.tsv",paste0(k,".f64.bin")))
      ga$fieldAlternatives[[k]]$v1 <- list(paths=file.path(root,c(paste0(k,".f64.bin"),
        "fields.tsv","axis.tsv")),baseline=TRUE)
    } else if(!isTRUE(old$baseline)) .check_field_axis(ga,old)
    return(ga)
  }
  if(id=="v1"||length(old)) stop("Retained or reserved field release.")
  d <- .local_release(ga,"gstat",source)
  files <- c(paste0(k,".f64.bin"),"fields.tsv","axis.tsv")
  .study_check(d,files)
  p <- file.path(d,files)
  fields <- utils::read.delim(p[2])
  axis <- utils::read.delim(p[3])
  matrix <- .gact_matrix_directory(ga,NULL)
  studies <- file.path(matrix,"studies.tsv")
  ids <- utils::read.delim(studies)$study_id
  n <- length(ga$rsids)
  stopifnot(nrow(axis)==1L,identical(axis$studies_sha256,.packed_ld_hash(studies)),
    identical(axis$markers_sha256,.packed_ld_hash(file.path(matrix,"markers.tsv"))),
    all(c("observed","missing","column","study_id","field")%in%names(fields)),
    all(fields$field==k),.gact_ids(fields$study_id),all(fields$study_id%in%ids),
    identical(fields$column,seq_len(nrow(fields))),file.size(p[1])==8*n*nrow(fields),
    all(fields$observed+fields$missing==n))
  con <- file(p[1],"rb")
  on.exit(close(con))
  for(i in seq_len(nrow(fields))) {
    count <- 0
    left <- n
    while(left>0) {
      v <- readBin(con,"double",n=min(left,262144L),endian="little")
      stopifnot(length(v)>0L,!any(is.infinite(v)))
      count <- count+sum(is.finite(v))
      left <- left-length(v)
    }
    stopifnot(count==fields$observed[i])
  }
  ga$fieldAlternatives[[k]][[id]] <- list(paths=p,stamp=.gact_matrix_stamp(p),fields=fields,
    markers=axis$markers_sha256,ids=ids,sha256=.release_hash(p))
  ga
}

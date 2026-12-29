# A registered descriptor stores axes and seals, never the numerical slots.
.membership_hash <- function(x) paste0(openssl::sha256(serialize(x,NULL,version=2)))
.membership_axis <- function(x,n){
  if(!is.numeric(x)||!length(x)||anyNA(x)||any(x<1|x>n|x!=floor(x))||anyDuplicated(x))
    stop("Use unique one-based positions on the registered axis.")
  as.integer(x)
}

#' Prepare and select persistent biological memberships
#'
#' Preparation returns the updated GAlist with a verified handle under
#' memberships[[feature]]. Registration opens a trusted immutable directory
#' in a new R process. Re-register after serialization. Use membershipInfo
#' for metadata and readMembershipDB for an interactive sparse selection.
#' Only declared covered rows can be selected. A zero describes absence
#' from the recorded set within this coverage. It implies no biological negative.
#'
#' @param GAlist Resource list with assembly and, for markers, ordered rsids.
#' @param feature Collection key for getMarkerSets or designMatrixDB, or a
#'   unique label for a supplied design.
#' @param directory New output directory or existing directory to register.
#' @param backbone Ordered unique entity IDs. Marker order must equal GAlist$rsids.
#' @param covered Unique one-based backbone positions with known coverage.
#' @param provenance Nonempty source and mapping version label.
#' @param storage Use unit for binary postings, csc for FP64 values or
#'   packed for binary words.
#' @param orientation Choose feature for column reads or entity for row reads.
#' @param design Optional named dgCMatrix or ngCMatrix on the covered IDs.
#' @param memory_mb Working budget in MiB for writer slots or selected output.
#'   Excludes upstream R construction, descriptor and verification.
#' @param axis Marker or explicit entity backbone.
#' @param resource Registered handle in GAlist$memberships.
#' @param rows,features Nonempty unique one-based backbone and feature positions.
#' @return Preparation and registration return GAlist. Inspection returns a
#'   metadata list. Selection returns a sparse matrix in requested order.
#' @examples
#' if (requireNamespace("Matrix", quietly = TRUE)) {
#'   ga <- list(assembly = "GRCh38", rsids = c("rs1", "rs2"))
#'   m <- Matrix::sparseMatrix(i = 2L, j = 1L, dimnames = list(ga$rsids, "set"))
#'   ga <- prepareMembershipDB(ga, "demo", tempfile(), covered = 1:2,
#'                             provenance = "example", design = m)
#'   readMembershipDB(ga$memberships$demo, 2:1, 1)
#' }
#' @export
prepareMembershipDB <- function(GAlist,feature,directory,backbone=GAlist$rsids,
                                covered,provenance,storage=c("unit","csc","packed"),
                                orientation=c("feature","entity"),design=NULL,
                                memory_mb=1024,axis=c("marker","entity")){
  axis <- match.arg(axis)
  storage <- match.arg(storage)
  orientation <- match.arg(orientation)
  stopifnot(.gact_ids(backbone),length(feature)==1L,.gact_ids(feature),
            length(provenance)==1L,.gact_ids(provenance),length(GAlist$assembly)==1L,
            .gact_ids(GAlist$assembly),!file.exists(directory),requireNamespace("Matrix",quietly=TRUE))
  covered <- sort(.membership_axis(covered,length(backbone)))
  full <- length(covered)==length(backbone)
  ids <- if(full)backbone else backbone[covered]
  if(axis=="marker")stopifnot(identical(backbone,GAlist$rsids))
  if(is.null(design)){
    if(axis=="entity")design <- designMatrixDB(GAlist,feature,rowFeatureID=ids,format="sparse")
    else {
      sets <- getMarkerSets(GAlist,feature)
      stopifnot(is.list(sets),.gact_ids(names(sets)))
      sizes <- lengths(sets)
      members <- unlist(sets,use.names=FALSE)
      if(length(members)&&(!is.character(members)||anyNA(members)||any(!nzchar(members))))stop("Expected rsID memberships.")
      index <- if(length(members))data.table::chmatch(members,ids) else integer()
      keep <- !is.na(index)
      if(length(index)&&!any(keep))stop("No members on the declared rsID backbone.")
      design <- Matrix::sparseMatrix(i=index[keep],j=rep.int(seq_along(sets),sizes)[keep],
        dims=c(length(ids),length(sets)),dimnames=list(ids,names(sets)))
    }
  }
  if(!inherits(design,"dgCMatrix")&&!inherits(design,"ngCMatrix"))
    stop("Use a named numeric or pattern CSC matrix.")
  methods::validObject(design)
  stopifnot(.gact_ids(rownames(design)),.gact_ids(colnames(design)),setequal(rownames(design),ids))
  if(!identical(rownames(design),ids))design <- design[ids,,drop=FALSE]
  if(inherits(design,"dgCMatrix"))design <- Matrix::drop0(design)
  numeric <- inherits(design,"dgCMatrix")
  if(numeric&&any(!is.finite(design@x)))stop("Nonfinite membership.")
  binary <- !numeric||all(design@x==1)
  if(!binary&&storage!="csc")stop("Quantitative annotations require csc storage.")
  meta <- list(version="gact-membership-1",assembly=GAlist$assembly,collection=feature,axis=axis,
               provenance=provenance,markers=if(axis=="entity")backbone,
               backbone_sha=.membership_hash(backbone),covered=if(!full)covered,
               features=colnames(design),
               binary=binary,counts=diff(design@p),row_counts=tabulate(design@i+1L,nrow(design)))
  identity <- .membership_hash(list(meta,design@p,design@i,if(!binary)design@x))
  if(orientation=="entity")design <- methods::as(Matrix::t(design),"CsparseMatrix")
  values <- if(storage=="csc")if(binary)rep(1,length(design@i)) else design@x
  budget <- .gact_positive(memory_mb,"memory_mb")*2^20
  if(as.double(utils::object.size(design))+8*ceiling(nrow(design)/64)+as.double(utils::object.size(values))>budget)
    stop("Membership writer exceeds memory_mb.")
  stopifnot(dir.create(directory,recursive=TRUE))
  directory <- normalizePath(directory,winslash="/",mustWork=TRUE)
  started <- proc.time()[3]
  .Call(C_membership_write,directory,nrow(design),design@p,design@i,values,storage=="packed")
  elapsed <- unname(proc.time()[3]-started)
  slots <- switch(storage,unit=c("p64","i"),csc=c("p64","i","x"),packed="words")
  hashes <- stats::setNames(vapply(file.path(directory,slots),.packed_ld_hash,"",USE.NAMES=FALSE),slots)
  meta <- c(meta,list(identity=identity,storage=storage,orientation=orientation,hashes=hashes))
  record <- list(meta=meta,seal=.membership_hash(meta),write_seconds=elapsed)
  saveRDS(record,file.path(directory,"membership.rds"),compress=TRUE,version=2)
  registerMembershipDB(GAlist,directory)
}

#' @rdname prepareMembershipDB
#' @export
registerMembershipDB <- function(GAlist,directory){
  directory <- normalizePath(directory,winslash="/",mustWork=TRUE)
  record <- readRDS(file.path(directory,"membership.rds"))
  a <- record$meta
  stopifnot(identical(record$seal,.membership_hash(a)),identical(a$version,"gact-membership-1"),
            identical(a$assembly,GAlist$assembly),a$axis!="marker"||identical(a$backbone_sha,.membership_hash(GAlist$rsids)),identical(names(a$hashes),
              switch(a$storage,unit=c("p64","i"),csc=c("p64","i","x"),packed="words")))
  paths <- file.path(directory,names(a$hashes))
  stopifnot(identical(unname(a$hashes),vapply(paths,.packed_ld_hash,"",USE.NAMES=FALSE)))
  if(a$axis=="marker")a$markers <- GAlist$rsids
  if(is.null(a$covered)){
    a$covered <- seq_along(a$markers)
    a$physical <- a$covered
  }else{
    a$physical <- rep.int(NA_integer_,length(a$markers))
    a$physical[a$covered] <- seq_along(a$covered)
  }
  record$meta <- a
  record$session <- .Call(C_membership_session,NULL,record$meta,record$seal)
  record$directory <- directory
  record$stamp <- .gact_matrix_stamp(c(paths,file.path(directory,"membership.rds")))
  GAlist$memberships[[a$collection]] <- structure(record,class="gact_membership")
  GAlist
}

#' @rdname prepareMembershipDB
#' @export
membershipInfo <- function(resource){
  a <- resource$meta
  paths <- file.path(resource$directory,c(names(a$hashes),"membership.rds"))
  if(!inherits(resource,"gact_membership")||is.null(resource$session)||
     !isTRUE(.Call(C_membership_session,resource$session,a,resource$seal))||
     !identical(resource$stamp,.gact_matrix_stamp(paths)))
    stop("Changed or closed membership. Register the resource again.")
  a
}

#' @rdname prepareMembershipDB
#' @export
readMembershipDB <- function(resource,rows,features,memory_mb=256){
  a <- membershipInfo(resource)
  rows <- .membership_axis(rows,length(a$markers))
  features <- .membership_axis(features,length(a$features))
  r <- a$physical[rows]
  if(anyNA(r))stop("Unknown coverage is not an absent membership.")
  rev <- a$orientation=="entity"
  budget <- .gact_positive(memory_mb,"memory_mb")*2^20
  limit <- floor((budget-96*(length(rows)+length(features)))/96)
  if(limit<0)stop("Selected axes exceed memory_mb.")
  z <- .Call(C_membership_read,resource$directory,if(rev)length(a$features) else length(a$covered),
             (if(rev)features else r)-1L,(if(rev)r else features)-1L,
             match(a$storage,c("unit","csc","packed"))-1L,limit)
  Matrix::sparseMatrix(i=z[[if(rev)2 else 1]],j=z[[if(rev)1 else 2]],x=z[[3]],
    dims=c(length(rows),length(features)),dimnames=list(a$markers[rows],a$features[features]))
}

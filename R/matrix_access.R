# Persistent access to the existing prepared gact Z matrix; no new file format.
.gact_matrix_resources <- new.env(parent=emptyenv())
.gact_ids <- function(x) is.character(x)&&length(x)>0L&&!anyNA(x)&&all(nzchar(x))&&!anyDuplicated(x)
.gact_positive <- function(x,name) {
  if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x<=0)stop(name," must be positive.",call.=FALSE)
  as.double(x)
}
.gact_matrix_stamp <- function(paths) {
  info<-file.info(paths)
  if(anyNA(info$size)||any(info$isdir))stop("Prepared matrix files are absent.",call.=FALSE)
  list(paths=normalizePath(paths,winslash="/",mustWork=TRUE),bytes=unname(info$size),mtime=unname(as.numeric(info$mtime)))
}
.gact_matrix_directory <- function(GAlist,matrix_dir) {
  if(is.null(matrix_dir)) {
    matrix_dir<-if("matrix"%in%names(GAlist$dirs))GAlist$dirs[["matrix"]] else NULL
    if(is.null(matrix_dir))matrix_dir<-file.path(GAlist$dirs[["gstat"]],"matrix")
  }
  if(!is.character(matrix_dir)||length(matrix_dir)!=1L||is.na(matrix_dir)||!dir.exists(matrix_dir))
    stop("Provide one existing prepared matrix directory.",call.=FALSE)
  normalizePath(matrix_dir,winslash="/",mustWork=TRUE)
}

#' Open prepared marker statistics for bounded repeated access
#' @param GAlist Optional database metadata, whose ordered backbone is already aligned.
#' @param matrix_dir Existing writeMarkerStat output; NULL resolves the registered/default matrix.
#' @param memory_mb Managed-resource and read-workspace admission budget in MiB.
#' @param field Default "z". Select one registered supplemental field by
#'   name with a linked GAlist. Only studies providing that field are indexed.
#' @return A process-local resource. Existing files are read-only and unchanged.
#' @export
openMarkerStat <- function(GAlist=NULL,matrix_dir=NULL,memory_mb=1024,field="z") {
  required<-c("indexed_matrix_session","open_indexed_matrix","read_indexed_matrix","indexed_matrix_info","close_indexed_matrix")
  if(!all(required%in%getNamespaceExports("gbase")))stop("Update gbase to an installed build with indexed-matrix support.",call.=FALSE)
  memory_mb<-.gact_positive(memory_mb,"memory_mb");directory<-.gact_matrix_directory(GAlist,matrix_dir)
  paths<-file.path(directory,c("z.f64.bin","studies.tsv","markers.tsv"))
  extra <- if(is.character(field)&&length(field)==1L&&!is.na(field)&&field!="z")
    GAlist$fieldAlternatives[[field]][[.selected(GAlist,paste0("field/",field))]]
  if(isTRUE(extra$baseline)) extra <- NULL
  if(!is.null(extra)) {
    if(!is.null(matrix_dir)) stop("Use the registered matrix.")
    .check_field_axis(GAlist,extra)
    paths[1:2] <- extra$paths[1:2]
  } else if(!identical(field,"z")){
    if(!is.null(matrix_dir)||!is.character(field)||length(field)!=1L||
       !grepl("^[a-z][a-z0-9_]*$",field)) stop("Use a registered field and GAlist.")
    root <- .study_root(GAlist)
    if(!length(root))stop("No registered study fields.")
    paths[1:2] <- file.path(root,c(paste0(field,".f64.bin"),"fields.tsv"))
    .study_check(root,basename(paths[1:2]))
    .study_check(root,"axis.tsv")
    axis <- .installed_axis(GAlist,utils::read.delim(file.path(root,"axis.tsv")))
    stopifnot(identical(axis$z_sha256,unname(GAlist$aligned_sources[file.path(directory,"z.f64.bin")])),
              identical(axis$markers_sha256,.packed_ld_hash(paths[3])),
              identical(axis$studies_sha256,.packed_ld_hash(file.path(directory,"studies.tsv"))))
  }
  stamp<-.gact_matrix_stamp(paths)
  studies<-utils::read.delim(paths[2],colClasses="character",check.names=FALSE,stringsAsFactors=FALSE)
  if(!identical(field,"z")){
    studies<-studies[studies$field==field,,drop=FALSE]
    stopifnot(nrow(studies)>0,identical(as.integer(studies$column),seq_len(nrow(studies))),
              all(studies$study_id %in% (GAlist$research$studies$study_id %||% GAlist$study$id)))
  }
  if(!all(c("study_id","observed","missing")%in%names(studies))||!.gact_ids(studies$study_id))
    stop("Invalid prepared study catalogue.",call.=FALSE)
  rows<-stamp$bytes[1]/(8*nrow(studies))
  observed<-suppressWarnings(as.double(studies$observed));missing<-suppressWarnings(as.double(studies$missing))
  if(!is.finite(rows)||rows<1||rows!=floor(rows)||anyNA(observed)||anyNA(missing)||
      any(observed<0|missing<0|observed!=floor(observed)|missing!=floor(missing)|observed+missing!=rows))
    stop("Prepared matrix dimensions and study counts differ.",call.=FALSE)
  ids<-GAlist$rsids
  if(!is.null(ids)&&(!is.character(ids)||length(ids)!=rows))stop("Database backbone and prepared matrix dimensions differ.",call.=FALSE)
  resident<-as.double(utils::object.size(ids))+as.double(utils::object.size(studies))
  if(resident+65536>=memory_mb*1024^2)stop("Managed marker metadata exceeds memory_mb.",call.=FALSE)
  session<-getExportedValue("gbase","indexed_matrix_session")()
  native<-getExportedValue("gbase","open_indexed_matrix")(paths[1],rows,nrow(studies),session=session,
    maximum_columns=nrow(studies),maximum_result_bytes=floor((memory_mb*1024^2-resident)/2))
  structure(list(native=native,directory=directory,field=field,rows=rows,studies=studies,row_ids=ids,
    stamp=stamp,memory_bytes=memory_mb*1024^2,resident_metadata_bytes=resident),class="gact_marker_matrix")
}

#' Read selected prepared marker statistics
#' @param object Resource returned by openMarkerStat.
#' @param rows Ordered one-based backbone indices; NULL selects all rows subject to admission.
#' @param studyID Ordered study identifiers; NULL selects the prepared catalogue.
#' @param rsids Ordered marker identifiers, requiring database backbone metadata.
#' @param rm.na Remove rows with any non-finite score.
#' @return A named marker-by-study matrix for the opened field with read-plan
#'   and source attributes. Missing values retain their own field mask.
#' @export
readMarkerStat <- function(object,rows=NULL,studyID=NULL,rsids=NULL,rm.na=FALSE) {
  if(!inherits(object,"gact_marker_matrix"))stop("Expected openMarkerStat output.",call.=FALSE)
  if(!identical(.gact_matrix_stamp(object$stamp$paths),object$stamp))stop("Prepared matrix metadata changed; reopen the resource.",call.=FALSE)
  if(is.null(studyID))studyID<-object$studies$study_id
  if(!.gact_ids(studyID)||!all(studyID%in%object$studies$study_id))stop("Unknown or repeated study IDs.",call.=FALSE)
  if(!is.null(rsids)) {
    if(!is.null(rows)||is.null(object$row_ids)||!.gact_ids(rsids))stop("Supply unique rsids with database metadata, or row indices.",call.=FALSE)
    lookup_bytes<-32*2^ceiling(log2(max(1,object$rows)))
    if(object$resident_metadata_bytes+lookup_bytes>object$memory_bytes)stop("Marker lookup exceeds memory_mb; use prepared backbone row indices or increase the budget.",call.=FALSE)
    rows<-match(rsids,object$row_ids)
    if(anyNA(rows))stop("Unknown marker IDs.",call.=FALSE)
  } else lookup_bytes<-0
  count<-if(is.null(rows))object$rows else length(rows)
  bytes<-object$resident_metadata_bytes+lookup_bytes+18*count*length(studyID)+64*count+32*length(studyID)+65536
  if(!is.finite(bytes)||bytes>object$memory_bytes)stop("Selected read exceeds memory_mb; request bounded row/study chunks.",call.=FALSE)
  if(is.null(rows))rows<-seq_len(object$rows)
  if(!is.numeric(rows)||!length(rows)||any(!is.finite(rows))||any(rows<1|rows>object$rows|rows!=floor(rows))||anyDuplicated(rows))
    stop("Invalid or repeated backbone rows.",call.=FALSE)
  value<-getExportedValue("gbase","read_indexed_matrix")(object$native,rows,match(studyID,object$studies$study_id))$z
  dimnames(value)<-list(if(is.null(object$row_ids))as.character(rows) else object$row_ids[rows],studyID)
  if(!is.logical(rm.na)||length(rm.na)!=1L||is.na(rm.na))stop("rm.na must be TRUE or FALSE.",call.=FALSE)
  if(rm.na)value<-value[rowSums(!is.finite(value))==0,,drop=FALSE]
  attr(value,"gact_read_plan")<-list(estimated_managed_peak_bytes=bytes,resident_metadata_bytes=object$resident_metadata_bytes,
    requested_rows=count,requested_traits=length(studyID),backend="gmat::IndexedMatrixReader",source_sha256=object$native$sha256)
  if("ancestry"%in%names(object$studies))attr(value,"ancestry")<-stats::setNames(object$studies$ancestry[match(studyID,object$studies$study_id)],studyID)
  attr(value,"study_id")<-studyID
  if(!identical(object$field,"z"))attr(value,"field")<-object$field
  value
}

#' @rdname readMarkerStat
#' @export
closeMarkerStat <- function(object) {
  if(!inherits(object,"gact_marker_matrix"))stop("Expected openMarkerStat output.",call.=FALSE)
  invisible(getExportedValue("gbase","close_indexed_matrix")(object$native))
}

.gact_cached_marker_matrix <- function(GAlist,matrix_dir,memory_mb) {
  directory<-.gact_matrix_directory(GAlist,matrix_dir)
  key<-paste(directory,memory_mb,sep="::")
  paths<-file.path(directory,c("z.f64.bin","studies.tsv","markers.tsv"));stamp<-.gact_matrix_stamp(paths)
  if(exists(key,.gact_matrix_resources,inherits=FALSE)) {
    old<-get(key,.gact_matrix_resources,inherits=FALSE)
    if(identical(old$stamp,stamp)&&identical(old$row_ids,GAlist$rsids)&&!getExportedValue("gbase","indexed_matrix_info")(old$native)$closed)return(old)
    closeMarkerStat(old);rm(list=key,envir=.gact_matrix_resources)
  }
  keys<-ls(.gact_matrix_resources,all.names=TRUE)
  if(length(keys)){for(old_key in keys)closeMarkerStat(get(old_key,.gact_matrix_resources));rm(list=keys,envir=.gact_matrix_resources)}
  value<-openMarkerStat(GAlist,directory,memory_mb);assign(key,value,.gact_matrix_resources);value
}

#' Align and register signed molecular summaries
#'
#' Align forward alleles once. A swap negates beta and signed Z and
#' complements effect allele frequency. No strand inference or lift-over.
#' State is authoritative for interpreting sparse numeric slots. A missing
#' row is unknown. Use separate records for each assay, study and tissue.
#' Re-register trusted immutable files after serialization.
#'
#' @param GAlist List with assembly and ordered rsids.
#' @param name Unique collection name.
#' @param directory New output directory or existing directory to register.
#' @param markers Data frame of marker, ea and nea on the forward backbone.
#' @param entities Data frame with unique id and columns phenotype, tissue,
#'   assay, study, cohort, ancestry, units, sampling, reporting and donors.
#'   Extra entity columns are retained. For the common-sample route declare
#'   sampling common, reporting complete and a verified donor set identifier.
#' @param records Data frame of marker, id, state, ea, nea, beta and se.
#'   Optional columns are n, af and z. Observed cells require finite beta and
#'   positive se. Other states are missing, untested, omitted and unknown.
#'   Supply NA numerical fields for those states. Optional absent values
#'   within observed cells remain unavailable.
#' @param provenance Source version and mapping description.
#' @param memory_mb Per-field slot or selection budget in MiB.
#' @param resource Registered handle from GAlist$molecular.
#' @param rows,features Unique one-based backbone and entity positions.
#' @param fields Numeric fields to read, or NULL for all. State always returns.
#' @return Preparation and registration return GAlist. Inspection returns
#'   metadata. Reading returns selected matrices and axis metadata.
#' @export
prepareMolecularDB <- function(GAlist,name,directory,markers,entities,records,
                               provenance,memory_mb=1024){
  stopifnot(.gact_ids(GAlist$rsids),.gact_ids(name),length(name)==1L,
    .gact_ids(provenance),length(provenance)==1L,!file.exists(directory),
    is.data.frame(markers),is.data.frame(entities),is.data.frame(records),
    .gact_ids(markers$marker),.gact_ids(entities$id),nrow(records)>0,
    all(c("marker","id","state","ea","nea","beta","se")%in%names(records)))
  keys <- c("id","phenotype","tissue","assay","study","cohort","ancestry",
            "units","sampling","reporting","donors")
  for(k in keys){
    v <- entities[[k]]
    stopifnot(is.character(v),!anyNA(v),all(nzchar(trimws(v))))
  }
  pos <- data.table::chmatch(markers$marker,GAlist$rsids)
  stopifnot(!anyNA(pos))
  markers <- markers[order(pos),,drop=FALSE]
  pos <- sort(pos)
  for(k in c("ea","nea"))stopifnot(is.character(markers[[k]]),
     all(grepl("^[ACGT]+$",markers[[k]])))
  stopifnot(all(markers$ea!=markers$nea))
  i <- data.table::chmatch(records$marker,markers$marker)
  j <- data.table::chmatch(records$id,entities$id)
  states <- c("observed","missing","untested","omitted","unknown")
  state <- match(records$state,states)
  stopifnot(!anyNA(i),!anyNA(j),!anyNA(state),!anyDuplicated(data.frame(i,j)))
  ok <- state==1L
  flip <- records$ea==markers$nea[i]&records$nea==markers$ea[i]
  same <- records$ea==markers$ea[i]&records$nea==markers$nea[i]
  stopifnot(all((flip|same)[ok]))
  flip <- ok&flip
  fields <- intersect(c("beta","se","n","af","z"),names(records))
  for(k in fields){
    v <- records[[k]]
    stopifnot(is.numeric(v),all(is.na(v[!ok])),all(is.na(v)|is.finite(v)))
  }
  stopifnot(all(is.finite(records$beta[ok])),all(is.finite(records$se[ok])&records$se[ok]>0),
    all(records$n>0,na.rm=TRUE),all(records$af>=0&records$af<=1,na.rm=TRUE))
  records$beta[flip] <- -records$beta[flip]
  if("af"%in%fields)records$af[flip] <- 1-records$af[flip]
  if("z"%in%fields)records$z[flip] <- -records$z[flip]
  meta <- list(version="signed-1",name=name,assembly=GAlist$assembly,markers=markers,
     positions=pos,entities=entities,provenance=provenance,fields=fields,states=states)
  stopifnot(dir.create(directory,recursive=TRUE))
  store <- function(k,x){
    a <- Matrix::sparseMatrix(i=i,j=j,x=as.double(x),dims=c(nrow(markers),nrow(entities)),
      dimnames=list(markers$marker,entities$id))
    ga <- prepareMembershipDB(GAlist,k,file.path(directory,k),covered=pos,
      provenance=provenance,storage="csc",design=a,memory_mb=memory_mb)
    ga$memberships[[k]]$seal
  }
  seals <- list(state=store("state",state),flip=store("flip",flip))
  for(k in fields){
    x <- records[[k]]
    if(any(ok&is.na(x)))seals[[paste0(k,"Missing")]] <- store(paste0(k,"Missing"),ok&is.na(x))
    x[is.na(x)] <- 0
    seals[[k]] <- store(k,x)
  }
  meta$seals <- seals
  saveRDS(list(meta=meta,identity=.membership_hash(meta)),file.path(directory,"molecular.rds"))
  registerMolecularDB(GAlist,directory)
}

#' @rdname prepareMolecularDB
#' @export
registerMolecularDB <- function(GAlist,directory){
  path <- file.path(directory,"molecular.rds")
  x <- readRDS(path)
  a <- x$meta
  stopifnot(identical(x$identity,.membership_hash(a)),identical(a$version,"signed-1"),
    identical(a$assembly,GAlist$assembly),identical(GAlist$rsids[a$positions],a$markers$marker))
  x$slots <- lapply(names(a$seals),function(k){
    y <- registerMembershipDB(GAlist,file.path(directory,k))$memberships[[k]]
    stopifnot(identical(y$seal,a$seals[[k]]),identical(y$meta$features,a$entities$id))
    y
  })
  names(x$slots) <- names(a$seals)
  x$stamp <- .gact_matrix_stamp(path)
  x$session <- .Call(C_membership_session,NULL,a,x$identity)
  GAlist$molecular[[a$name]] <- structure(x,class="gact_molecular")
  GAlist
}

#' @rdname prepareMolecularDB
#' @export
molecularInfo <- function(resource){
  a <- resource$meta
  stopifnot(inherits(resource,"gact_molecular"),
    isTRUE(.Call(C_membership_session,resource$session,a,resource$identity)),
    identical(resource$stamp,.gact_matrix_stamp(resource$stamp$paths)),
    identical(names(resource$slots),names(a$seals)))
  for(k in names(a$seals)){
    x <- resource$slots[[k]]
    membershipInfo(x)
    stopifnot(identical(x$seal,a$seals[[k]]))
  }
  a
}

#' @rdname prepareMolecularDB
#' @export
readMolecularDB <- function(resource,rows,features,fields=NULL,memory_mb=256){
  a <- molecularInfo(resource)
  if(is.null(fields))fields <- a$fields
  stopifnot(.gact_ids(fields),all(fields%in%c(a$fields,"flip")))
  rows <- .membership_axis(rows,length(resource$slots$state$meta$markers))
  features <- .membership_axis(features,nrow(a$entities))
  stopifnot(as.double(length(rows))*length(features)*16*(length(fields)+4) <=
            .gact_positive(memory_mb,"memory_mb")*2^20)
  getfield <- function(k)as.matrix(readMembershipDB(resource$slots[[k]],rows,features,memory_mb))
  state <- getfield("state")
  state[state==0] <- 5
  out <- list(markers=a$markers[resource$slots$state$meta$physical[rows],,drop=FALSE],
              entities=a$entities[features,,drop=FALSE],state=state)
  out$state[] <- a$states[state]
  for(k in fields){
    x <- getfield(k)
    x[state!=1] <- NA_real_
    mask <- paste0(k,"Missing")
    if(mask%in%names(a$seals))x[getfield(mask)>0] <- NA_real_
    out[[k]] <- x
  }
  out
}

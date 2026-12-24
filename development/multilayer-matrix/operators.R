# Source this experimental module after dyn.load() of operators.dll/.so.
annotation_operator <- function(sets, rows, layout="adaptive", weights=NULL,
                                assembly, provenance) {
  stopifnot(is.character(rows), length(rows)>0L, !anyNA(rows), all(nzchar(rows)), !anyDuplicated(rows),
            is.list(sets), !is.null(names(sets)), !anyNA(names(sets)),
            all(nzchar(names(sets))), !anyDuplicated(names(sets)),
            nzchar(assembly), nzchar(provenance))
  codes <- c(sparse=0L, packed=1L, runs=2L, adaptive=3L, dense=4L)
  stopifnot(layout %in% names(codes))
  if (!is.null(weights)) stopifnot(length(weights)==length(sets))
  for(x in sets) stopifnot(is.character(x),!anyNA(x),all(nzchar(x)),!anyDuplicated(x))
  # Establish the common row lookup once, avoiding a universe hash per column.
  at <- match(unlist(sets,use.names=FALSE),rows)
  if(anyNA(at)) stop("Unknown annotation member")
  offsets <- c(0L,cumsum(lengths(sets)))
  mapped <- lapply(seq_along(sets),function(j) {
    if(offsets[j]==offsets[j+1L]) return(integer())
    at[seq.int(offsets[j]+1L,offsets[j+1L])]
  })
  ordering <- lapply(mapped,order)
  indices <- Map(function(x,o) as.integer(x[o]-1L),mapped,ordering)
  if (!is.null(weights))
    weights <- Map(function(x,o) as.double(x[o]),weights,ordering)
  pointer <- .Call("study_create",indices,weights,as.integer(length(rows)),codes[[layout]])
  structure(list(pointer=pointer,rows=rows,columns=names(sets),
                 assembly=assembly,provenance=provenance),class="annotation_operator")
}

op_product <- function(x, value, transpose=TRUE, threads=1L) {
  stopifnot(is.matrix(value),is.double(value))
  expected <- if(transpose) x$rows else x$columns
  if(!identical(rownames(value),expected)) stop("Ordered numerical row identities disagree")
  result <- .Call("study_product",x$pointer,value,transpose,as.integer(threads))
  dimnames(result) <- list(if(transpose) x$columns else x$rows,colnames(value))
  result
}

op_cross <- function(x,y=x,threads=1L) {
  if(!identical(x$rows,y$rows)||!identical(x$assembly,y$assembly))
    stop("Cross-layer backbone mismatch")
  value <- .Call("study_cross",x$pointer,y$pointer,as.integer(threads))
  dimnames(value) <- list(x$columns,y$columns)
  value
}

op_extract <- function(x,rows,columns=x$columns) {
  i <- match(rows,x$rows);j <- match(columns,x$columns)
  if(anyNA(i)||anyNA(j)||anyDuplicated(i)||anyDuplicated(j)) stop("Invalid extraction")
  value <- .Call("study_extract",x$pointer,as.integer(i-1L),as.integer(j-1L))
  dimnames(value) <- list(rows,columns)
  value
}

# F = diag(sqrt(weights)) (X - 1 center') diag(1/scale).
# Full universe, including nonmembers, contributes to sample means and scales.
op_transform <- function(x,center=TRUE,scale=TRUE,weights=rep(1,length(x$rows))) {
  stopifnot(length(weights)==length(x$rows),all(is.finite(weights)),all(weights>=0))
  info <- .Call("study_info",x$pointer)
  sums <- info[,5]
  mu <- if(center) sums/length(x$rows) else rep(0,length(sums))
  # Weighted annotations require their true squared norms.
  ss <- info[,6]-2*mu*sums+length(x$rows)*mu^2
  sd <- if(scale) sqrt(ss/(length(x$rows)-1)) else rep(1,length(ss))
  if(any(!is.finite(sd)|sd<=0)) stop("Constant annotation cannot be scaled")
  list(design=x,center=mu,scale=sd,root_weight=sqrt(weights))
}

transform_product <- function(x,value,transpose=TRUE,threads=1L) {
  if(transpose) {
    weighted <- value*x$root_weight
    result <- op_product(x$design,weighted,TRUE,threads)
    return((result-x$center %o% colSums(weighted))/x$scale)
  }
  coefficients <- value/x$scale
  (op_product(x$design,coefficients,FALSE,threads)-
      matrix(colSums(coefficients*x$center),length(x$design$rows),ncol(value),byrow=TRUE))*
    x$root_weight
}

# Layer composition preserves arithmetic path multiplicity.
composed_transpose <- function(variant_gene,gene_pathway,z,threads=1L) {
  op_product(gene_pathway,op_product(variant_gene,z,TRUE,threads),TRUE,threads)
}

# Reuse the gact column-major FP64 matrix layout; seek only requested runs.
# NaN remains missing. This helper is the small R reference for native readers.
read_z_region <- function(file,nrows,nstudies,rows,studies) {
  stopifnot(file.info(file)$size==8*as.double(nrows)*nstudies,
            length(rows)>0L,!anyDuplicated(rows),!anyDuplicated(studies),
            all(rows>=1L&rows<=nrows),all(studies>=1L&studies<=nstudies))
  connection <- file(file,"rb");on.exit(close(connection))
  out <- matrix(NA_real_,length(rows),length(studies))
  starts <- c(1L,which(diff(rows)!=1L)+1L)
  stops <- c(starts[-1L]-1L,length(rows))
  for(j in seq_along(studies)) for(k in seq_along(starts)) {
    i <- starts[k]:stops[k]
    seek(connection,8*((as.double(studies[j])-1)*nrows+rows[i[1L]]-1),origin="start")
    out[i,j] <- readBin(connection,double(),length(i),size=8L,endian="little")
  }
  out
}

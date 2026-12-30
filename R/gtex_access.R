.gtex_file <- function(info, name) {
  path <- file.path(info$directory,name)
  if (!identical(.packed_ld_hash(path), info$hashes[[name]]))
    stop("Changed GTEx file: ", name)
  path
}

.gtex_get <- function(ga, resource, tissue, rsids, ensg, format, partition) {
  info <- ga$gtex
  if (!identical(info$format %||% info$release,"v10")) stop("Open a prepared GTEx v10 release.")
  if (!is.null(rsids) && !resource %in% c("variants","eGenes","significant_eGenes","eQTL","sQTL"))
    stop("Select a resource with variants to filter rsids.")
  if (!is.null(ensg) && !resource %in% c("expression","qvalue","eGenes","significant_eGenes","eQTL","sQTL"))
    stop("Select an expression or QTL resource to filter genes.")
  if (resource == "tissues") return(info$tissues)
  if (resource == "variants") {
    if (length(partition) != 1L || !is.numeric(partition) || is.na(partition) ||
        !partition %in% seq_len(info$variant_partitions))
      stop("Choose one reference variant partition.")
    file <- paste0("variants/",partition,".tsv.gz")
    x <- data.table::fread(.gtex_file(info,file),data.table=FALSE)
    a <- x$alignment
    x$alignment <- .gtex_status[1L+pmax(-a,0L)]
    a[a <= 0L] <- NA_integer_
    x$marker_position <- a
    x$rsids <- ga$rsids[a]
    if (!is.null(rsids)) x <- x[x$rsids %in% rsids,,drop=FALSE]
    return(x)
  }
  if (resource %in% c("genes","transcripts","links"))
    return(data.table::fread(.gtex_file(info,paste0(resource,".tsv")),data.table=FALSE))
  if (resource == "qvalue") {
    m <- membershipInfo(ga$memberships$GTEx10_tested)
    rows <- if (is.null(ensg)) m$covered else match(ensg,m$markers)
    if (anyNA(rows)) stop("Unknown Ensembl gene.")
    ids <- tissue %||% m$features
    stopifnot(length(ids) > 0L, all(ids %in% m$features))
    out <- matrix(NA_real_,length(rows),length(ids),dimnames=list(m$markers[rows],ids))
    for (j in seq_along(ids)) {
      x <- .gtex_get(ga,"eGenes",ids[j],NULL,NULL,"data.frame",NULL)
      out[,j] <- x$qval[match(rows,x$gene_position)]
    }
    return(out)
  }
  if (resource == "expression") {
    a <- ga$memberships$GTEx10_TPM
    m <- membershipInfo(a)
    rows <- if (is.null(ensg)) m$covered else match(ensg,m$markers)
    cols <- if (is.null(tissue)) seq_along(m$features) else match(tissue,m$features)
    return(readMembershipDB(a,rows,cols))
  }
  if (!resource %in% c("eGenes","significant_eGenes","eQTL","sQTL"))
    stop("Unknown GTEx resource.")
  significant <- resource == "significant_eGenes"
  if (significant) resource <- "eGenes"
  parts <- info$partitions
  parts <- parts[parts$resource == resource,]
  if (is.null(tissue) && resource == "eGenes") tissue <- parts$tissue
  if (!length(tissue) || !all(tissue %in% parts$tissue) ||
      (resource != "eGenes" && length(tissue) != 1L))
    stop("Select one available QTL tissue.")
  if (!requireNamespace("nanoparquet", quietly=TRUE)) stop("Install nanoparquet to read QTL files.")
  genes <- membershipInfo(ga$memberships$GTEx10_TPM)$markers
  result <- lapply(tissue,function(id) {
    file <- parts$file[match(id,parts$tissue)]
    ix <- .gtex_read(.gtex_file(info,paste0(file,".index.parquet")))
    x <- .gtex_read(.gtex_file(info,file))
    stopifnot(nrow(x) == nrow(ix))
    a <- ix$alignment
    x$alignment <- .gtex_status[1L+pmax(-a,0L)]
    a[a <= 0L] <- NA_integer_
    x$marker_position <- a
    x$rsids <- ga$rsids[a]
    x$gene_position <- ix$gene_position
    x$ensg <- genes[ix$gene_position]
    x$tissue <- id
    keep <- rep(TRUE,nrow(x))
    if (significant) keep <- !is.na(x$qval) & x$qval <= .05
    if (!is.null(ensg)) keep <- keep & (x$ensg %in% ensg | x$gene_id %in% ensg)
    if (!is.null(rsids)) keep <- keep & x$rsids %in% rsids
    x[keep,,drop=FALSE]
  })
  names(result) <- tissue
  if (format == "list") result else as.data.frame(data.table::rbindlist(result))
}

#' Register or read a chromosome of aligned, signed INT8 block LD
#'
#' Registration verifies a prepared chromosome against its manifest and ordered
#' GRCh38 marker catalogue. It leaves the default sparse LD panels unchanged.
#' Each block stores the strict upper triangle in row order, with an implicit
#' unit diagonal. Values are decoded as q/127. Cross-block values are zero.
#' No regularisation is applied. These matrices can be indefinite.
#'
#' @param GAlist A GRCh38 descriptor with the corresponding marker matrix.
#' @param directory Prepared chromosome directory containing manifest.json.
#' @param panel Explicit registered panel name.
#' @param chromosome Autosomal chromosome number.
#' @param block Optional one-based source block number.
#' @param rsids Optional unique rsIDs in requested order.
#' @param region Optional inclusive GRCh38 position range.
#' @param memory_mb Budget in MiB for the dense result and decoding workspace.
#' @return Registration returns an updated descriptor. Reading returns a named
#'   matrix with GWAS row indices, block labels and source identity attributes.
#' @export
registerPackedLD <- function(GAlist, directory) {
  stopifnot(identical(GAlist$assembly, "GRCh38"))
  directory <- normalizePath(directory, winslash = "/", mustWork = TRUE)
  meta <- jsonlite::read_json(file.path(directory, "manifest.json"))
  stopifnot(identical(meta$format, "packed-ld-v1"), identical(meta$build, "GRCh38"),
            identical(meta$source_build, "GRCh37"), isTRUE(meta$scale == 127),
            length(meta$panel) == 1L, grepl("^[A-Za-z0-9_]+$", meta$panel),
            length(meta$chromosome) == 1L, meta$chromosome %in% 1:22,
            length(meta$archive_sha256) == 1L, grepl("^[a-f0-9]{64}$", meta$archive_sha256))
  files <- file.path(directory, c("markers.tsv", "blocks.tsv", "r.i8"))
  for (path in files) {
    if (!identical(.packed_ld_hash(path), meta$sha256[[basename(path)]]))
      stop("Packed LD checksum mismatch: ", basename(path))
  }
  m <- data.table::fread(files[1], data.table = FALSE)
  b <- data.table::fread(files[2], data.table = FALSE, integer64 = "double")
  counts <- as.double(b$count)
  bytes <- counts * (counts - 1) / 2
  stopifnot(all(c("row","rsid","pos","ea","nea","block") %in% names(m)),
            all(c("block","count","offset","first") %in% names(b)),
            nrow(m) == meta$retained, nrow(b) == meta$blocks,
            all(counts >= 0 & counts == floor(counts)), sum(counts) == nrow(m),
            all(b$block == seq_len(nrow(b))), all(b$first == cumsum(counts)-counts+1),
            all(b$offset == cumsum(bytes)-bytes), sum(bytes) == file.size(files[3]),
            sum(bytes) == meta$codes, all(m$block == rep(b$block, counts)),
            !anyDuplicated(m$row), !anyDuplicated(m$rsid),
            all(m$row > 0 & m$row <= length(GAlist$rsids) & m$row == floor(m$row)),
            all(GAlist$rsids[m$row] == m$rsid))
  # The GWAS backbone need not have the same ordering as the source blocks.
  path <- file.path(.gact_matrix_directory(GAlist, NULL), "markers.tsv")
  ref <- data.table::fread(path, skip = min(m$row), nrows = max(m$row)-min(m$row)+1,
                           header = FALSE, colClasses = "character", data.table = FALSE)
  ref <- ref[m$row-min(m$row)+1, , drop = FALSE]
  stopifnot(ncol(ref) == 5L, all(ref[[1]] == m$rsid), all(ref[[2]] == meta$chromosome),
            all(as.numeric(ref[[3]]) == m$pos), all(ref[[4]] == m$ea), all(ref[[5]] == m$nea))
  key <- paste(meta$panel, meta$chromosome, sep = "/")
  entry <- list(directory = directory, meta = meta, stamp = .gact_matrix_stamp(files))
  previous <- GAlist$packedLD[[key]]
  if (!is.null(previous) && !identical(previous, entry)) stop("Packed LD identity changed")
  GAlist$packedLD[[key]] <- entry
  GAlist
}

.packed_ld_hash <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  paste0(openssl::sha256(con))
}

#' @rdname registerPackedLD
#' @export
readPackedLD <- function(GAlist, panel, chromosome, block = NULL, rsids = NULL,
                         region = NULL, memory_mb = 256) {
  stopifnot(length(panel) == 1L, length(chromosome) == 1L)
  x <- GAlist$packedLD[[paste(panel, chromosome, sep = "/")]]
  if (is.null(x)) stop("Register this packed LD panel and chromosome first")
  files <- x$stamp$paths
  if (!identical(x$stamp, .gact_matrix_stamp(files))) stop("Packed LD changed since registration")
  m <- data.table::fread(files[1], data.table = FALSE)
  b <- data.table::fread(files[2], data.table = FALSE, integer64 = "double")
  m$index <- seq_len(nrow(m))
  if (!is.null(block)) {
    stopifnot(length(block) == 1L, block %in% b$block)
    m <- m[m$block == block, , drop = FALSE]
  }
  if (!is.null(region)) {
    stopifnot(is.numeric(region), length(region) == 2L, all(is.finite(region)), region[1]<=region[2])
    m <- m[m$pos >= region[1] & m$pos <= region[2], , drop = FALSE]
  }
  if (!is.null(rsids)) {
    if (!.gact_ids(rsids) || !all(rsids %in% m$rsid)) stop("Missing or repeated LD marker")
    m <- m[match(rsids, m$rsid), , drop = FALSE]
  }
  n <- nrow(m)
  if (!n) stop("No selected LD markers")
  if (8*as.double(n)^2 + 96*n + 8*max(b$count) + 65536 > .gact_positive(memory_mb, "memory_mb")*2^20)
    stop("Dense LD result exceeds memory_mb. Select a smaller region or block.")
  stopifnot(all(GAlist$rsids[m$row] == m$rsid))
  result <- diag(1, n)
  dimnames(result) <- list(m$rsid, m$rsid)
  con <- file(files[3], "rb")
  on.exit(close(con))
  for (group in split(seq_len(n), m$block)) {
    k <- m$block[group[1]]
    ord <- group[order(m$index[group])]
    local <- as.double(m$index[ord] - b$first[k])
    for (i in seq_len(length(ord)-1L)) {
      right <- seq.int(i+1L, length(ord))
      start <- local[i]*(2*b$count[k]-local[i]-1)/2
      seek(con, b$offset[k]+start+local[i+1L]-local[i]-1)
      width <- local[length(ord)]-local[i+1L]+1
      codes <- readBin(con, integer(), width, size=1, signed=TRUE)
      if (length(codes)!=width || any(codes == -128L)) stop("Invalid INT8 block")
      r <- codes[local[right]-local[i+1L]+1]/127
      result[ord[i],ord[right]] <- r
      result[ord[right],ord[i]] <- r
    }
  }
  attr(result, "gwas_rows") <- m$row
  attr(result, "blocks") <- m$block
  attr(result, "archive_sha256") <- x$meta$archive_sha256
  result
}

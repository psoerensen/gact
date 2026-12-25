.gact_file_hash <- function(path) {
  con<-file(path,"rb");on.exit(close(con));as.character(openssl::sha256(con))
}
#' Reopen verified statistics without reloading the original design and responses
#' @param cache_dir Content-addressed statistics cache root.
#' @param identity Exact preparation identity retained from the original receipt.
#' @param memory_mb Managed load-admission budget in MiB.
#' @return Serializable prepared statistics. Original scientific inputs are bound by identity.
#' @details Requires an envelope with payload byte count, object-size bound and
#' file fingerprint. Older development caches remain readable through preparation
#' with original inputs, but are not promoted to this bounded standalone loader.
#' @export
readStatistics <- function(cache_dir,identity,memory_mb=1024) {
  if(!is.character(identity)||length(identity)!=1||!grepl("^[0-9a-f]{64}$",identity))stop("Supply one complete statistics identity.")
  path<-file.path(cache_dir,identity);receipt<-readRDS(file.path(path,"receipt.rds"));file<-file.path(path,"statistics.rds")
  if(!identical(receipt$schema,"gact-statistics-cache-v1")||!identical(receipt$key,identity)||
      !is.numeric(receipt$object_bytes)||length(receipt$object_bytes)!=1||!is.finite(receipt$object_bytes)||receipt$object_bytes<1||
      !is.numeric(receipt$file_bytes)||length(receipt$file_bytes)!=1||!is.finite(receipt$file_bytes)||receipt$file_bytes<1||
      !is.character(receipt$file_sha256)||length(receipt$file_sha256)!=1)
    stop("Cache lacks a bounded verified load receipt; prepare a new cache with original inputs.")
  peak<-2*receipt$object_bytes+receipt$file_bytes+65536
  if(peak>.gact_positive(memory_mb,"memory_mb")*1024^2)stop("Statistics cache load exceeds memory_mb.")
  if(!identical(as.double(file.info(file)$size),receipt$file_bytes)||!identical(.gact_file_hash(file),receipt$file_sha256))stop("Cache file integrity mismatch.")
  value<-readRDS(file)
  if(!identical(value$identity,identity)||!identical(.gact_hash(value),receipt$sha256))stop("Cache payload integrity mismatch.")
  value$execution$cache_hit<-TRUE;value$execution$estimated_load_peak_bytes<-peak;value
}

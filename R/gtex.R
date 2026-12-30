.gtex_sources <- function() {
  base <- gact_versions[["hsa.GRCh38.0.0.1"]]$sources$gtex
  ref <- paste0(base, "references/v10/reference-tables/")
  qtl <- paste0(base, "bulk-qtl/v10/single-tissue-cis-qtl/")
  data.frame(
    resource = c("tissues","transcripts","genes","expression","readme","variants","eQTL","sQTL"),
    url = c("https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v10",
      "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV39.txt.gz",
      paste0(ref, "gencode.v39.GRCh38.genes.gtf"),
      paste0(base, "bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"),
      paste0(qtl, "README_eQTL_v10.txt"),
      paste0(ref, "GTEx_Analysis_2021-02-11_v10_WholeGenomeSeq_953Indiv.lookup_table.txt.gz"),
      paste0(qtl, "GTEx_Analysis_v10_", c("e","s"), "QTL.tar")),
    bytes = c(NA,5684882,151189604,8846936,7182,859897187,2561047718,1960018416),
    md5 = c(NA,"757c2da65b0ee39185112f81e98c7200",
      vapply(c("KyM4A5i9EiSeylhmdVByag==","E9/dDLc8WJnNCxAq7l7mww==",
        "hGTMWuWEFkK43cUujJhRLQ==","absQmB/Yj5HPY+HEyLOS7Q==",
        "yqopEmhWyU/0CUO4akqDqg==","T55EhzsSH4OcKq60xOVteQ=="),
        function(x) paste(format(openssl::base64_decode(x)), collapse = ""), "", USE.NAMES = FALSE)))
}

.gtex_download <- function(ga, release, resources) {
  if (!identical(tolower(release), "v10") || !identical(.gact_catalog_build(ga), "GRCh38"))
    stop("Explicit GTEx selection requires v10 and GRCh38.")
  stopifnot(dir.exists(ga$dbdir))
  spec <- .gtex_sources()
  resources <- resources %||% spec$resource
  stopifnot(length(resources) > 0, all(resources %in% spec$resource))
  root <- file.path(ga$dbdir, "gtex", "v10", "source")
  if (!dir.exists(root)) stopifnot(dir.create(root, recursive = TRUE))
  for (i in which(spec$resource %in% resources)) {
    k <- spec$resource[i]
    file <- if (k == "tissues") "tissues.json" else basename(spec$url[i])
    dest <- file.path(root, file)
    log <- paste0(dest, ".json")
    message("Checking GTEx v10 ", k)
    if (!file.exists(dest)) {
      tmp <- tempfile(tmpdir = root)
      on.exit(unlink(tmp), add = TRUE)
      curl::curl_download(spec$url[i], tmp, quiet = TRUE, handle = curl::new_handle(timeout = 3600))
      if (k == "tissues") {
        x <- jsonlite::read_json(tmp)
        stopifnot(length(x$data) > 0L, length(x$data) == x$paging_info$totalNumberOfItems,
                  all(vapply(x$data, function(t) identical(t$datasetId,"gtex_v10"), TRUE)))
      } else stopifnot(file.size(tmp) == spec$bytes[i], unname(tools::md5sum(tmp)) == spec$md5[i])
      stopifnot(!file.exists(dest), file.rename(tmp, dest))
    } else if (k != "tissues")
      stopifnot(file.size(dest) == spec$bytes[i], unname(tools::md5sum(dest)) == spec$md5[i])
    digest <- .packed_ld_hash(dest)
    if (file.exists(log)) stopifnot(identical(jsonlite::read_json(log)$sha256, digest))
    else jsonlite::write_json(list(resource = k, file = file, release = "v10", url = spec$url[i],
      bytes = file.size(dest), sha256 = digest, retrieval = format(file.mtime(dest), tz = "UTC", usetz = TRUE)),
      log, auto_unbox = TRUE)
    ga <- log_download(ga, "gtex", k, spec$url[i], root, "success", digest)
    row <- nrow(ga$downloads)
    ga$downloads$dest_file[row] <- dest
    ga$downloads$file_size_MB[row] <- file.size(dest) / 1e6
  }
  ga
}

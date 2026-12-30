#' Download database components for genomic associations (with logging)
#'
#' This function downloads the various components of a genomic associations
#' database and logs metadata for each operation via an external `log_download()`
#' helper function. It automatically retrieves DOIs or URLs from version metadata
#' defined in `gact_versions`.
#'
#' @param GAlist A list object containing the structure and paths needed for the database.
#' @param what A character string specifying which data type to download.
#'   Use \code{"ldetect"} to install the bundled GRCh37 or lifted GRCh38 EUR and EAS LD region
#'   files in the marker directory and register their paths in GAlist.
#'   For GRCh38, \code{"1000G"} installs the five NYGC PLINK triplets from
#'   Zenodo record 24292610 directly in the marker directory. It verifies
#'   SHA-256 checksums and reuses files that already match the release.
#'   Use `"liftover"` to install a prepared GRCh37 to GRCh38 map
#'   into the marker directory of the matching GRCh38 release.
#'   Use `"gstat"` to install a published study collection into an empty
#'   inventory. Existing study inventories are protected from replacement.
#' @param release Use "v10" for public GRCh38 GTEx resources. Defaults to
#'   v10 on GRCh38. For Reactome, Ensembl, STRING or STITCH, a release
#'   stages resources (local paths or HTTPS URLs with matching sha256)
#'   in a new directory without changing the selected inputs.
#' @param resources Optional v10 categories (variants, genes, transcripts,
#'   tissues, expression, eQTL including eGenes, sQTL, readme). Tissue
#'   selection for these archives occurs during preparation.
#' @param min_combined_score Minimum combined score for filtering STRING/STITCH data.
#' @param min_interactions Minimum number of interactions for filtering STRING/STITCH data.
#' @param archive For `what = "liftover"`, a local archive or HTTPS URL
#'   from [packageLiftoverMap()]. Defaults to the configured release bundle.
#' @param ancestry For `what = "panukb-ldscores"`, a population such as `"PanUKBB-EUR"` (default EUR).
#' @param sha256 Expected SHA-256 of the liftover archive. A local archive
#'   can use its accompanying `.sha256` file.
#'
#' @return The updated GAlist object with file paths and GAlist$downloads updated.
#' @export
downloadDB <- function(GAlist = NULL, what = NULL,
                       min_combined_score = 900, min_interactions = 5,
                       archive = NULL, sha256 = NULL, ancestry = "EUR",
                       release = NULL, resources = NULL) {
 if (isTRUE(GAlist$metadata$pinned)) stop("Pinned analysis is read-only.")
 if (!is.null(release) && length(what)==1L && what%in%c("reactome","ensembl","string","stitch")) {
   stopifnot(!isTRUE(GAlist$metadata$linked),is.character(release),length(release)==1L,
     grepl("^[[:alnum:]][[:alnum:]_.-]*$",release),.gact_ids(resources),
     .gact_ids(basename(resources)),!any(basename(resources)%in%c(".","..")),
     length(sha256)==length(resources),all(grepl("^[a-f0-9]{64}$",sha256)))
   parent <- GAlist$dirs[[what]]
   target <- file.path(parent,release)
   if(file.exists(target)) stop("Release already exists.")
   stage <- tempfile(".download-",tmpdir=parent)
   stopifnot(dir.create(stage))
   on.exit(if(dir.exists(stage)) unlink(stage,recursive=TRUE))
   for(i in seq_along(resources)) {
     u <- resources[i]
     f <- file.path(stage,basename(u))
     if(file.exists(u)) .install_copy(u,f,hash=sha256[i])
     else {
       stopifnot(startsWith(u,"https://"))
       curl::curl_download(u,f,quiet=TRUE)
       stopifnot(.packed_ld_hash(f)==sha256[i])
     }
   }
   stopifnot(file.rename(stage,target))
   for(i in seq_along(resources))
     GAlist <- log_download(GAlist,what,release,resources[i],target,"success",sha256[i])
   return(GAlist)
 }
 if (identical(what, "gtex") &&
     (!is.null(release) || !is.null(resources) || identical(.gact_catalog_build(GAlist), "GRCh38")))
   return(.gtex_download(GAlist, release %||% "v10", resources))
 if (!is.null(release) || !is.null(resources)) stop("GTEx options require what = 'gtex'.")
 .check_shared(GAlist)

 if (!is.character(what) || length(what) != 1L || is.na(what) || !nzchar(what))
  stop("Specify one resource using what, for example 'marker'.")
 supported <- c("annotation", "marker", "gsea", "gstat", "gbayes", "1000G", "ldetect",
                "panukb-ldscores", "liftover", "gtex", "atc", "ensembl", "string",
                "stitch", "reactome", "dgi", "gwascatalog", "diseases", "gene_memberships")
 if (!what %in% supported) stop("Unknown database resource: ", what, ". See help('downloadDB').")
 if (identical(what, "panukb-ldscores")) return(.gact_install_panukb_scores(GAlist, ancestry))
 if (identical(what, "liftover")) {
  dest <- .gact_install_liftover_map(GAlist, archive, sha256)
  source <- archive %||% .gact_version_metadata(GAlist$version)$sources[["liftover"]]
  GAlist <- log_download(GAlist, what, "liftover", source %||% "installed map", dest, "success",
                         "Verified GRCh37 to GRCh38 liftover map")
  row <- nrow(GAlist$downloads)
  GAlist$downloads$dest_file[row] <- dest
  GAlist$downloads$file_size_MB[row] <-
   round(sum(file.size(file.path(dest, .gact_liftover_members()))) / 1e6, 3)
  return(GAlist)
 }
 if (identical(what, "1000G") &&
     identical(.gact_catalog_build(GAlist) %||% GAlist$assembly, "GRCh38")) {
  doi <- gact_versions[["hsa.GRCh38.0.0.1"]]$sources[["1000G"]]
  dest <- GAlist$dirs[["marker"]]
  files <- .gact_install_nygc_panels(dest, doi)
  GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success",
                         "Verified GRCh38 NYGC panels for AFR, AMR, EAS, EUR and SAS")
  row <- nrow(GAlist$downloads)
  GAlist$downloads$dest_file[row] <- dest
  GAlist$downloads$file_size_MB[row] <- round(sum(file.size(files)) / 1e6, 3)
  return(addLDRegions(GAlist))
 }
 if (identical(what, "ldetect")) return(addLDRegions(GAlist))
 if (isTRUE(.gact_version_metadata(GAlist$version)$local_build) &&
     !what %in% c("ensembl", "reactome", "string", "stitch", "gene_memberships")) {
  stop("Use buildMarkerDB() to build the ", GAlist$version,
       " marker catalog.")
 }

 # Ensure timeout and libcurl settings
 download_options <- options(download.file.method = "libcurl", url.method = "libcurl")
 on.exit(options(download_options), add = TRUE)

 # --------------------------------------------------------------------
 # Version-aware source lookup
 # --------------------------------------------------------------------
 source_map <- GAlist$metadata$sources %||% .gact_version_metadata(GAlist$version)$sources
 if (is.null(source_map) && identical(GAlist$version, "hsa.0.0.1"))
  source_map <- gact_versions[["hsa.GRCh37.0.0.1"]]$sources

 get_source <- function(what) {
  if (!is.null(source_map) && what %in% names(source_map)) {
   return(source_map[[what]])
  } else {
   return(NULL)
  }
 }

 # Helper for safe downloading + logging
 safe_download <- function(expr, what, source, urls, dest, success_msg, fail_msg) {
  dest <- normalizePath(dest, winslash = "/", mustWork = FALSE)
  tryCatch({
   eval(substitute(expr), envir = parent.frame())
   GAlist <- log_download(GAlist, what, source, paste(urls, collapse = "; "),
                          dest, "success", success_msg)
   return(GAlist)
  }, error = function(e) {
   GAlist <- log_download(GAlist, what, source, paste(urls, collapse = "; "),
                          dest, "failed", paste(fail_msg, e$message))
   return(GAlist)
  })
 }


 # --------------------------------------------------------------------
 # Annotation (Zenodo)
 # --------------------------------------------------------------------
 if (what == "annotation") {
  dest <- GAlist$dirs["gsets"]
  doi <- get_source("annotation")
  if (is.null(doi)) stop("No DOI or URL found for 'annotation' in version metadata.")
  message("Downloading annotation sets")
  GAlist <- safe_download({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   zipfile <- file.path(dest, "hsa.0.0.1.zip")
   Sys.sleep(1)
   unzip(zipfile, exdir = dest)
   GAlist$map <- readRDS(file.path(dest, "map.rds"))
  }, what, "Zenodo", doi, dest, "Annotation sets downloaded", "Annotation sets failed: ")
 }

 # --------------------------------------------------------------------
 # Marker information (Zenodo)
 # --------------------------------------------------------------------
 if (what == "marker") {
  dest <- GAlist$dirs["marker"]
  doi <- get_source("marker")
  if (is.null(doi)) stop("No DOI or URL found for 'marker' in version metadata.")
  message("Downloading marker information")
  GAlist <- safe_download({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   markers <- fread(file.path(dest, "markers.txt.gz"), data.table = FALSE)
   GAlist$rsids <- markers$rsids
   cpra <- paste(markers$chr, markers$pos, markers$ea, markers$nea, sep = "_")
   fwrite(data.frame(cpra = cpra), file = file.path(dest, "cpra.txt.gz"), col.names = FALSE)
  }, what, "Zenodo", doi, dest, "Marker data downloaded", "Marker data failed: ")
 }


 # --------------------------------------------------------------------
 # GSEA (Zenodo)
 # --------------------------------------------------------------------
 if (what == "gsea") {
  dest <- GAlist$dirs["gsea"]
  doi <- get_source("gsea")
  if (is.null(doi)) stop("No DOI or URL found for 'gsea' in version metadata.")
  message("Downloading GSEA summary statistics")
  GAlist <- safe_download({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
  }, what, "Zenodo", doi, dest, "GSEA statistics downloaded", "GSEA download failed: ")
 }

 # --------------------------------------------------------------------
 # GWAS summary statistics (Zenodo)
 # --------------------------------------------------------------------
 if (what == "gstat") {
  dest <- GAlist$dirs["gstat"]
  doi <- get_source("gstat")
  if (is.null(doi)) stop("No DOI or URL found for 'gstat' in version metadata.")
  message("Downloading GWAS summary statistics")
  GAlist <- safe_download({
   GAlist <- .gact_install_gwas_release(GAlist, doi)
  }, what, "Zenodo", doi, dest, "GWAS summary statistics downloaded", "GWAS download failed: ")
 }

 # --------------------------------------------------------------------
 # Bayesian statistics (Zenodo)
 # --------------------------------------------------------------------
 if (what == "gbayes") {
  dest <- GAlist$dirs["gbayes"]
  doi <- get_source("gbayes")
  if (is.null(doi)) stop("No DOI or URL found for 'gbayes' in version metadata.")
  message("Downloading Bayesian fine-mapping results")
  GAlist <- safe_download({
   download_zenodo(doi = doi, path = dest, parallel = TRUE)
   files <- list.files(dest, pattern = "^fit_blr_pruned_GWAS[0-9]+\\.rds$", full.names = TRUE)
   old_names <- basename(files)
   new_names <- gsub("^fit_blr_pruned_GWAS", "BLR", old_names)
   gwas_id <- sub("^fit_blr_pruned_(.*?)\\.rds$", "\\1", old_names)

   ok <- file.rename(from = files, to = file.path(dest, new_names))
   if (any(!ok)) warning("Some files could not be renamed.")

   meta <- read.csv2(file.path(GAlist$dirs["gstat"], "GWAS_information.csv"), row.names = 1)
   meta <- meta[intersect(rownames(meta), gwas_id), ]
   rownames(meta) <- gsub("GWAS", "BLR", rownames(meta))
   meta$file <- gsub("GWAS", "BLR", meta$file)
   write.csv2(meta, file.path(GAlist$dirs["gbayes"], "BLR_information.csv"), quote = TRUE)
  }, what, "Zenodo", doi, dest, "Bayesian results downloaded", "Bayesian download failed: ")
 }

 # --------------------------------------------------------------------
 # 1000 Genomes reference data (Zenodo)
 # --------------------------------------------------------------------
 if (what == "1000G") {
  dest <- GAlist$dirs["marker"]
  doi <- get_source("1000G")
  if (is.null(doi))
   stop("No DOI or URL found for '1000G' in version metadata.")

  message("Downloading 1000 Genomes reference panels (\u2248 several GB total)")

  GAlist <- safe_download({
   urls <- unlist(strsplit(doi, ";"))

   # Iterate through each DOI and download sequentially
   for (u in urls) {
    message("Downloading from Zenodo DOI: ", u)
    download_zenodo(doi = u, path = dest, parallel = FALSE)
   }

   # Find all ZIP files and unzip them
   zip_files <- list.files(dest, pattern = "\\.zip$", full.names = TRUE)
   for (z in zip_files) {
    message("Unzipping: ", basename(z))
    unzip(z, exdir = dest)
   }

   message("\u2705 1000 Genomes reference data successfully extracted")

  }, what, "Zenodo", doi, dest,
  "1000 Genomes reference data downloaded",
  "1000 Genomes download failed: ")
 }


 # --------------------------------------------------------------------
 # GTEx eQTL data (Google Cloud Storage)
 # --------------------------------------------------------------------
 if (what == "gtex") {
  dest <- GAlist$dirs["gtex"]
  urls <- get_source("gtex")
  if (is.null(urls))
   stop("No URL found for 'gtex' in version metadata.")

  message("\U0001f9ec Downloading GTEx eQTL datasets (\u2248 several GB total)")

  GAlist <- safe_download({
   urls <- unlist(strsplit(urls, ";"))
   dir.create(dest, recursive = TRUE, showWarnings = FALSE)

   # Iterate through each GTEx archive (v7, v8, etc.)
   for (u in urls) {
    fname <- basename(u)
    destfile <- file.path(dest, fname)

    message("\u2b07\ufe0f  Downloading: ", fname)
    download.file(u, destfile, mode = "wb")

    # Extract if it's a tar or tar.gz file
    if (grepl("\\.tar(\\.gz)?$", fname, ignore.case = TRUE)) {
     message("\U0001f4e6 Extracting: ", fname)
     untar(destfile, exdir = dest)
     # Optional cleanup of large tar files
     file.remove(destfile)
    } else {
     message("\u2139\ufe0f Skipping extraction (not a tar file): ", fname)
    }
   }

   message("\u2705 GTEx eQTL data successfully extracted to: ", dest)

  }, what, "GTEx (Google Cloud Storage)", urls, dest,
  "GTEx eQTL data downloaded",
  "GTEx eQTL download failed: ")
 }


 # --------------------------------------------------------------------
 # Optional data sources (STRING, STITCH, Ensembl, Reactome, DGIdb, GTEx, GWAS, DISEASES)
 # --------------------------------------------------------------------
 optional_resources <- list(
  ensembl      = get_source("ensembl"),
  string       = get_source("string"),
  stitch       = get_source("stitch"),
  reactome     = get_source("reactome"),
  dgi          = get_source("dgi"),
  #gtex         = get_source("gtex"),
  gwascatalog  = get_source("gwascatalog"),
  diseases     = get_source("diseases")
 )

 # Handle direct FTP/HTTP downloads for optional resources
 for (res in names(optional_resources)) {
  if (what == res && !is.null(optional_resources[[res]])) {

   urls <- unlist(strsplit(optional_resources[[res]], ";"))

   # ✅ Explicitly store DGIdb and ATC in drugdb/
   if (res %in% c("dgi", "atc")) {
    dest <- GAlist$dirs["drugdb"]
   } else if (!is.null(GAlist$dirs[[res]])) {
    dest <- GAlist$dirs[[res]]
   } else {
    dest <- file.path(GAlist$dbdir, res)
    dir.create(dest, recursive = TRUE, showWarnings = FALSE)
    message("Created missing directory: ", dest)
   }

   message("Downloading resource: ", res)

   #safe_download({
   # for (u in urls) {
   #  destfile <- file.path(dest, basename(u))
   #  download.file(u, destfile, mode = "wb")
   # }
   #}, res, res, urls, dest,
   #paste(res, "downloaded"),
   #paste(res, "failed: "))
  GAlist <- safe_download({
  for (u in urls) {
    destfile <- file.path(dest, basename(u))
    message("Downloading: ", basename(u))
    if(file.exists(destfile)) .Call(C_gact_private_file,destfile)
    download.file(u, destfile, mode = "wb")
  }

  # 🧠 Post-processing for Ensembl files
  if (res == "ensembl") {
    message("\U0001f527 Standardizing Ensembl filenames ...")

    files <- list.files(dest, pattern = "Homo_sapiens\\.|homo_sapiens\\.", full.names = TRUE)
    for (f in files) {
      base <- basename(f)
      new <- sub("^(H|h)omo_sapiens\\.", "", base)                 # remove prefix
      new <- sub("\\.\\d{8}(?=\\.gff\\.gz$)", "", new, perl = TRUE) # remove date suffix
      new <- sub("homo_sapiens\\.", "", new)                        # cleanup duplicate
      newpath <- file.path(dest, new)

      if (base != new) {
        message("Renaming: ", base, " \u2192 ", new)
        file.rename(f, newpath)
      }
    }
  }

}, res, res, urls, dest,
paste(res, "downloaded"),
paste(res, "failed: "))

  }
 }

 if (identical(what, "gene_memberships")) {
  doi <- gact_versions[["hsa.GRCh37.0.0.1"]]$sources$annotation
  dest <- GAlist$dirs[["gsets"]]
  stage <- tempfile(".gene-memberships-", tmpdir = GAlist$dirs[["download"]])
  if (!dir.create(stage)) stop("Cannot stage gene membership download.")
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  download_zenodo(doi, path = stage, parallel = TRUE)
  archive <- file.path(stage, "hsa.0.0.1.zip")
  files <- c("go.rds", "drug2ensg.rds")
  contents <- utils::unzip(archive, list = TRUE)$Name
  if (!all(files %in% contents)) stop("The annotation bundle is missing gene memberships.")
  utils::unzip(archive, files = files, exdir = dest, overwrite = FALSE)
  if (!all(file.exists(file.path(dest, files)))) stop("Could not extract gene memberships.")
  GAlist <- log_download(GAlist, what, "Zenodo", doi, dest, "success",
                         "GO and drug gene memberships extracted")
  GAlist$downloads$dest_file[nrow(GAlist$downloads)] <- dest
 }

 # --------------------------------------------------------------------
 # ATC classification (WHO)
 # --------------------------------------------------------------------
 if (what == "atc") {
  dest <- GAlist$dirs["drugdb"]
  url <- get_source("atc")
  if (is.null(url)) stop("No URL found for 'atc' in version metadata.")
  message("Downloading WHO ATC classification")
  GAlist <- safe_download({
   df <- fread(url, data.table = FALSE)
   atc <- list(code = df$atc_code, name = df$atc_name)
   names(atc$code) <- atc$name
   names(atc$name) <- atc$code
   saveRDS(atc, file.path(dest, "atc.rds"))
  }, what, "WHO ATC", url, dest, "ATC data downloaded", "ATC download failed: ")
 }

 return(GAlist)
}

.gact_install_gwas_release <- function(GAlist, doi) {
  gstat <- normalizePath(GAlist$dirs[["gstat"]], winslash = "/", mustWork = TRUE)
  inventory <- file.path(gstat, "GWAS_information.csv")
  guard <- .gact_gwas_guard(gstat)
  on.exit(.Call(C_gact_gwas_unlock, guard), add = TRUE)
  stage <- .gact_stage_gwas_transaction(gstat)
  on.exit(.gact_restore_gwas_transaction(stage), add = TRUE, after = FALSE)
  if (file.exists(inventory))
    stop("A GWAS inventory already exists. Use a new database to install a published study collection.")

  inputs <- file.path(stage, "release")
  if (!dir.create(inputs)) stop("Cannot stage the published GWAS collection.")
  download_zenodo(doi = doi, path = inputs, parallel = TRUE)
  staged <- GAlist
  staged$dirs[["gstat"]] <- inputs
  staged <- .gact_read_downloaded_studies(staged)
  declared <- staged$study$file
  if (!length(declared)) declared <- staged$study$id
  if (!any(!is.na(staged$studyfiles)) ||
      any(is.na(staged$studyfiles) & !is.na(declared) & nzchar(declared)))
    stop("The published study inventory has missing summary files.")
  files <- list.files(inputs, full.names = TRUE)
  if (any(dir.exists(files))) stop("Unexpected directory in the published GWAS collection.")
  destinations <- file.path(gstat, basename(files))
  existing <- file.exists(destinations)
  if (any(existing)) {
    actual <- unname(tools::md5sum(destinations[existing]))
    expected <- unname(tools::md5sum(files[existing]))
    if (anyNA(actual) || anyNA(expected) || !identical(actual, expected))
      stop("Published collection conflicts with files already present in gstat.")
  }
  .gact_record_gwas_transaction(stage,
    list(inventory = inventory, destinations = destinations[!existing]))
  suspendInterrupts({
    for (i in which(!existing))
      .publish_gwas_import_file(files[i], destinations[i])
    .gact_commit_gwas_transaction(stage, destinations, gstat)
  })
  staged$dirs <- GAlist$dirs
  present <- !is.na(staged$studyfiles)
  staged$studyfiles[present] <- file.path(gstat, basename(staged$studyfiles[present]))
  staged
}




#' Log downloaded files in the GACT database structure
#'
#' Records one row per successfully downloaded (or failed) file in
#' `GAlist$downloads`. Each entry includes file metadata such as URL,
#' destination path, file size, and timestamp.
#'
#' This function supports multiple URLs: if `urls` contains a semicolon-separated
#' string or a character vector of URLs, one entry is created for each file.
#' It appends new entries to any existing `GAlist$downloads` table.
#'
#' @param GAlist A GACT database list object, typically created by
#'   [createDB()] and updated by [downloadDB()].
#' @param what Character string indicating the dataset name
#'   (e.g. `"ensembl"`, `"string"`, `"gstat"`).
#' @param source Character string describing the data source
#'   (e.g. `"Zenodo"`, `"Ensembl FTP"`, `"DGIdb"`).
#' @param urls Character vector or semicolon-separated string of download URLs
#'   or DOIs corresponding to the files being logged.
#' @param dest_path Character string giving the directory where the files are
#'   downloaded.
#' @param status Character string describing the result of the download,
#'   typically `"success"` or `"failed"`.
#' @param message Optional character string with additional information or
#'   error message.
#'
#' @return The updated `GAlist` object with a data frame `GAlist$downloads`
#'   containing one row per file and the following columns:
#'   \itemize{
#'     \item `what` — dataset identifier
#'     \item `source` — data source
#'     \item `url` — download URL or DOI
#'     \item `dest_file` — destination file path
#'     \item `file_size_MB` — file size in megabytes (if found)
#'     \item `status` — `"success"` or `"failed"`
#'     \item `message` — optional descriptive message
#'     \item `date_downloaded` — timestamp of logging
#'   }
#'
#' @examples
#' \dontrun{
#' GAlist <- list(dbdir = tempdir())
#' GAlist <- log_download(
#'   GAlist,
#'   what = "ensembl",
#'   source = "Ensembl FTP",
#'   urls = c("https://ftp.ensembl.org/pub/release-109/gtf/homo_sapiens/Homo_sapiens.GRCh38.109.gtf.gz"),
#'   dest_path = file.path(GAlist$dbdir, "ensembl"),
#'   status = "success",
#'   message = "Downloaded GTF successfully"
#' )
#' }
#'
#' @export
log_download <- function(GAlist, what, source, urls, dest_path, status, message = "") {
 # Handle multiple URLs
 if (length(urls) == 1) urls <- strsplit(urls, ";")[[1]]
 urls <- trimws(urls)

 entries <- lapply(urls, function(u) {
  dest_file <- file.path(dest_path, basename(u))
  size <- if (file.exists(dest_file)) file.info(dest_file)$size / 1e6 else NA
  data.frame(
   what = what,
   source = source,
   url = u,
   dest_file = dest_file,
   file_size_MB = round(size, 3),
   status = status,
   message = message,
   date_downloaded = Sys.time(),
   stringsAsFactors = FALSE
  )
 })

 entry_df <- do.call(rbind, entries)

 if (!"downloads" %in% names(GAlist) || is.null(GAlist$downloads)) {
  GAlist$downloads <- entry_df
 } else {
  GAlist$downloads <- rbind(GAlist$downloads, entry_df)
 }

 return(GAlist)
}


#' Check which GACT database components are downloaded and complete
#'
#' Compares expected GACT directories with on-disk files and download logs.
#' Handles unpacked bundles like annotation stored in gsets/, and shared folders
#' like drugdb/ for dgi and atc datasets.
#'
#' @param GAlist A GACT database list created by [createDB()] and updated by [downloadDB()].
#' @param min_size_MB Minimum total size (in MB) to consider a dataset complete.
#' @param verbose Logical; if TRUE, prints a summary table.
#'
#' @return A data.frame summarizing download status per dataset.
#' @export
check_downloads <- function(GAlist, min_size_MB = 0.5, verbose = TRUE) {

 if (is.null(GAlist$dirs))
  stop("GAlist must contain a 'dirs' element from createDB().")

 # Expected datasets to check
 expected <- c(
  "annotation", "marker", "gsea", "gstat", "gbayes",
  "ensembl", "string", "stitch", "reactome",
  "dgi", "gtex", "gwascatalog", "atc"
 )

 # Map datasets to their actual storage folders
 folder_map <- c(
  annotation  = "gsets",
  dgi         = "drugdb",
  atc         = "drugdb",
  gwascatalog = "gwascatalog" # manually created in downloadDB
 )

 # Function to resolve correct folder path for each dataset
 get_path <- function(w) {
  if (w %in% names(folder_map)) {
   return(file.path(GAlist$dbdir, folder_map[[w]]))
  }
  if (w %in% names(GAlist$dirs)) {
   return(GAlist$dirs[[w]])
  }
  file.path(GAlist$dbdir, w)
 }

 logdf <- GAlist$downloads %||% NULL

 results <- data.frame(
  what = expected,
  path = vapply(expected, get_path, FUN.VALUE = character(1)),
  n_files = NA_integer_,
  total_size_MB = NA_real_,
  in_log = FALSE,
  exists = FALSE,
  large_enough = FALSE,
  status = "\u274c missing",
  stringsAsFactors = FALSE
 )

 # Loop over each dataset
 for (i in seq_along(expected)) {
  w <- expected[i]
  path <- results$path[i]

  if (!dir.exists(path)) next

  # --- Special case: annotation unpacked ZIP in gsets/ ---
  if (w == "annotation") {
   core <- file.path(path, "map.rds")
   if (file.exists(core)) {
    files <- list.files(path, full.names = TRUE)
    results$n_files[i] <- length(files)
    results$total_size_MB[i] <- sum(file.info(files)$size, na.rm = TRUE) / 1e6
    results$exists[i] <- TRUE
    results$large_enough[i] <- results$total_size_MB[i] >= min_size_MB
   }
   next
  }

  # --- Standard case ---
  files <- list.files(path, full.names = TRUE, recursive = TRUE)
  n <- length(files)
  total <- if (n > 0) sum(file.info(files)$size, na.rm = TRUE) / 1e6 else 0

  results$n_files[i] <- n
  results$total_size_MB[i] <- round(total, 2)
  results$exists[i] <- n > 0
  results$large_enough[i] <- total >= min_size_MB
 }

 # --- Mark datasets with successful log entries ---
 if (!is.null(logdf)) {
  results$in_log <- vapply(
   results$what,
   function(w) any(logdf$what == w & grepl("success", logdf$status, ignore.case = TRUE)),
   FUN.VALUE = logical(1)
  )
 }

 # --- Final status assignment ---
 results$status <- ifelse(
  results$exists & results$large_enough & results$in_log, "\u2705 complete",
  ifelse(results$exists & results$large_enough, "\u26a0\ufe0f no log entry",
         ifelse(results$exists, "\u26a0\ufe0f too small", "\u274c missing"))
 )

 # --- Print summary ---
 if (verbose) {
  cat("\n\U0001f4e6 GACT download status summary:\n")
  print(results[, c("what", "n_files", "total_size_MB", "in_log", "status")], row.names = FALSE)
 }

 invisible(results)
}

# Small helper (NULL coalescing)
`%||%` <- function(x, y) if (!is.null(x)) x else y


#' Get data from a Zenodo archive

#' Download files from a Zenodo archive using a DOI
#' Original version authors see below - modified by Peter Sørensen
#'
#' @author Hans Van Calster, \email{hans.vancalster@@inbo.be}
#' @author Floris Vanderhaeghe, \email{floris.vanderhaeghe@@inbo.be}
#'
#' @param doi The DOI of the Zenodo record
#' @param path Destination path for downloaded files (default: current directory)
#' @param parallel Logical, whether to download files in parallel (default: TRUE)
#' @param quiet Logical, whether to suppress messages (default: FALSE)
#' @importFrom stringr str_remove str_split str_match
#' @importFrom curl curl_fetch_memory curl_download
#' @importFrom jsonlite fromJSON
#' @importFrom tools md5sum
#' @importFrom utils tail
#' @noRd
download_zenodo <- function(doi, path = ".", parallel = FALSE, quiet = FALSE, max_tries = 3) {
 if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Please install the 'jsonlite' package.")
 if (!requireNamespace("curl", quietly = TRUE)) stop("Please install the 'curl' package.")

 if (!is.character(doi) || length(doi) != 1) stop("Argument 'doi' must be a single character string.")
 if (!is.character(path) || length(path) != 1) stop("Argument 'path' must be a single character string.")
 if (!dir.exists(path)) stop("Directory does not exist: ", path)
 if (!is.logical(parallel) || length(parallel) != 1) stop("'parallel' must be TRUE or FALSE.")
 if (!is.logical(quiet) || length(quiet) != 1) stop("'quiet' must be TRUE or FALSE.")

 record_id <- sub("^10\\.5281/zenodo\\.", "", doi)
 zenodo_api_url <- paste0("https://zenodo.org/api/records/", record_id)
 response <- curl::curl_fetch_memory(zenodo_api_url)
 content <- jsonlite::fromJSON(rawToChar(response$content))

 file_urls <- content$files$links$self
 filenames <- basename(content$files$key)
 destfiles <- file.path(path, filenames)
 file_md5s <- vapply(strsplit(content$files$checksum, ":"), function(x) x[2], character(1))
 file_sizes <- content$files$size

 total_size <- sum(file_sizes)
 num_files <- length(filenames)

 message("Zenodo record contains ", num_files, " file(s), total size: ",
         format(structure(total_size, class = "object_size")), "\n")

 safe_download <- function(url, destfile, expected_md5, quiet) {
  for (i in seq_len(max_tries)) {
   try({
    curl::curl_download(url, destfile, quiet = quiet)
    md5 <- tolower(trimws(unname(tools::md5sum(destfile))))
    if (identical(md5, expected_md5)) {
     if (!quiet) message(basename(destfile), " download complete and verified (md5: ", md5, ")")
     return(TRUE)
    }
   }, silent = TRUE)
   if (file.exists(destfile)) file.remove(destfile)
   if (!quiet) message("Retrying ", basename(destfile), " (attempt ", i, " of ", max_tries, ")")
   Sys.sleep(2 ^ i)
  }
  stop("Download failed after ", max_tries, " attempts: ", basename(destfile))
 }

 message("Downloading sequentially...")
 for (i in seq_along(file_urls))
  safe_download(file_urls[i], destfiles[i], file_md5s[i], quiet)

 message("\nAll files downloaded and verified successfully.")
}

# download_zenodo <- function(doi, path = ".", parallel = FALSE, quiet = FALSE) {
#  # Validate input arguments
#  assert_that(is.string(doi), is.string(path))
#  assert_that(is.flag(parallel), noNA(parallel), is.flag(quiet), noNA(quiet))
#
#  # Ensure the directory exists
#  stopifnot(dir.exists(path))
#
#  # Remove DOI prefix and fetch record details from Zenodo
#  record_id <- str_remove(doi, "10.5281/zenodo.")
#  zenodo_api_url <- paste0("https://zenodo.org/api/records/", record_id)
#  response <- curl_fetch_memory(zenodo_api_url)
#  content <- fromJSON(rawToChar(response$content))
#
#  # Extract file information
#  file_urls <- content$files$links$self
#  filenames <- basename(content$files$key)
#  destfiles <- file.path(path, filenames)
#  file_md5s <- content$files$checksum
#
#
#  # Calculate total file size and number of files
#  total_size <- sum(content$files$size)
#  num_files <- length(filenames)
#
#   # Download files (either in parallel or sequentially)
#  if (parallel && length(file_urls) > 1) {
#   curl::multi_download(urls = file_urls, destfiles = destfiles, progress = !quiet)
#  } else {
#   mapply(curl_download, file_urls, destfiles, MoreArgs = list(quiet = quiet))
#  }
#
#  # Verify file integrity
#  if (!quiet) message("\nVerifying file integrity...\n")
#  for (i in seq_along(file_urls)) {
#   expected_md5 <- str_split(file_md5s[i], ":")[[1]][2]
#   verify_file_integrity(filenames[i], destfiles[i], expected_md5, quiet)
#  }
# }

#' Verify the integrity of a downloaded file
#'
#' @param filename Name of the file
#' @param destfile Path to the downloaded file
#' @param expected_md5 Expected MD5 checksum
#' @param quiet Logical, whether to suppress messages
#' @return None
#' @noRd

verify_file_integrity <- function(filename, destfile, expected_md5, quiet) {

 computed_md5 <- unname(md5sum(destfile))

 # Ensure both MD5 strings are in the same format
 computed_md5 <- tolower(trimws(computed_md5))
 expected_md5 <- tolower(trimws(expected_md5))

 if (identical(computed_md5, expected_md5)) {
  if (!quiet) {
   message(filename, " was downloaded and its integrity verified (md5sum: ", computed_md5, ")")
  }
 } else {
  warning("Incorrect download! md5sum ", computed_md5, " for file ", filename, " does not match the expected md5sum ", expected_md5)
 }
}

#######################################################################################
# Function used for creating the GACT database
#######################################################################################
#'
#' Create the database Genomic Association of Complex Traits (GACT)
#'
#' @description
#' The `gact` function is designed for establishing and populating a comprehensive
#' database focused on genomic associations with complex traits. This function serves
#' two primary roles: infrastructure creation and data acquisition. It facilitates the
#' assembly of a structured repository encompassing single marker associations,
#' rigorously curated to ensure high-quality data. Beyond individual genetic markers,
#' the function integrates a broad spectrum of genomic entities, encompassing genes,
#' proteins, and an array of complexes (chemical, protein) as well as various
#' biological pathways. This integration aims to provide a holistic view of genomic
#' associations and their multifaceted relationships in the context of complex traits.
#'
#' @param GAlist An existing database list for createSets, or the directory
#'   of a complete trusted linked GRCh38 release for install.
#' @param version Database identifier from `list_gact_versions()`. Use
#'   `task = "open"` for the independent `"hsa.grch38.0.0.2.research"` database.
#'   The default task opens an installed `"hsa.grch38.0.0.1.research"` in dbdir.
#'   Omit for `task = "createSets"` with an existing descriptor.
#' @param task `"download"` installs a published release. `"build"` creates a
#'   new release with marker and annotation sets. `"createSets"` builds sets
#'   in an existing GAlist. Use "install" with GAlist set to a trusted
#'   prepared GRCh38 linked release directory, or "open" to reopen.
#'   Use "select" to register or switch a compatible resource on an opened
#'   database. Use "pin" to save the selection and "open" with GAlist set
#'   to the trusted descriptor path for replay.
#' @param hardlink Use same-filesystem links for immutable numerical payloads
#'   during installation. Keep both copies immutable. Defaults to FALSE.
#' @param resource For task "select", a resource name from inventoryDB.
#' @param release Explicit resource release, or a new analysis name for task "pin".
#' @param source Optional prepared local input for a new release. Omit to switch back.
#' @param retain For "pin", retain the appendable GWAS collection for exact restart.
#' @param dbdir The directory where the database should be stored, by default the current working directory.
#' @param timeout Download timeout in seconds for the published release.
#' @param workers Number of chromosomes to process concurrently for gnomAD
#'   lookup preparation in a GRCh38 build. Defaults to 1.
#' @details A build uses the published marker backbone for GRCh37 and
#'   runs [buildMarkerDB()] for GRCh38 using prepared chromosome tables and
#'   prepares the GRCh37 to GRCh38 reference with [buildLiftoverMap()].
#'   It looks under `dbdir` and its parent for `reference/prepared_grch38`,
#'   `prepared_grch38` or `reference/grch38-prep.*/tables`. If no complete
#'   set exists, it downloads verified inputs with [downloadReferenceInputs()]
#'   and runs [prepareIGSRMarkers()] for each missing autosome. The automatic
#'   preparation requires gsim with `gsim_scan_vcf()` and caches the results in
#'   `dbdir/reference/grch38-prep.auto/tables` for retries. The finished
#'   release contains the prepared tables and matching gnomAD lookups under
#'   `GAlist$dirs[["reference"]]`, ready for [packageReference()].
#'   The build prepares Ensembl, regulatory, Reactome,
#'   STRING, STITCH, GO, and drug marker sets. GO and drug gene memberships
#'   come from the published annotation bundle. Both builds save their GAlist
#'   in the new version directory and report the final marker count and path.
#'
#' @return A GAlist, or the saved descriptor path for task "pin".
#'
#' @import data.table
#'
#' @examples
#' \dontrun{
#' GAlist <- gact(version = "hsa.GRCh37.0.0.1", task = "build")
#' GAlist <- gact(version = "hsa.GRCh38.0.0.1", task = "build")
#' }
#'
#' @importFrom R.utils gzip
#' @export
#'
gact <- function(GAlist=NULL, version=NULL, task="download",
                 dbdir=NULL, timeout=3000, workers=1L, hardlink=FALSE,
                 resource=NULL, release=NULL, source=NULL, retain=FALSE) {

 if (is.null(dbdir)) dbdir <- getwd()
 task <- match.arg(task, c("download", "build", "createSets", "install", "open","select","pin"))
 if (task %in% c("select","pin"))
   return(.gact_select(GAlist,task,resource,release,source,retain))
 if (task=="open" && is.character(GAlist) && length(GAlist)==1L) {
   path <- normalizePath(GAlist,winslash="/",mustWork=TRUE)
   stamp <- .gact_gwas_stamp(path)
   ga <- readRDS(path)
   stopifnot(identical(stamp,.gact_gwas_stamp(path)))
   if (!isTRUE(ga$metadata$pinned) && !isTRUE(ga$metadata$linked) &&
       identical(path,file.path(ga$dbdir,paste0("GAlist_",ga$version,".rds"))))
     attr(ga,"descriptor_stamp") <- stamp
   return(.open_gact_resources(ga,FALSE))
 }
 if (task == "createSets") {
  if (!is.list(GAlist) || is.null(GAlist$dirs))
   stop("Supply an existing GAlist for task = 'createSets'.")
  GAlist <- createSetsDB(GAlist)
  GAlist <- createMarkerSetsDB(GAlist, what = c("reactome", "string"))
  return(GAlist)
 }
 if (is.null(version))
  stop("Please provide a database version (e.g. version = 'hsa.GRCh37.0.0.1').\n",
       "Tip: Run list_gact_versions() to see available versions.")

 # ------------------------------------------------------------------
 # ✅ Check version exists before creating anything
 # ------------------------------------------------------------------
 if (!exists("gact_versions", inherits = TRUE)) {
  stop("No version metadata ('gact_versions') found in your environment.\n",
       "This usually means the gact package is not fully loaded.")
 }

 available_versions <- names(gact_versions)
 version_metadata <- .gact_version_metadata(version)
 if (is.null(version_metadata)) {
  stop(
   paste0(
    "Version '", version, "' is not defined in gact_versions.\n",
    "Available versions are: ", paste(available_versions, collapse = ", "), "\n",
    "Tip: Run list_gact_versions() to view supported database versions."
   )
  )
 }

 if (task == "install") {
  version <- unname(version)
  if (!version %in% c("hsa.GRCh38.0.0.1", .research2_version))
   stop("Prepared installation requires hsa.GRCh38.0.0.1 or ", .research2_version, ".")
  if (identical(version, .research2_version) && !identical(hardlink, FALSE))
   stop("The independent research installation requires hardlink = FALSE.")
  return(.install_prepared(GAlist, dbdir, version, hardlink))
 }
 if (task == "open" && !isTRUE(version_metadata$linked)) {
  root <- normalizePath(file.path(dbdir, version), winslash="/", mustWork=TRUE)
  descriptor <- file.path(root, paste0("GAlist_", version, ".rds"))
  stamp <- .gact_gwas_stamp(descriptor)
  ga <- readRDS(descriptor)
  stopifnot(identical(stamp,.gact_gwas_stamp(descriptor)))
  attr(ga,"descriptor_stamp") <- stamp
  if (!identical(ga$version, version) ||
      !identical(normalizePath(ga$dbdir, winslash="/", mustWork=TRUE), root))
   stop("Descriptor does not belong to this database.")
  return(.open_gact_resources(ga, FALSE))
 }
 if (isTRUE(version_metadata$linked)) {
  if (task == "build") stop("Use registerResearchDB() with existing aligned resources.")
  return(openResearchDB(file.path(dbdir, version)))
 }
 if (identical(task, "build")) return(.gact_build_release(version, dbdir, workers))

 if(task=="download") {
  if (isTRUE(version_metadata$local_build)) {
   stop("Use buildMarkerDB() to build the ", version,
        " catalog from prepared inputs.")
  }
  GAlist <- createDB(version=version, dbdir=dbdir)

  download_options <- options(download.file.method = "libcurl", url.method = "libcurl", timeout = timeout)
  on.exit(options(download_options), add = TRUE)

  # Step 2: Download data from database:

  # default version of gact
  GAlist <- downloadDB(GAlist=GAlist, what="annotation")
  GAlist <- downloadDB(GAlist=GAlist, what="marker")
  GAlist <- downloadDB(GAlist=GAlist, what="gsea")
  GAlist <- downloadDB(GAlist=GAlist, what="gstat")
  GAlist <- downloadDB(GAlist=GAlist, what="gbayes")
  GAlist <- downloadDB(GAlist=GAlist, what="atc")
  GAlist <- downloadDB(GAlist=GAlist, what="dgi")

 }
 return(GAlist)
}

.gact_build_release <- function(version, dbdir, workers) {
 workers <- .gact_reference_workers(workers)
 download_options <- options(c("download.file.method", "url.method", "timeout"))
 on.exit(options(download_options), add = TRUE)
 if (!dir.exists(dbdir) && !dir.create(dbdir, recursive = TRUE))
  stop("Cannot create database parent directory: ", dbdir)
 dbdir <- normalizePath(dbdir, winslash = "/", mustWork = TRUE)
 target <- file.path(dbdir, version)
 if (file.exists(target)) stop("Database already exists: ", target)
 message("Building ", version, " at ", target)
 stage <- tempfile(".gact-build-", tmpdir = dbdir)
 if (!dir.create(stage, mode = "0700")) stop("Cannot stage the database build.")
 on.exit(unlink(stage, recursive = TRUE), add = TRUE)

 if (.gact_version_metadata(version)$build == "GRCh38") {
  tables <- .gact_grch38_marker_tables(dbdir)
  if (is.null(tables)) {
   tables <- .gact_prepare_grch38_marker_tables(file.path(dbdir, "reference"), workers)
  } else {
   message("Using prepared GRCh38 chromosome tables at ", tables)
  }
  ga <- buildMarkerDB(tables, dbdir = stage)
  message("Preparing the GRCh37 to GRCh38 liftover map.")
  buildLiftoverMap(ga)
 } else {
  ga <- downloadDB(createDB(version, stage), what = "marker")
  if (!length(ga$rsids) || !file.exists(file.path(ga$dirs[["marker"]], "cpra.txt.gz")))
   stop("Could not install the GRCh37 marker backbone.")
 }

 ensembl_urls <- strsplit(ga$metadata$sources$ensembl, ";", fixed = TRUE)[[1L]]
 assembly_file <- grepl(paste0(".", ga$metadata$build, "."), basename(ensembl_urls), fixed = TRUE)
 id_crosswalk <- endsWith(ensembl_urls, ".entrez.tsv.gz")
 ga$metadata$sources$ensembl <- paste(ensembl_urls[assembly_file | id_crosswalk], collapse = ";")
 for (resource in c("ensembl", "reactome", "string", "stitch", "gene_memberships")) {
  ga <- downloadDB(ga, what = resource)
  failed <- ga$downloads$what == resource & ga$downloads$status == "failed"
  if (any(failed))
   stop("Could not download ", resource, ": ", ga$downloads$message[which(failed)[1L]])
 }
 ga <- createSetsDB(ga, what = c("ensembl", "gene", "functional", "regulatory",
                                 "marker", "gene_annotation"))
 outputs <- paste0(c("ensg2rsids", "genesplus_annotation", "ensr2rsids", "reg2rsids",
                     "reactome2rsids", "string2rsids", "stitch2rsids", "go2rsids",
                     "drug2rsids", "drug2string2rsids"), ".rds")
 gsets <- ga$dirs[["gsets"]]
 missing <- outputs[!file.exists(file.path(gsets, outputs))]
 if (length(missing) || !length(ga$map$ensp2ensg))
  stop("Incomplete annotation build. Missing outputs: ",
       paste(c(missing, if (!length(ga$map$ensp2ensg)) "Ensembl ID maps"), collapse = ", "))
 saveRDS(ga$map, file.path(gsets, "map.rds"))

 staged_db <- ga$dbdir
 rebase <- function(path) {
  is_local <- startsWith(path, paste0(staged_db, "/"))
  path[is_local] <- paste0(target, substring(path[is_local], nchar(staged_db) + 1L))
  path
 }
 ga$dbdir <- target
 ga$dirs[] <- rebase(ga$dirs)
 ga$downloads$dest_file <- rebase(ga$downloads$dest_file)
 if (length(ga$ldRegions[[ga$assembly]])) {
  ga$ldRegions[[ga$assembly]] <- lapply(ga$ldRegions[[ga$assembly]], function(region) {
   region$file <- rebase(region$file)
   region
  })
 }
 saveRDS(ga, file.path(staged_db, paste0("GAlist_", version, ".rds")))
 if (file.exists(target) || !file.rename(staged_db, target))
  stop("Cannot publish database at ", target)
 message("Database ready at ", target, " (",
         format(length(ga$rsids), big.mark = ",", scientific = FALSE), " markers).")
 ga
}

#' Create GACT database directory structure
#'
#' Initializes the directory tree used by downloadDB() and other GACT functions.
#'
#' @param version Character; name or version of the database (e.g., "v0.1").
#' @param dbdir Character; parent directory path in which the version folder will be created.
#'
#' @return A list (GAlist) containing the database version, base directory,
#'         directory paths (GAlist$dirs), including reference and results at the database root,
#'         and feature names. LD/eigen references remain under marker.
#' @export
createDB <- function(version = NULL, dbdir = NULL) {
 if (identical(version, "hsa.grch38.0.0.1.research"))
  stop("Use registerResearchDB() with existing aligned resources.")
 if (!is.character(version) || length(version) != 1L || is.na(version) ||
     !nzchar(version) || version %in% c(".", "..") || grepl("[/\\\\:]", version))
  stop("Supply a single directory name using the version argument.")
 if (is.null(dbdir)) dbdir <- getwd()

 # Normalize and check directory path
 dbdir <- normalizePath(file.path(dbdir, version), winslash = "/", mustWork = FALSE)
 if (file.exists(dbdir)) stop(paste("Directory:", dbdir, "already exists"))

 # Create database directory structure
 if (!dir.create(dbdir, recursive = TRUE)) stop("Cannot create database directory: ", dbdir)
 dbdir <- normalizePath(dbdir, winslash = "/", mustWork = TRUE)
 dirnames <- c(
  "glist", "gstat", "gsets", "gsea", "gbayes", "gtex", "gwas", "ldsc",
  "marker", "drugdb", "download", "script", "vep", "recipes", "results", "reference",
  # optional resources
  "ensembl", "string", "stitch", "reactome", "dgi", "gwascatalog", "diseases"
 )
 dirs <- setNames(file.path(dbdir, dirnames), dirnames)
 made <- vapply(dirs, dir.create, logical(1))
 if (!all(made)) stop("Cannot create database directories: ", paste(dirs[!made], collapse = ", "))

 # Initialize GAlist
 features <- c("Markers", "Genes", "Proteins", "GO", "Pathways",
               "ProteinComplexes", "ChemicalComplexes", "GTEx", "GWAS")
 GAlist <- list(version = version, dbdir = dbdir, dirs = dirs, features = features)

 # Attach version metadata
 GAlist$metadata <- .gact_version_metadata(version)
 if (!is.null(GAlist$metadata)) {
  if (isTRUE(GAlist$metadata$local_build)) {
   GAlist$assembly <- GAlist$metadata$build
   GAlist$features <- c("Markers", "GWAS")
  }
  if (isTRUE(GAlist$metadata$bundled_ld_regions))
   GAlist <- downloadDB(GAlist, what = "ldetect")
 } else {
  warning("Version metadata not found in gact_versions for version: ", version)
 }

 message("\u2705 Database directory created at: ", dbdir)
 return(GAlist)
}



#' Metadata describing available GACT database versions and sources
#'
#' This list defines all database versions available within GACT, including
#' species, description, creation date, and the corresponding data sources
#' (DOIs or URLs) for each component. These are used by [downloadDB()] to
#' resolve download targets.
#'
#' @keywords internal
gact_versions <- list(
 "hsa.GRCh37.0.0.1" = list(
  species = "Homo sapiens",
  build = "GRCh37",
  bundled_ld_regions = TRUE,
  description = "Default GACT human database release 0.0.1",
  created = "2025-11-06",
  sources = list(
   # Core Zenodo resources
   annotation = "10.5281/zenodo.14234857",
   marker     = "10.5281/zenodo.10462385",
   gsea       = "10.5281/zenodo.10462484",
   gstat      = "10.5281/zenodo.10462495",
   gbayes     = "10.5281/zenodo.10462421",

   # Drug classification
   atc = "https://www.dropbox.com/s/n5ehglmhhs0kcue/WHO%20ATC-DDD%202023-03-28.csv?dl=1",

   # Optional reference data
   ensembl = paste(
    "https://ftp.ensembl.org/pub/release-109/tsv/homo_sapiens/Homo_sapiens.GRCh38.109.entrez.tsv.gz",
    "https://ftp.ensembl.org/pub/release-109/regulation/homo_sapiens/homo_sapiens.GRCh38.Regulatory_Build.regulatory_features.20221007.gff.gz",
    "https://ftp.ensembl.org/pub/release-109/gtf/homo_sapiens/Homo_sapiens.GRCh38.109.gtf.gz",
    "https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz",
    "https://ftp.ensembl.org/pub/grch37/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz",
    "https://ftp.ensembl.org/pub/grch37/release-113/regulation/homo_sapiens/homo_sapiens.GRCh37.Regulatory_Build.regulatory_features.20201218.gff.gz",
    sep = ";"
   ),

   string = "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz",

   stitch = "http://stitch.embl.de/download/protein_chemical.links.v5.0/9606.protein_chemical.links.v5.0.tsv.gz",

   reactome = paste(
    "https://reactome.org/download/current/ReactomePathways.txt",
    "https://reactome.org/download/current/Ensembl2Reactome.txt",
    sep = ";"
   ),

   dgi = paste(
    "https://www.dgidb.org/data/2023-Dec/interactions.tsv",
    "https://www.dgidb.org/data/2023-Dec/genes.tsv",
    "https://www.dgidb.org/data/2023-Dec/drugs.tsv",
    "https://www.dgidb.org/data/2023-Dec/categories.tsv",
    sep = ";"
   ),

   gtex = paste(
    "https://storage.googleapis.com/adult-gtex/bulk-qtl/v7/single-tissue-cis-qtl/GTEx_Analysis_v7_eQTL.tar.gz",
    "https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL.tar",
    sep = ";"
   ),

   gwascatalog = paste(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-studies.tsv",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip",
    "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-ancestry.tsv",
    sep = ";"
   ),

   diseases = paste(
    "https://download.jensenlab.org/human_disease_textmining_full.tsv",
    "https://download.jensenlab.org/human_disease_textmining_filtered.tsv",
    "https://download.jensenlab.org/human_disease_knowledge_full.tsv",
    "https://download.jensenlab.org/human_disease_knowledge_filtered.tsv",
    "https://download.jensenlab.org/human_disease_experiments_full.tsv",
    "https://download.jensenlab.org/human_disease_experiments_filtered.tsv",
    "https://download.jensenlab.org/human_disease_integrated_full.tsv",
    sep = ";"
   ),

   # 1000 Genomes reference panels (Zenodo)
   `1000G` = paste(
    "10.5281/zenodo.10462403",  # 1000G_EUR_Phase3_plink.zip
    "10.5281/zenodo.14141438",  # g1000_eur.zip
    "10.5281/zenodo.14141523",  # g1000_eas.zip
    "10.5281/zenodo.14141597",  # g1000_sas.zip
    "10.5281/zenodo.14141774",  # g1000_afr.zip
    "10.5281/zenodo.14141885",  # g1000_amr.zip
    sep = ";"
   )


  )
 ),
 "hsa.GRCh38.0.0.1" = list(
  species = "Homo sapiens",
  build = "GRCh38",
  bundled_ld_regions = TRUE,
  local_build = TRUE,
  description = "Locally built GRCh38 human marker and annotation database",
  created = "2026-11-16",
  sources = list(
   `1000G` = "10.5281/zenodo.24292610",
   gtex = "https://storage.googleapis.com/adult-gtex/",
   ensembl = paste(
    "https://ftp.ensembl.org/pub/release-109/tsv/homo_sapiens/Homo_sapiens.GRCh38.109.entrez.tsv.gz",
    "https://ftp.ensembl.org/pub/release-109/gtf/homo_sapiens/Homo_sapiens.GRCh38.109.gtf.gz",
    "https://ftp.ensembl.org/pub/release-109/regulation/homo_sapiens/homo_sapiens.GRCh38.Regulatory_Build.regulatory_features.20221007.gff.gz",
    sep = ";"
   )
  )
 )
)

# Interaction and pathway sources use stable identifiers for both assemblies.
shared_resources <- c("reactome", "string", "stitch")
gact_versions[["hsa.GRCh38.0.0.1"]]$sources[shared_resources] <-
 gact_versions[["hsa.GRCh37.0.0.1"]]$sources[shared_resources]
rm(shared_resources)
gact_versions[["hsa.grch38.0.0.1.research"]] <- utils::modifyList(
 gact_versions[["hsa.GRCh38.0.0.1"]],
 list(created = "2026-12-30", linked = TRUE, description = "Local shared GRCh38 research collection"))

.research2_version <- "hsa.grch38.0.0.2.research"
gact_versions[[.research2_version]] <- utils::modifyList(
 gact_versions[["hsa.GRCh38.0.0.1"]],
 list(created = "2026-12-30",
      description = "Independent GRCh38 research database with default EUR LD and all packed panels"))

.gact_version_metadata <- function(version) {
 if (!is.character(version) || length(version) != 1L || is.na(version)) return(NULL)
 gact_versions[[version]]
}

.gact_catalog_build <- function(GAlist, build = NULL) {
 # Older saved GRCh37 descriptors may predate the build field.
 release <- .gact_version_metadata(GAlist$version)$build
 if (identical(GAlist$version, "hsa.0.0.1")) release <- "GRCh37"
 builds <- unique(c(build, release, GAlist$assembly, GAlist$metadata$build,
                    GAlist$metadata$catalog$build))
 if (length(builds) > 1L || any(!builds %in% c("GRCh37", "GRCh38")))
  stop("Expected one consistent GRCh37 or GRCh38 assembly in GAlist.")
 if (length(builds)) builds
}

.gact_read_downloaded_studies <- function(GAlist) {
 gstat <- GAlist$dirs[["gstat"]]
 studies <- read.csv2(file.path(gstat, "GWAS_information.csv"))
 ids <- as.character(studies$id)
 if (!"id" %in% names(studies) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
  stop("GWAS_information.csv must contain unique study IDs.")
 GAlist$studies <- studies
 rownames(GAlist$studies) <- ids
 GAlist$study <- as.list(studies)
 files <- list.files(gstat, pattern = "\\.txt\\.gz$", full.names = TRUE)
 match_by_id <- match(ids, sub("\\.txt\\.gz$", "", basename(files)))
 if ("file" %in% names(studies)) {
  declared <- basename(as.character(studies$file))
  names_gzip <- ifelse(endsWith(declared, ".gz"), declared, paste0(declared, ".gz"))
  hit <- match(names_gzip, basename(files))
  match_by_id[!is.na(hit)] <- hit[!is.na(hit)]
 }
 GAlist$studyfiles <- stats::setNames(files[match_by_id], ids)
 GAlist
}

#' List available GACT database versions
#'
#' @description
#' Displays all database versions shipped with the GACT package, including
#' species, genome build, creation date, and a short description.
#' Install a published bundle with [gact()] or construct the GRCh38 GWAS
#' database locally with [buildMarkerDB()].
#'
#' @return A data frame with columns `version`, `species`, `build`, `created`,
#'   and `description`.
#' @export
#'
#' @examples
#' list_gact_versions()
list_gact_versions <- function() {
 versions <- lapply(names(gact_versions), function(v) {
  list(
   version = v,
   species = gact_versions[[v]]$species,
   build = gact_versions[[v]]$build,
   created = gact_versions[[v]]$created,
   description = gact_versions[[v]]$description
  )
 })

 df <- do.call(rbind, lapply(versions, as.data.frame, stringsAsFactors = FALSE))
 rownames(df) <- NULL

 cat("\U0001f4e6 Available GACT database versions:\n\n")
 print(df, row.names = FALSE)
 invisible(df)
}

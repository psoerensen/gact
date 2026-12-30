#' Register an immutable local GRCh38 research collection
#'
#' Combine a trusted aligned study descriptor with the standard reference
#' directories. Supply the verified ordered marker table and LD map digests
#' from the reference matrix among the source hashes. Existing data stay in
#' place. Reopen with openResearchDB to recreate native handles. A single
#' annotation version under the release opens automatically. Choose among
#' multiple versions explicitly with registerAnnotationDB.
#' @param reference,collection Standard and study GAlist lists.
#' @param directory New absolute release directory, or existing root to open.
#' @param panels Registered LD panels with descriptors.
#' @param banks Named paths to prepared marker memberships.
#' @param hashes Named SHA256 values keyed by absolute source paths.
#' @param sets Additional verified identifier-only set files to link alongside
#'   the standard sets on systems supporting symbolic links.
#' @param resources Optional inventory with resource, status and path columns.
#' @param latent Optional named paths to immutable latent reference files.
#' @param checksums Recompute shared file digests on registration or open.
#'   Disable only for independently verified immutable sources.
#' @return A GAlist with session-local membership handles.
#' @export
registerResearchDB <- function(reference, collection, directory, panels, banks,
                               hashes, checksums = TRUE, sets = character(),
                               resources = NULL, latent = character()) {
  version <- "hsa.grch38.0.0.1.research"
  stopifnot(basename(directory) == version, !file.exists(directory),
            identical(reference$assembly, "GRCh38"), identical(collection$assembly, "GRCh38"),
            identical(reference$rsids, collection$rsids), .gact_ids(collection$rsids),
            .gact_ids(names(hashes)), all(grepl("^[0-9a-f]{64}$", hashes)),
            .gact_ids(names(banks)), .gact_ids(names(panels)))
  parent <- normalizePath(dirname(directory), winslash = "/", mustWork = TRUE)
  directory <- file.path(parent, version)
  stage <- tempfile(".research-", tmpdir = parent)
  stopifnot(dir.create(stage), dir.create(file.path(stage, "results")))
  on.exit(if (dir.exists(stage)) unlink(stage, recursive = TRUE))
  ga <- collection
  ga$map <- reference$map
  ga$ldPanelAlternatives <- reference$ldPanelAlternatives
  ga$sets_metadata <- reference$sets_metadata
  ga$ldscorePanels <- reference$ldscorePanels
  ga$latent <- latent
  if (length(latent)) stopifnot(.gact_ids(names(latent)), all(latent %in% names(hashes)))
  if (!is.null(resources)) {
    stopifnot(is.data.frame(resources), all(c("resource","status","path") %in% names(resources)),
              all(file.exists(resources$path)))
    data.table::fwrite(resources, file.path(stage, "resources.tsv"), sep = "\t")
  }
  ga$dbdir <- directory
  ga$version <- version
  ga$metadata <- utils::modifyList(ga$metadata %||% list(), .gact_version_metadata(version))
  ga$dirs <- reference$dirs
  for (k in c("gstat", "recipes", "download", "gwas"))
    ga$dirs[k] <- collection$dirs[[k]]
  z <- file.path(ga$dirs[["gstat"]], "matrix")
  ga$dirs["matrix"] <- z
  ga$dirs["results"] <- file.path(directory, "results")
  if (length(sets)) {
    files <- c(list.files(ga$dirs[["gsets"]], pattern = "[.]rds$", full.names = TRUE), sets)
    stopifnot(.gact_ids(basename(files)), all(files %in% names(hashes)),
              dir.create(file.path(stage, "gsets")),
              all(file.symlink(files, file.path(stage, "gsets", basename(files)))))
    ga$dirs["gsets"] <- file.path(directory, "gsets")
  }
  ga$ldPanels <- panels
  ga$ldRegions <- reference$ldRegions
  ga$ldRegionAlternatives <- reference$ldRegionAlternatives
  ga$features <- union(reference$features, collection$features)
  ld <- utils::read.delim(file.path(z, "ld.tsv"))
  for (pop in names(panels)) {
    panel <- panels[[pop]]
    row <- ld[ld$ancestry == pop, , drop = FALSE]
    stopifnot(nrow(row) == 1L, row$matched == row$ld_rows,
              normalizePath(row$ld_markers) == normalizePath(panel$markers),
              identical(panel$assembly, ga$assembly),
              all(c(panel$markers, panel$descriptor) %in% names(hashes)),
              hashes[panel$markers] == panel$identity)
    for (f in c("markers.tsv", row$map)) {
      previous <- file.path(reference$dirs[["gstat"]], "matrix", f)
      stopifnot(.packed_ld_hash(previous) == hashes[file.path(z, f)])
    }
  }
  stopifnot(all(file.path(z, c("studies.tsv","z.f64.bin","ld.tsv")) %in% names(hashes)))
  studies <- utils::read.delim(file.path(z, "studies.tsv"))
  ids <- ga$study$id
  stopifnot(.gact_ids(ids), .gact_ids(studies$study_id), setequal(ids, studies$study_id),
            all(studies$ancestry == ga$study$ancestry[match(studies$study_id, ids)]),
            all(studies$observed + studies$missing == length(ga$rsids)))
  studies$column <- seq_len(nrow(studies))
  ga$research <- list(banks = banks, studies = studies, resources = resources,
                      stamp = .gact_matrix_stamp(names(hashes)))
  if (!is.null(resources)) ga$research$inventory_stamp <- .gact_matrix_stamp(resources$path)
  if (length(sets)) ga$research$sets <- files
  ga$aligned_sources <- hashes
  validation <- validateDB(ga, checksums)
  if (!validation$ok) stop(paste(validation$issues$message, collapse = "\n"))
  ga <- .research_banks(ga)
  stopifnot(length(ga$memberships) == length(banks))
  bank_info <- do.call(rbind, lapply(ga$memberships, function(x) {
    a <- membershipInfo(x)
    data.frame(name = a$collection, features = length(a$features), positives = sum(a$counts),
               directory = x$directory, identity = a$identity, seal = x$seal)
  }))
  data.table::fwrite(bank_info, file.path(stage, "memberships.tsv"), sep = "\t")
  data.table::fwrite(studies, file.path(stage, "studies.tsv"), sep = "\t")
  data.table::fwrite(data.frame(path = names(hashes), bytes = ga$research$stamp$bytes,
    sha256 = unname(hashes)), file.path(stage, "sources.tsv"), sep = "\t")
  jsonlite::write_json(list(version = version, assembly = ga$assembly,
    markers = length(ga$rsids), directories = as.list(ga$dirs), banks = as.list(banks),
    studies = "studies.tsv", provenance = "sources.tsv", memberships = "memberships.tsv",
    resources = if (!is.null(resources)) "resources.tsv", latent = as.list(latent), index_base = 1L),
    file.path(stage, "release.json"), auto_unbox = TRUE, pretty = TRUE)
  persistent <- ga
  persistent$memberships <- NULL
  saveRDS(persistent, file.path(stage, paste0("GAlist_", version, ".rds")), compress = FALSE)
  stopifnot(!file.exists(directory), file.rename(stage, directory))
  ga
}

.research_banks <- function(ga) {
  for (bank in ga$research$banks) ga <- registerMembershipDB(ga, bank)
  if (is.null(ga$research))
    for (bank in ga$sets_metadata$banks) ga <- registerMembershipDB(ga, bank)
  ga
}

#' @rdname registerResearchDB
#' @export
openResearchDB <- function(directory, checksums = FALSE) {
  ga <- readRDS(file.path(directory, paste0("GAlist_", basename(directory), ".rds")))
  stopifnot(!is.null(ga$research))
  .open_gact_resources(ga, checksums)
}

.open_gact_resources <- function(ga, checksums) {
  check <- validateDB(ga, checksums)
  if (!check$ok) stop(paste(check$issues$message, collapse = "\n"))
  ga <- .research_banks(ga)
  versions <- .annotation_versions(ga)
  selected <- grep("^annotation/",names(ga$metadata$selected),value=TRUE)
  if(!all(sub("^annotation/","",selected)%in%versions$name))
    stop("Missing selected annotation.")
  if (!is.null(versions)) {
    for (k in unique(versions$name)) {
      paths <- versions$directory[versions$name==k]
      chosen <- ga$metadata$selected[[paste0("annotation/",k)]]
      if (length(chosen)) {
        paths <- paths[basename(paths)==chosen]
        if (length(paths)!=1L) stop("Missing selected annotation: ",k)
      } else if (isTRUE(ga$metadata$pinned)) next
      if (length(paths) == 1L) ga <- registerAnnotationDB(ga, paths)
      else message("Choose a version with registerAnnotationDB() for ", basename(dirname(paths[1L])))
    }
  }
  .gtex_register(ga, checksums)
}

.check_shared <- function(GAlist, append = FALSE) {
  if (is.list(GAlist) && isTRUE(GAlist$metadata$pinned)) stop("Pinned analysis is read-only.")
  if (!append && is.list(GAlist) && length(GAlist$metadata$selected))
    stop("Prepare a separate version. Selected resources are read-only.")
  if (append && isTRUE(GAlist$research$local)) {
    if (!validateDB(GAlist)$ok) stop("Check installed resources before appending studies.")
    return(invisible(NULL))
  }
  if (is.list(GAlist) && !is.null(GAlist[["research"]]))
    stop("Shared research inputs are read-only. Use an independent writable release.")
}

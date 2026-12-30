#' Check a gact database installation
#'
#' Checks the recorded genome build, marker backbone, GWAS inventory and
#' default Z matrix without changing the database. Missing optional resources
#' are reported separately from integrity errors.
#'
#' @param GAlist Database descriptor or path to its saved RDS.
#' @param checksums Verify recorded MD5 checksums for the marker backbone,
#'   full study files and Z-only study columns. This reads those data from disk.
#' @return A list with `ok`, `build`, and an `issues` data frame with
#'   `severity`, `component`, and `message` columns.
#' @examples
#' directory <- tempfile("gact-validation-")
#' ga <- createDB("hsa.GRCh38.0.0.1", directory)
#' validateDB(ga)$issues
#' unlink(directory, recursive = TRUE)
#' @export
validateDB <- function(GAlist, checksums = FALSE) {
  if (is.character(GAlist) && length(GAlist) == 1L) GAlist <- readRDS(GAlist)
  if (!is.list(GAlist) || is.null(GAlist$dirs)) stop("Supply a gact database descriptor or its RDS path.")
  if (!is.logical(checksums) || length(checksums) != 1L || is.na(checksums))
    stop("checksums must be TRUE or FALSE.")
  issues <- data.frame(severity = character(), component = character(), message = character())
  add <- function(component, message, severity = "error") {
    issues[nrow(issues) + 1L, ] <<- list(severity, component, message)
  }
  tryCatch(.check_selection(GAlist, checksums), error=function(e) add("selection",conditionMessage(e)))
  build <- tryCatch(.gact_catalog_build(GAlist), error = function(e) {
    add("assembly", conditionMessage(e))
    NULL
  })
  valid_dir <- function(component) {
    path <- if (component %in% names(GAlist$dirs)) GAlist$dirs[[component]]
    if (length(path) == 1L && dir.exists(path)) return(path)
    add(component, "Directory is missing. Check the descriptor paths.")
    NULL
  }
  if (!is.null(GAlist$research)) {
    tryCatch({
      for (panel in GAlist$packedLD)
        stopifnot(identical(panel$stamp, .gact_matrix_stamp(panel$stamp$paths)))
      resources <- GAlist$research$resources
      if (length(resources$path)) {
        stopifnot(identical(GAlist$research$inventory_stamp, .gact_matrix_stamp(resources$path)))
        if (checksums && any(resources$algorithm == "md5")) {
          i <- which(resources$algorithm == "md5")
          stopifnot(all(unname(tools::md5sum(resources$path[i])) == resources$digest[i]))
        }
      }
      if (length(GAlist$research$sets) && dir.exists(GAlist$dbdir)) {
        paths <- file.path(GAlist$dirs[["gsets"]], basename(GAlist$research$sets))
        stopifnot(identical(normalizePath(paths, mustWork = TRUE),
                            normalizePath(GAlist$research$sets, mustWork = TRUE)))
      }
      hashes <- GAlist$aligned_sources
      stopifnot(.gact_ids(names(hashes)),
                identical(GAlist$research$stamp, .gact_matrix_stamp(names(hashes))))
      if (checksums)
        stopifnot(identical(unname(hashes), vapply(names(hashes), .packed_ld_hash, "", USE.NAMES = FALSE)))
    }, error = function(e) add("sources", paste("Shared resource changed.", conditionMessage(e))))
  }
  root <- .study_root(GAlist)
  if (!is.null(root)) tryCatch({
    if (checksums) {
      .study_check(root)
      inventoryDB(GAlist,counts=FALSE)
    }
    else {
      files <- .study_check(root,c("axis.tsv","metadata.tsv","fields.tsv"))$file
      stopifnot(all(file.exists(file.path(root,files))))
    }
  },error=function(e) add("studies",conditionMessage(e)))
  if (!is.null(GAlist$gtex$stamp)) {
    tryCatch({
      info <- GAlist$gtex
      stopifnot(identical(info$stamp, .gact_matrix_stamp(info$stamp$paths)))
      if (checksums) {
        paths <- c(file.path(info$directory,names(info$hashes)),
                   file.path(dirname(info$directory),"source",info$sources$file))
        stopifnot(all(vapply(paths,.packed_ld_hash,"") == c(info$hashes,info$sources$sha256)))
      }
    }, error=function(e) add("gtex",conditionMessage(e)))
  }
  marker <- valid_dir("marker")
  gstat <- valid_dir("gstat")
  if (length(marker)) {
    expected <- c("markers.txt.gz", "cpra.txt.gz")
    paths <- file.path(marker, expected)
    sizes <- file.size(paths)
    for (name in expected[is.na(sizes) | sizes == 0 | dir.exists(paths)])
      add("marker", paste("Missing or empty", name))
    if (!length(GAlist$rsids) || anyNA(GAlist$rsids) || anyDuplicated(GAlist$rsids))
      add("marker", "The descriptor must contain unique marker IDs.")
    recorded <- GAlist$metadata$catalog$checksums
    if (checksums && length(recorded)) {
      expected_md5 <- unlist(recorded[expected], use.names = FALSE)
      actual <- unname(tools::md5sum(paths))
      if (!identical(actual, expected_md5))
        add("checksum", "Marker backbone checksum differs from the descriptor.")
    }
  }
  study <- GAlist[["study"]]
  ids <- as.character(study$id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    add("study", "The descriptor must contain unique study IDs.")
  z_only <- ids[which(study$storage %in% "z")]
  if (length(gstat)) {
    inventory <- file.path(gstat, "GWAS_information.csv")
    if (dir.exists(file.path(gstat, ".gact-import.lock")))
      add("transaction", "A GWAS transaction is present. Retry validation after a database write recovers it.")
    if (!file.exists(inventory) && length(ids)) add("study", "GWAS_information.csv is missing.")
    tryCatch(.gact_assert_study_snapshot(inventory, ids, study),
             error = function(e) add("study", conditionMessage(e)))
    matrix_files <- file.path(gstat, "matrix", c("studies.tsv", "z.f64.bin"))
    if (any(file.exists(matrix_files)) || length(z_only)) {
      tryCatch({
        catalog <- data.table::fread(matrix_files[1L], select = "study_id")$study_id
        if (is.null(catalog) || anyDuplicated(catalog) || !all(catalog %in% ids) ||
            !all(z_only %in% catalog) ||
            !isTRUE(file.size(matrix_files[2L]) == 8 * length(GAlist$rsids) * length(catalog)))
          add("matrix", "The default Z matrix dimensions or study IDs disagree with the descriptor.")
      }, error = function(e) add("matrix", conditionMessage(e)))
    }
    has_file <- !is.na(study$file) & nzchar(study$file)
    stored <- ids[which(has_file & !ids %in% z_only)]
    paths <- unname(GAlist$studyfiles[stored])
    if (is.null(paths)) paths <- rep(NA_character_, length(stored))
    present <- !is.na(paths) & file.exists(paths) & !dir.exists(paths)
    expected_md5 <- study$checksum
    for (id in stored[!present]) {
      recorded <- expected_md5[match(id, ids)]
      # Some historical inventories register studies with no local download.
      add("study", paste("Summary file is missing for", id),
          if (length(recorded) && !is.na(recorded) && nzchar(recorded)) "error" else "warning")
    }
    if (checksums && length(expected_md5)) {
      expected <- expected_md5[match(stored, ids)]
      verify <- present & !is.na(expected) & nzchar(expected)
      actual <- unname(tools::md5sum(paths[verify]))
      for (id in stored[verify][is.na(actual) | actual != expected[verify]])
        add("checksum", paste("Summary file checksum differs for", id))
      for (id in z_only) {
        expected <- expected_md5[match(id, ids)]
        if (is.na(expected) || !nzchar(expected)) next
        tryCatch({
          path <- tempfile("gact-validate-z-")
          tryCatch({
            writeBin(.gact_matrix_column(GAlist, id, read = TRUE), path, endian = "little")
            if (!identical(unname(tools::md5sum(path)), expected))
              add("checksum", paste("Z column checksum differs for", id))
          }, finally = unlink(path))
        }, error = function(e) add("checksum", conditionMessage(e)))
      }
    }
  }
  for (component in c("gsets", "reference", "results")) {
    dir <- if (component %in% names(GAlist$dirs)) GAlist$dirs[[component]]
    if (!length(dir) || !dir.exists(dir)) add(component, "Optional directory is missing.", "info")
  }
  list(ok = !any(issues$severity == "error"), build = build, issues = issues)
}

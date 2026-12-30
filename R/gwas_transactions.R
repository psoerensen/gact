.gact_matrix_column <- function(ga, id, read = FALSE) {
  dir <- file.path(ga$dirs[["gstat"]], "matrix")
  studies <- data.table::fread(file.path(dir, "studies.tsv"), select = "study_id")
  at <- which(studies$study_id == id)
  n <- length(ga$rsids)
  path <- file.path(dir, "z.f64.bin")
  if (length(at) != 1L || !file.exists(path) || file.size(path) != 8 * n * nrow(studies))
    stop("Missing or incomplete matrix column for ", id)
  if (!read) return(invisible(at))
  con <- file(path, "rb")
  on.exit(close(con))
  seek(con, (at - 1) * 8 * n)
  readBin(con, "double", n, size = 8L, endian = "little")
}

# The caller holds the import lock until the descriptor and inventory are committed.
.gact_append_z <- function(ga, staged, ids, stage) {
  matrix <- file.path(ga$dirs[["gstat"]], "matrix")
  fresh <- !dir.exists(matrix)
  work <- if (fresh) file.path(stage, "matrix") else matrix
  marker <- file.path(ga$dirs[["marker"]], "markers.txt.gz")
  ancestry <- .gact_ancestry_codes(vapply(staged, function(x) x$recipe$ancestry, character(1)))
  markers <- file.path(work, "markers.tsv")
  studies <- file.path(work, "studies.tsv")
  binary <- file.path(work, "z.f64.bin")
  stamp <- function() .gact_gwas_stamp(c(marker, markers))
  if (fresh || !identical(ga$z_matrix_backbone, stamp())) {
    template <- file.path(stage, "matrix")
    if (!dir.create(template)) stop("Cannot stage matrix backbone")
    panels <- if (fresh) .find_aligned_ld(dirname(marker), ancestry, ga$ldPanels)
    ga$ldPanels <- panels
    regions <- .stage_region_indexes(ga, template)
    .Call(C_gact_write_z, ga$rsids, marker, character(), character(), character(),
          template, as.character(names(panels)), vapply(panels, "[[", character(1), "markers"),
          regions, if (any(nzchar(regions))) ga$assembly else "", FALSE)
    if (!fresh && !identical(unname(tools::md5sum(markers)),
                             unname(tools::md5sum(file.path(template, "markers.tsv")))))
      stop("Existing Z matrix uses a different marker backbone")
  }
  previous <- data.table::fread(studies, colClasses = "character", data.table = FALSE)
  n <- length(ga$rsids)
  initial <- 8 * n * nrow(previous)
  if (any(ids %in% previous$study_id) || !file.exists(binary) || file.size(binary) != initial)
    stop("Z matrix size or study IDs disagree with studies.tsv")
  columns <- vapply(staged, "[[", character(1), "z")
  if (anyNA(file.size(columns)) || any(file.size(columns) != 8 * n))
    stop("Incomplete staged Z column")
  observed <- vapply(staged, function(x) x$qc$n_observed_z, numeric(1))
  ld_map <- rep("", length(ids))
  if (file.exists(file.path(work, "ld.tsv"))) {
    panels <- data.table::fread(file.path(work, "ld.tsv"))
    hit <- match(ancestry, panels$ancestry)
    ld_map[!is.na(hit)] <- panels$map[hit[!is.na(hit)]]
  }
  next_studies <- file.path(stage, "next-studies.tsv")
  rows <- data.frame(study_id = ids, ancestry = ancestry, observed = observed,
                     missing = n - observed, ld_map = ld_map)
  data.table::fwrite(rbind(previous, rows), next_studies, sep = "\t", na = "")
  if (!all(file.append(binary, columns)) || file.size(binary) != initial + 8 * n * length(ids))
    stop("Cannot append staged Z columns")
  .publish_gwas_import_file(next_studies, studies, replace = TRUE)
  if (fresh) {
    .publish_gwas_import_file(work, matrix)
    markers <- file.path(matrix, "markers.tsv")
  }
  stamp()
}

.gact_gwas_guard <- function(gstat) {
  gstat <- normalizePath(gstat, winslash = "/", mustWork = TRUE)
  .Call(C_gact_gwas_lock, file.path(dirname(gstat), paste0(".", basename(gstat), "-import.guard")))
}

.gact_gwas_sync <- function(paths, directory = FALSE) {
  if (length(paths)) .Call(C_gact_gwas_sync, paths, directory)
}

# The caller holds the OS lock until its on.exit handlers have finished.
.gact_stage_gwas_transaction <- function(gstat) {
  stage <- file.path(gstat, ".gact-import.lock")
  if (dir.exists(stage)) .gact_restore_gwas_transaction(stage)
  scratch <- tempfile(".gact-owner-", tmpdir = gstat)
  if (!dir.create(scratch, mode = "0700")) stop("Cannot stage a GWAS transaction")
  on.exit(unlink(scratch, recursive = TRUE))
  owner <- file.path(scratch, "owner.rds")
  saveRDS(list(pid = Sys.getpid(), host = Sys.info()[["nodename"]], started = Sys.time()), owner)
  .gact_gwas_sync(owner)
  .gact_gwas_sync(scratch, directory = TRUE)
  .publish_gwas_import_file(scratch, stage)
  .gact_gwas_sync(gstat, directory = TRUE)
  stage
}

.gact_record_gwas_transaction <- function(stage, transaction) {
  for (field in c("inventory", "descriptor")) {
    path <- transaction[[field]]
    backup <- file.path(stage, switch(field, inventory = "previous-inventory.csv",
                                      descriptor = "previous-descriptor.rds"))
    if (length(path) && file.exists(path)) {
      if (!file.copy(path, backup)) stop("Cannot back up ", path)
      .gact_gwas_sync(backup)
    }
  }
  pending <- file.path(stage, "pending.rds")
  saveRDS(transaction, pending)
  .gact_gwas_sync(pending)
  .publish_gwas_import_file(pending, file.path(stage, "journal.rds"))
  .gact_gwas_sync(stage, directory = TRUE)
}

.gact_commit_gwas_transaction <- function(stage, files, dirs = dirname(files)) {
  .gact_gwas_sync(files)
  .gact_gwas_sync(unique(c(stage, dirs)), directory = TRUE)
  marker <- file.path(stage, "commit-ready")
  if (!file.create(marker)) stop("Cannot mark GWAS transaction committed")
  .gact_gwas_sync(marker)
  .publish_gwas_import_file(marker, file.path(stage, "committed"))
  .gact_gwas_sync(stage, directory = TRUE)
}

.gact_assert_study_snapshot <- function(inventory, ids, study = NULL) {
  if (!file.exists(inventory)) return(invisible(NULL))
  saved <- read.csv2(inventory, colClasses = "character")
  if (is.null(saved$id) || anyNA(saved$id) || anyDuplicated(saved$id) || !setequal(saved$id, ids))
    stop("GAlist study IDs differ from GWAS_information.csv. Load the current descriptor.")
  order <- match(ids, saved$id)
  fields <- c("file", "build", "storage", "checksum", "accession", "input_md5", "recipe_file")
  for (field in intersect(fields, intersect(names(study), names(saved)))) {
    if (!identical(as.character(study[[field]]), saved[[field]][order]))
      stop("GAlist study metadata differs from GWAS_information.csv: ", field,
           ". Load the current descriptor.")
  }
}

.gact_last_study_number <- function(GAlist) {
  ids <- as.character(GAlist[["study"]]$id)
  numbers <- as.numeric(sub("^GWAS", "", grep("^GWAS[0-9]+$", ids, value = TRUE)))
  max(c(0, GAlist$study_id_high_water, numbers))
}

.gact_finish_gwas_transaction <- function(stage) {
  trash <- tempfile(".gact-finished-", tmpdir = dirname(stage))
  if (!file.rename(stage, trash)) stop("Cannot retire the GWAS transaction directory")
  .gact_gwas_sync(dirname(stage), directory = TRUE)
  unlink(trash, recursive = TRUE)
}

# Run only while holding the OS lock. Backups remain available throughout recovery.
.gact_restore_gwas_transaction <- function(stage) {
  if (!file.exists(file.path(stage, "owner.rds")))
    stop("An import lock has no recovery record. Check for a legacy writer before clearing it.")
  journal <- file.path(stage, "journal.rds")
  if (file.exists(journal) && !file.exists(file.path(stage, "committed"))) {
    transaction <- readRDS(journal)
    restore <- function(path, backup) {
      if (!length(path)) return(invisible(NULL))
      if (!file.exists(backup)) {
        if (unlink(path) != 0L) stop("Cannot restore absence of ", path)
        return(invisible(NULL))
      }
      temp <- tempfile(".gact-restore-", tmpdir = dirname(path))
      on.exit(unlink(temp))
      if (!file.copy(backup, temp)) stop("Cannot stage recovery of ", path)
      .gact_gwas_sync(temp)
      if (!file.rename(temp, path)) stop("Cannot restore ", path)
    }
    for (i in seq_along(transaction$moved)) {
      path <- transaction$moved[i]
      backup <- file.path(stage, sprintf("removed-%06d", i))
      if (file.exists(backup) && !file.rename(backup, path))
        stop("Cannot restore ", path)
    }
    matrix <- transaction$matrix
    if (!is.null(matrix)) {
      if (is.na(transaction$matrix_bytes)) {
        if (unlink(matrix, recursive = TRUE) != 0L) stop("Cannot remove the incomplete matrix")
      } else {
        binary <- file.path(matrix, "z.f64.bin")
        if (!file.exists(binary) || file.size(binary) < transaction$matrix_bytes)
          stop("Z matrix is shorter than the backed-up length")
        con <- file(binary, "r+b")
        tryCatch({
          seek(con, transaction$matrix_bytes, rw = "write")
          truncate(con)
        }, finally = close(con))
        .gact_gwas_sync(binary)
        restore(file.path(matrix, "studies.tsv"), file.path(stage, "previous-studies.tsv"))
        .gact_gwas_sync(matrix, directory = TRUE)
      }
    }
    restore(transaction$inventory, file.path(stage, "previous-inventory.csv"))
    restore(transaction$descriptor, file.path(stage, "previous-descriptor.rds"))
    if (unlink(c(character(), transaction$destinations, transaction$temp_descriptor)) != 0L)
      stop("Cannot remove incomplete GWAS files")
    paths <- c(character(), transaction$inventory, transaction$descriptor, transaction$moved)
    .gact_gwas_sync(unique(dirname(paths)), directory = TRUE)
  }
  .gact_finish_gwas_transaction(stage)
}

.gact_recover_gwas <- function(gstat, import) {
  stage <- file.path(gstat, ".gact-import.lock")
  if (!dir.exists(stage)) return(FALSE)
  if (!isTRUE(import)) stop("A GWAS transaction is present. Run a database write to check and recover it.")
  guard <- .gact_gwas_guard(gstat)
  on.exit(.Call(C_gact_gwas_unlock, guard))
  if (!dir.exists(stage)) return(FALSE)
  .gact_restore_gwas_transaction(stage)
  TRUE
}

.gact_publish_cpp_gwas <- function(ga, descriptor, staged, descriptor_stamp = NULL) {
  gstat <- ga$dirs[["gstat"]]
  inventory <- file.path(gstat, "GWAS_information.csv")
  guard <- .gact_gwas_guard(gstat)
  on.exit(.Call(C_gact_gwas_unlock, guard), add = TRUE, after = FALSE)
  stage <- .gact_stage_gwas_transaction(gstat)
  on.exit(.gact_restore_gwas_transaction(stage), add = TRUE, after = FALSE)
  temp_rds <- tempfile(".gact-descriptor-", tmpdir = dirname(descriptor))
  current <- if (identical(descriptor_stamp, .gact_gwas_stamp(descriptor))) ga else readRDS(descriptor)
  if (!identical(ga$metadata$selected,current$metadata$selected))
    stop("Resource selection changed during ingestion. Reopen the database.")
  if (!identical(current$study, ga$study) || !identical(current$dirs, ga$dirs) ||
      !identical(current$rsids, ga$rsids)) stop("Database changed while studies were staging. Retry the batch")
  ids <- as.character(current$study$id)
  if (!file.exists(inventory) && length(ids)) stop("GWAS inventory disappeared while studies were staging")
  .gact_assert_study_snapshot(inventory, ids, current[["study"]])
  last <- .gact_last_study_number(current)
  new_ids <- sprintf("GWAS%.0f", last + seq_along(staged))
  current$study <- current[["study"]] %||% list(id = character())
  source <- destination <- character()
  for (j in seq_along(staged)) {
    item <- staged[[j]]
    recipe <- item$recipe
    if (!is.null(item$lift_index)) recipe$build <- "GRCh38"
    id <- new_ids[j]
    at <- length(current$study$id) + 1L
    current$study <- lapply(current$study, function(column) { length(column) <- at; column })
    recipeID <- sub("^GWAS", "REC", id)
    z_only <- identical(item$storage, "z")
    name <- if (z_only) NA_character_ else paste0(id, ".txt")
    qc <- paste0(id, ".qc.json")
    standard_recipes <- file.path(dirname(gstat), "recipes")
    recipe_path <- if (identical(.gact_gwas_output_path(dirname(item$recipe_path)),
                                  .gact_gwas_output_path(standard_recipes))) {
      file.path("..", "recipes", basename(item$recipe_path))
    } else normalizePath(item$recipe_path, winslash = "/", mustWork = TRUE)
    counts <- c(n = "study_n_total", ncase = "study_n_case", ncontrol = "study_n_control")
    numbers <- lapply(names(counts), function(field) {
      value <- recipe[[field]]
      if (!length(value)) value <- recipe[[counts[[field]]]]
      if (!length(value)) NA_real_ else as.numeric(value)
    })
    names(numbers) <- c("n", "ncase", "ncontrol")
    total <- numbers$ncase + numbers$ncontrol
    neff <- if (identical(recipe$type, "quantitative")) numbers$n else
      if (is.finite(total) && total > 0) numbers$ncase * numbers$ncontrol / total else NA_real_
    row <- c(list(id = id, file = name, created_at = Sys.time(), recipeID = recipeID,
                  recipe_file = recipe_path, qc_file = qc, checksum = item$checksum,
                  accession = recipe$accession, input_md5 = recipe$input_md5,
                  input_url = recipe$input_url,
                  recipe_checksum = unname(tools::md5sum(item$recipe_path)), neff = neff),
             numbers, Filter(function(value) length(value) > 0L, recipe[intersect(names(recipe), c(.gact_design_fields, "source", "trait", "type", "category",
               "efo", "gender", "ancestry", "build", "reference", "comments",
               "study_n_total", "study_n_case", "study_n_control"))]))
    if (!is.null(item$storage)) row$storage <- item$storage
    for (field in names(row)) {
      column <- current$study[[field]]
      if (is.null(column)) column <- rep(row[[field]][NA_integer_], at)
      column[at] <- row[[field]]
      current$study[[field]] <- column
    }
    outputs <- list(c(item$qc_file, qc))
    if (!z_only) outputs <- c(list(c(item$staged, paste0(name, ".gz"))), outputs)
    for (pair in outputs) {
      from <- file.path(stage, pair[2L])
      if (!suppressWarnings(file.rename(pair[1L], from)) && !file.copy(pair[1L], from))
        stop("Cannot stage ", pair[2L], " for publication")
      source <- c(source, from)
      destination <- c(destination, file.path(gstat, pair[2L]))
    }
  }
  current$studies <- as.data.frame(current$study)
  rownames(current$studies) <- current$studies$id
  current$studyfiles <- stats::setNames(file.path(gstat, paste0(current$study$file, ".gz")), current$study$id)
  current$studyfiles[is.na(current$study$file)] <- NA_character_
  current$study_id_high_water <- last + length(staged)
  temp_csv <- file.path(stage, basename(inventory))
  write.csv2(current$studies, temp_csv, row.names = FALSE)
  if (any(file.exists(destination))) stop("GWAS import destination already exists")
  matrix <- if (!is.null(staged[[1L]]$z)) file.path(gstat, "matrix")
  bytes <- NA_real_
  if (!is.null(matrix) && file.exists(matrix) && !dir.exists(matrix))
    stop("The Z matrix path must be a directory")
  if (!is.null(matrix) && dir.exists(matrix)) {
    .Call(C_gact_private_file,file.path(matrix,"z.f64.bin"))
    current <- .remember_axis(current,matrix)
    bytes <- file.size(file.path(matrix, "z.f64.bin"))
    if (is.na(bytes) || !file.copy(file.path(matrix, "studies.tsv"), file.path(stage, "previous-studies.tsv")))
      stop("Cannot back up the existing Z matrix")
  }
  if (!is.na(bytes)) .gact_gwas_sync(file.path(stage, "previous-studies.tsv"))
  .gact_record_gwas_transaction(stage,
    list(descriptor = descriptor, inventory = inventory, matrix = matrix,
         matrix_bytes = bytes, destinations = destination, temp_descriptor = temp_rds))
  suspendInterrupts({
    if (!is.null(matrix)) current$z_matrix_backbone <- .gact_append_z(current, staged, new_ids, stage)
    for (i in seq_along(source)) {
      .publish_gwas_import_file(source[i], destination[i])
    }
    .publish_gwas_import_file(temp_csv, inventory, replace = TRUE)
    current <- .installed_append(current, !is.null(matrix))
    saveRDS(current, temp_rds, compress = FALSE)
    .publish_gwas_import_file(temp_rds, descriptor, replace = TRUE)
    .gact_commit_gwas_transaction(stage, c(destination, inventory, descriptor,
      if (!is.null(matrix)) if (is.na(bytes)) list.files(matrix, full.names = TRUE) else
        file.path(matrix, c("studies.tsv", "z.f64.bin"))),
      c(gstat, dirname(descriptor), matrix))
  })
  list(GAlist = current, ids = new_ids)
}

#' Remove studies from a gact database
#'
#' Removes selected summary files, QC reports and columns from the default
#' study matrix. The inventory and saved descriptor are updated in the same
#' recoverable transaction. Verified recipes and named matrix exports are retained.
#'
#' @param GAlist Current gact database descriptor.
#' @param studyID Character vector of existing study IDs.
#' @param descriptor Optional path to the saved GAlist RDS. By default, use
#'   the single matching GAlist*.rds in the database root, if present.
#' @return Updated GAlist. Use this return value for subsequent operations.
#' @export
removeStatDB <- function(GAlist, studyID = NULL, descriptor = NULL) {
  .check_shared(GAlist)
  if (!is.character(studyID) || !length(studyID) || anyNA(studyID) || any(!nzchar(studyID)))
    stop("Please provide a valid studyID.")
  gstat <- normalizePath(GAlist$dirs[["gstat"]], winslash = "/", mustWork = TRUE)
  guard <- .gact_gwas_guard(gstat)
  on.exit(.Call(C_gact_gwas_unlock, guard), add = TRUE)
  stage <- .gact_stage_gwas_transaction(gstat)
  on.exit(.gact_restore_gwas_transaction(stage), add = TRUE, after = FALSE)
  if (is.null(descriptor) && length(GAlist$dbdir) && dir.exists(GAlist$dbdir)) {
    candidates <- list.files(GAlist$dbdir, "^GAlist.*\\.rds$", full.names = TRUE)
    if (length(candidates) > 1L) stop("Supply descriptor: several saved GAlist files were found.")
    if (length(candidates)) descriptor <- candidates
  }
  descriptor <- .gact_check_saved_studies(descriptor, gstat, GAlist[["study"]], .gact_last_study_number(GAlist))
  ids <- as.character(GAlist$study$id)
  inventory <- file.path(gstat, "GWAS_information.csv")
  .gact_assert_study_snapshot(inventory, ids, GAlist[["study"]])
  if (!all(studyID %in% ids)) stop("One or more study IDs not found in the database.")

  remove <- ids %in% studyID
  files <- GAlist$studyfiles[ids[remove]]
  qc_files <- as.character(GAlist$study$qc_file)
  qc <- qc_files[remove]
  files <- unique(c(files, file.path(gstat, basename(qc[!is.na(qc) & nzchar(qc)]))))
  files <- files[!is.na(files) & file.exists(files)]
  files <- normalizePath(files, winslash = "/", mustWork = TRUE)
  other <- GAlist$studyfiles[ids[!remove]]
  other_qc <- qc_files[!remove]
  other <- c(other, file.path(gstat, basename(other_qc[!is.na(other_qc) & nzchar(other_qc)])))
  other <- normalizePath(other[!is.na(other) & file.exists(other)], winslash = "/", mustWork = TRUE)
  file_keys <- .gact_gwas_path_key(files)
  gstat_prefix <- paste0(.gact_gwas_path_key(gstat), "/")
  if (any(dir.exists(files)) || any(!startsWith(file_keys, gstat_prefix)) ||
      any(file_keys %in% .gact_gwas_path_key(c(inventory, descriptor))) ||
      any(startsWith(file_keys, paste0(gstat_prefix, "matrix/"))) ||
      any(startsWith(file_keys, paste0(gstat_prefix, ".gact"))))
    stop("Study files must be regular files inside the database gstat directory.")
  files <- files[!file_keys %in% .gact_gwas_path_key(other)]
  matrix <- .gact_stage_matrix_removal(GAlist, ids, studyID, stage)

  GAlist$study_id_high_water <- .gact_last_study_number(GAlist)
  GAlist$study <- lapply(GAlist$study, function(column) column[!remove])
  GAlist$studies <- as.data.frame(GAlist$study)
  rownames(GAlist$studies) <- GAlist$studies$id
  GAlist$studyfiles <- GAlist$studyfiles[!names(GAlist$studyfiles) %in% studyID]
  GAlist$ingest_report <- NULL
  attr(GAlist, "qc_metrics") <- NULL

  inventory <- if (file.exists(inventory)) inventory
  temp_csv <- file.path(stage, "next-inventory.csv")
  if (length(inventory)) write.csv2(GAlist$studies, temp_csv, row.names = FALSE)
  temp_rds <- if (length(descriptor)) tempfile(".gact-descriptor-", tmpdir = dirname(descriptor))
  on.exit(unlink(c(character(), temp_rds)), add = TRUE, after = FALSE)
  moved <- c(files, matrix)
  .gact_record_gwas_transaction(stage, list(inventory = inventory, descriptor = descriptor,
    moved = moved, temp_descriptor = temp_rds))
  suspendInterrupts({
    for (i in seq_along(moved))
      .publish_gwas_import_file(moved[i], file.path(stage, sprintf("removed-%06d", i)))
    .gact_gwas_sync(unique(c(stage, dirname(moved))), directory = TRUE)
    for (path in matrix)
      .publish_gwas_import_file(file.path(stage, basename(path)), path)
    if (length(inventory)) .publish_gwas_import_file(temp_csv, inventory, replace = TRUE)
    if (length(descriptor)) {
      saveRDS(GAlist, temp_rds, compress = FALSE)
      .publish_gwas_import_file(temp_rds, descriptor, replace = TRUE)
    }
    .gact_commit_gwas_transaction(stage, c(matrix, inventory, descriptor),
                                  unique(c(gstat, dirname(c(moved, descriptor)))))
  })
  message("Removed studies: ", paste(studyID, collapse = ", "))
  GAlist
}

.gact_check_saved_studies <- function(descriptor, gstat, study, last) {
  if (!length(descriptor)) return(NULL)
  descriptor <- normalizePath(descriptor, winslash = "/", mustWork = TRUE)
  saved <- readRDS(descriptor)
  if (!identical(.gact_gwas_output_path(saved$dirs[["gstat"]]), .gact_gwas_output_path(gstat)) ||
      !identical(saved[["study"]], study) || .gact_last_study_number(saved) != last)
    stop("Saved GAlist differs from the supplied descriptor. Load the current descriptor.")
  descriptor
}

.gact_stage_matrix_removal <- function(GAlist, ids, studyID, stage) {
  root <- file.path(GAlist$dirs[["gstat"]], "matrix")
  paths <- file.path(root, c("studies.tsv", "z.f64.bin"))
  z_only <- GAlist$study$storage %in% "z"
  if (!any(file.exists(paths)) && !any(z_only)) return(character())
  if (!all(file.exists(paths)) || any(dir.exists(paths))) stop("Incomplete default Z matrix")
  studies <- data.table::fread(paths[1L], colClasses = "character", data.table = FALSE)
  keys <- studies$study_id
  bytes <- 8 * length(GAlist$rsids)
  if (is.null(keys) || anyDuplicated(keys) || !all(keys %in% ids) ||
      !all(ids[z_only] %in% keys) || bytes == 0 || !isTRUE(file.size(paths[2L]) == bytes * length(keys)))
    stop("Default Z matrix and study inventory disagree")
  keep <- which(!keys %in% studyID)
  if (length(keep) == length(keys)) return(character())
  data.table::fwrite(studies[keep, , drop = FALSE], file.path(stage, "studies.tsv"), sep = "\t", na = "")
  input <- file(paths[2L], "rb")
  on.exit(close(input))
  output <- file(file.path(stage, "z.f64.bin"), "wb")
  on.exit(close(output), add = TRUE)
  for (column in keep) {
    seek(input, (column - 1) * bytes)
    left <- bytes
    while (left > 0) {
      chunk <- min(left, 4L * 1024L * 1024L)
      value <- readBin(input, "raw", n = chunk)
      if (length(value) != chunk) stop("Incomplete Z column during study removal")
      writeBin(value, output)
      left <- left - chunk
    }
  }
  paths
}

.publish_gwas_import_file <- function(from, to, replace = FALSE) {
 if (!replace && file.exists(to)) stop("GWAS import destination already exists: ", to)
 if (!file.rename(from, to)) stop("Cannot publish GWAS import file: ", to)
}

#' Update and process genetic association study summary statistics
#'
#' This function updates and processes genetic association study summary statistics. The input to the function includes study information, summary statistics, and information about the sample.
#' Study files and metadata are staged before publication. If publication
#' fails, files published by that attempt are removed and the previous
#' inventory is preserved. Use the latest descriptor to add further studies.
#'
#' @param GAlist A list object providing information and infrastructure of the gact database.
#' @param stat A data frame with `chr`, `pos`, `ea`, `nea`, `b`, `seb`, and `p`
#'   when writing a study. Supply `b` and `seb` on the beta or log-odds scale.
#'   If `eaf` is omitted, the stored study frequency is missing.
#' @param source Source of the summary statistics
#' @param trait Trait being studied
#' @param type Type of trait (binary or quantitative)
#' @param category Category of trait (complex, biomarker)
#' @param efo Experimental Factor Ontology (complex, biomarker)
#' @param gender Gender of study participants
#' @param ancestry Ancestry of study participants (EUR, AFR, ,,,,, Mixed)
#' @param build Genome build used in the study. For a marker catalog with a
#'   known build, a conflicting GRCh37 or GRCh38 study build is rejected.
#' @param n Study sample size. Used for variant `n` when the column is absent.
#' @param ncase Number of cases
#' @param ncontrol Number of controls
#' @param reference Reference for the study
#' @param comments Additional comments
#' @param recipe Optional ingestion recipe to save alongside the processed study.
#' @param writeStatDB A flag indicating whether to perform quality control and write the processed summary statistics to a file
#' @param strand Input allele strand. Use `"forward"` only when the source
#'   documents forward-strand alleles for the declared build. The default
#'   `"unknown"` drops strand-ambiguous A/T and C/G SNPs.
#' @param descriptor Optional path to the current GAlist RDS. When supplied, the
#'   updated descriptor is published with the study and inventory.
#' @return A list of updated study information, including the study id, file name, trait, type, gender, ancestry, build, sample size, case/control count, reference, and comments.
#'   The QC summary is attached as `qc_metrics` and saved as `GWAS<n>.qc.json`.
#'
#' @export
#'
updateStatDB <- function(GAlist=NULL,
                         stat=NULL,
                         source="unknown",
                         trait="unknown",
                         type="unknown",
                         category="unknown",
                         efo="unknown",
                         gender="unknown",
                         ancestry="unknown",
                         build="unknown",
                         n=NULL,
                         ncase=NULL,
                         ncontrol=NULL,
                         reference="unknown",
                         comments="none",
                         recipe=NULL,
                         writeStatDB=TRUE,
                         strand = c("unknown", "forward"),
                         descriptor = NULL) {
  .check_shared(GAlist, append=TRUE)
  if (isTRUE(GAlist$research$local) && is.null(descriptor))
    descriptor <- file.path(GAlist$dbdir, paste0("GAlist_", GAlist$version, ".rds"))

 strand <- match.arg(strand)
 attr(GAlist, "qc_metrics") <- NULL

 previous_study <- GAlist[["study"]]
 gstat_dir <- unname(GAlist$dirs["gstat"])
 if (length(gstat_dir) != 1L || !dir.exists(gstat_dir))
  stop("GAlist must point to an existing gstat directory.")
 gstat_dir <- normalizePath(gstat_dir, winslash = "/", mustWork = TRUE)
 message("Collecting information on external summary statistics")
 study_number <- length(previous_study$id) + 1L
 last <- .gact_last_study_number(GAlist)
 next_id <- last + 1
 studyID <- sprintf("GWAS%.0f", next_id)
 recipeID <- sprintf("REC%.0f", next_id)

 # Extend existing optional metadata as well as the standard fields. This
 # preserves a rectangular study table when successive studies omit fields.
 GAlist$study <- lapply(previous_study, function(column) {
  length(column) <- study_number
  column
 })

 GAlist$study$id[study_number] <- studyID
 GAlist$study_id_high_water <- next_id
 GAlist$study$file[study_number] <- paste0(studyID,".txt")
 GAlist$study$trait[study_number] <- trait
 GAlist$study$type[study_number] <- type
 GAlist$study$category[study_number] <- category
 GAlist$study$efo[study_number] <- efo
 GAlist$study$gender[study_number] <- gender
 GAlist$study$ancestry[study_number] <- ancestry
 GAlist$study$build[study_number] <- build
 GAlist$study$n[study_number] <- if (is.null(n)) NA_real_ else n
 GAlist$study$ncase[study_number] <- if (is.null(ncase)) NA_real_ else ncase
 GAlist$study$ncontrol[study_number] <- if (is.null(ncontrol)) NA_real_ else ncontrol
 GAlist$study$comments[study_number] <- comments

 # After studyID creation
 GAlist$study$created_at[study_number] <- Sys.time()
 # Optional recipe hook
 GAlist$study$recipeID[study_number] <- recipeID

 #if(type=="binary") {
 # ntotal <- ncase + ncontrol
 # pcase <- ncase/(ncase+ncontrol)
 # GAlist$study$neff[study_number] <- ntotal*pcase*(1-pcase)
 #}
 #if(type=="quantitative") GAlist$study$neff[study_number] <- n
 if(type == "binary" && !is.null(ncase) && !is.null(ncontrol) &&
    !is.na(ncase) && !is.na(ncontrol)) {

  ntotal <- ncase + ncontrol
  pcase <- ncase / ntotal
  GAlist$study$neff[study_number] <- ntotal * pcase * (1 - pcase)

 } else if(type == "quantitative") {

  GAlist$study$neff[study_number] <- if (is.null(n)) NA_real_ else n

 } else {
  GAlist$study$neff[study_number] <- NA
 }
 GAlist$study$reference[study_number] <- reference
 GAlist$study$source[study_number] <- source
 if (!is.null(recipe$accession)) GAlist$study$accession[study_number] <- recipe$accession
 if (!is.null(recipe$input_md5)) GAlist$study$input_md5[study_number] <- recipe$input_md5

 file_stat_information <- file.path(gstat_dir, "GWAS_information.csv")
 GAlist$studyfiles <- stats::setNames(file.path(gstat_dir, paste0(GAlist$study$file, ".gz")),
                                     GAlist$study$id)
 GAlist$studyfiles[is.na(GAlist$study$file)] <- NA_character_

 # processing of summary statistics
 if(writeStatDB) {
  message("Perform quality control of external summary statistics")

  catalog_build <- .gact_catalog_build(GAlist)
  builds <- c(grch37 = "GRCh37", hg19 = "GRCh37", grch38 = "GRCh38", hg38 = "GRCh38")
  study_build <- unname(builds[tolower(trimws(build))])
  if (strand == "forward" && (length(build) != 1L || is.na(build) ||
      tolower(trimws(build)) %in% c("", "unknown"))) {
   stop("Declare the GWAS build when using forward-strand alleles.")
  }
  if (length(study_build) == 1L && !is.na(study_build) &&
      length(catalog_build) == 1L && !is.na(catalog_build) && study_build != catalog_build) {
   stop("GWAS build ", study_build, " differs from marker catalog build ", catalog_build, ".")
  }
  if (!is.data.frame(stat)) stop("stat must be a data.frame")
  stat <- as.data.frame(stat)
  if ("p" %in% names(stat)) stat$p <- as.numeric(stat$p)
  validation <- validateStatSchema(stat)
  if (!validation$ok) stop(paste(validation$errors, collapse = " | "))
  if (!("n" %in% names(stat)) && length(n) == 1L && is.finite(n)) {
   stat$n <- n
  }

  stat <- qcStatDB(GAlist = GAlist, stat = stat,
                  excludeMAFDIFF = if (isTRUE(toupper(ancestry) == "MIXED")) Inf else 0.5,
                  strand = strand)
  qc_metrics <- attr(stat, "qc_metrics")
  if (!nrow(stat)) {
   dropped <- unlist(qc_metrics$dropped_by_reason)
   dropped <- dropped[dropped > 0L]
   stop("No variants passed GWAS quality control. Dropped: ",
        paste(paste(names(dropped), dropped, sep = "="), collapse = ", "), ".")
  }
 }

 guard <- .gact_gwas_guard(gstat_dir)
 on.exit(.Call(C_gact_gwas_unlock, guard), add = TRUE)
 stage <- .gact_stage_gwas_transaction(gstat_dir)
 on.exit(.gact_restore_gwas_transaction(stage), add = TRUE, after = FALSE)
 .gact_assert_study_snapshot(file_stat_information, as.character(previous_study$id), previous_study)
 descriptor <- .gact_check_saved_studies(descriptor, gstat_dir, previous_study, last)
 if (length(descriptor) && !identical(readRDS(descriptor)$metadata$selected,GAlist$metadata$selected))
   stop("Resource selection changed. Reopen the database.")

 recipe_path <- qc_path <- NULL
 if (writeStatDB) {
  message(paste("Writing processed summary statistics to internal file:",
                GAlist$study$file[study_number]))
  file_stat <- unname(GAlist$studyfiles[study_number])
  if (file.exists(file_stat)) stop("GWAS summary statistics file already exists: ", file_stat)
  staged_stat <- file.path(stage, basename(file_stat))
  fwrite(stat, staged_stat, col.names = TRUE)
  if (!is.null(qc_metrics)) {
   qc_path <- file.path(gstat_dir, paste0(studyID, ".qc.json"))
   staged_qc <- file.path(stage, basename(qc_path))
   jsonlite::write_json(qc_metrics, staged_qc, auto_unbox = TRUE, pretty = TRUE)
   GAlist$study$qc_file[study_number] <- basename(qc_path)
   attr(GAlist, "qc_metrics") <- qc_metrics
  }
  if (!is.null(recipe)) {
   recipe$qc <- qc_metrics
   recipe_path <- file.path(gstat_dir, paste0(recipeID, ".json"))
   if (file.exists(recipe_path)) stop("GWAS recipe file already exists: ", recipe_path)
   staged_recipe <- file.path(stage, basename(recipe_path))
   jsonlite::write_json(recipe, staged_recipe, auto_unbox = TRUE, pretty = TRUE)
   GAlist$study$recipe_file[study_number] <- basename(recipe_path)
  }
  checksum <- unname(tools::md5sum(staged_stat))
  if (is.na(checksum)) stop("Cannot checksum staged GWAS file: ", staged_stat)
  GAlist$study$checksum[study_number] <- checksum
 }
 GAlist$studies <- as.data.frame(GAlist$study)
 rownames(GAlist$studies) <- GAlist$studies$id
 staged_inventory <- file.path(stage, basename(file_stat_information))
 write.csv2(GAlist$studies, file = staged_inventory, row.names = FALSE)
 staged_descriptor <- if (length(descriptor))
  tempfile(".gact-descriptor-", tmpdir = dirname(descriptor))
 staged <- c(if (writeStatDB) staged_stat, if (length(recipe_path)) staged_recipe,
             if (length(qc_path)) staged_qc)
 destinations <- c(character(), if (writeStatDB) file_stat, recipe_path, qc_path)
  if (any(file.exists(destinations))) stop("A GWAS import destination already exists.")
 .gact_record_gwas_transaction(stage, list(inventory = file_stat_information,
   descriptor = descriptor, temp_descriptor = staged_descriptor, destinations = destinations))
 suspendInterrupts({
  for (i in seq_along(staged))
   .publish_gwas_import_file(staged[i], destinations[i])
  .publish_gwas_import_file(staged_inventory, file_stat_information, replace = TRUE)
  GAlist <- .installed_append(GAlist, FALSE)
  if (length(descriptor)) {
   saved <- GAlist
   attr(saved,"descriptor_stamp") <- NULL
   if (isTRUE(saved$research$local)||length(saved$metadata$selected))
     saved[c("memberships","annotations","molecular","gtex")] <- NULL
   saveRDS(saved, staged_descriptor, compress = FALSE)
   .publish_gwas_import_file(staged_descriptor, descriptor, replace = TRUE)
  }
  .gact_commit_gwas_transaction(stage, c(destinations, file_stat_information, descriptor))
 })
 return(GAlist)
}

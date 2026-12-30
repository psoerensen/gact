# Batch ingestion and C++ worker integration --------

#' Ingest explicitly selected verified GWAS recipes
#'
#' Reads recipes.tsv and uses the selected JSON recipes as the source of study
#' metadata and column mappings. No selection means no import. Existing imports
#' are checked against GWAS_information.csv before downloading inputs. Matching
#' accession, ancestry and input checksum are skipped; changed checksums or
#' recipes require review. GWAS1, GWAS2, ... are assigned locally on publication.
#' The CSV and saved descriptor are updated after successful imports. recipes.tsv
#' and JSON recipes are not used as import-status records and are not modified.
#' The native catalog reader accepts gact CSV/TSV catalogs, quoted fields and
#' integer-valued decimal/scientific coordinates. CPRA keys are checked by parsed
#' coordinates and alleles; invalid rows identify their catalog row number.
#' Both storage modes require a finite aligned Z and apply the same verified
#' provider filters. The report and QC JSON count usable Z values, unusable
#' effects, missing backbone rows and exclusions by filter. A `MIXED` study
#' only has a matrix LD map when a compatible panel is registered for that code.
#' A subsequent import safely recovers interrupted native publication.
#'
#' @param GAlist Database descriptor list, or path to its saved RDS.
#' @param selection Required accessions or recipe filenames, or selected rows
#'   from recipes.tsv. A character selection must match exactly one recipe.
#'   Use recipe_file, ancestry and/or input_md5 to disambiguate data-frame rows.
#'   data.table selections are supported.
#'   Metadata edits to selected TSV rows do not override the JSON recipe.
#' @param workers Concurrent download, verification and native alignment workers
#'   on Unix. Recipes sharing a file use one worker. Windows runs sequentially.
#' @param storage Both modes append observed Z scores to the default gstat/matrix.
#'   "full" also retains aligned summary statistics. "z" keeps the matrix column,
#'   study metadata, verified recipe and QC. Choose on first import.
#' @param import Whether to import. FALSE checks selected recipes without
#'   downloading full inputs or changing the database.
#' @param descriptor Saved GAlist RDS path. By default find the single
#'   GAlist*.rds in the database root. The current saved descriptor is reloaded.
#' @param data_dir Optional input cache directory; defaults to download/.
#' @param out_dir Optional new report directory; defaults to recipes/reviews/.
#' @param scratch_dir Optional parent of temporary native working files.
#' @param recipe_dir Recipe directory override. Use the `recipe_dir` returned
#'   by [scanGWAS()] for recipes scanned into a different directory.
#' @param warn_coverage_below Warn in the report when usable Z values cover
#'   less than this fraction of the backbone. Defaults to 0.
#' @return With `import = TRUE`, invisibly returns the updated GAlist. Its
#'   `ingest_report` contains the per-study status, local IDs and QC counts for
#'   this call. Import issues and warnings are surfaced in a console message.
#'   With `import = FALSE`, returns the readiness report directly.
#' @export
ingestGWAS <- function(GAlist, selection, workers = 1L, import = TRUE,
                       descriptor = NULL, data_dir = NULL, out_dir = NULL,
                       scratch_dir = NULL, storage = c("full", "z"), recipe_dir = NULL,
                       warn_coverage_below = 0) {
  storage <- match.arg(storage)
  if (missing(selection) || is.null(selection) || !length(selection) ||
      (is.data.frame(selection) && !nrow(selection)))
    stop("Select studies explicitly using accessions or rows from recipes.tsv")
  descriptor_loaded <- is.character(GAlist) && length(GAlist) == 1L
  if (descriptor_loaded) {
    if (!is.null(descriptor)) stop("Supply the descriptor path only once")
    descriptor <- GAlist
    descriptor_stamp <- .gact_gwas_stamp(descriptor)
    GAlist <- readRDS(descriptor)
  }
  if (is.list(GAlist) && (!isTRUE(GAlist$research$local)||isTRUE(GAlist$metadata$pinned)))
    .check_shared(GAlist,append=TRUE)
  if (!is.list(GAlist) || length(GAlist$dirs[["gstat"]]) != 1L)
    stop("Supply a GAlist database descriptor")
  database <- dirname(normalizePath(GAlist$dirs[["gstat"]], winslash = "/", mustWork = TRUE))
  if (is.null(descriptor)) {
    candidates <- list.files(database, pattern = "^GAlist.*\\.rds$", full.names = TRUE)
    if (length(candidates) != 1L) stop("Supply descriptor: expected one saved GAlist RDS in the database root")
    descriptor <- candidates
  }
  descriptor <- normalizePath(descriptor, winslash = "/", mustWork = TRUE)
  if (.gact_recover_gwas(GAlist$dirs[["gstat"]], import)) descriptor_loaded <- FALSE
  if (!descriptor_loaded) descriptor_stamp <- .gact_gwas_stamp(descriptor)
  current <- if (descriptor_loaded) GAlist else readRDS(descriptor)
  if(isTRUE(current$metadata$pinned)||!identical(current$metadata$selected,GAlist$metadata$selected))
    stop("Pinned or changed resource selection. Reopen the current database.")
  if (!identical(normalizePath(current$dirs[["gstat"]], winslash = "/", mustWork = TRUE),
                 normalizePath(GAlist$dirs[["gstat"]], winslash = "/", mustWork = TRUE)))
    stop("descriptor belongs to a different database")
  recipes <- normalizePath(.gact_recipe_dir(GAlist, recipe_dir), winslash = "/", mustWork = TRUE)
  tsv <- file.path(recipes, "recipes.tsv")
  if (!file.exists(tsv)) stop("Run scanGWAS() to create recipes/recipes.tsv first")
  inventory <- data.table::fread(tsv, sep = "\t", colClasses = "character", data.table = FALSE)
  keys <- c("accession", "ancestry", "input_md5", "recipe_file")
  if (!all(keys %in% names(inventory))) stop("recipes.tsv is missing recipe identity columns")
  if (is.character(selection)) {
    if (anyNA(selection) || any(!nzchar(selection)) || anyDuplicated(selection))
      stop("Supply unique, nonempty study accessions or recipe filenames")
    hits <- lapply(selection, function(key)
      which(inventory$accession == key | inventory$recipe_file == key))
  } else if (is.data.frame(selection) && !anyDuplicated(names(selection))) {
    selection <- as.data.frame(selection)
    fields <- intersect(keys, names(selection))
    if (!any(c("accession", "recipe_file") %in% fields) || anyNA(selection[fields]))
      stop("Select rows using accession or recipe_file, with nonmissing identity fields")
    hits <- lapply(seq_len(nrow(selection)), function(i) {
      match <- rep(TRUE, nrow(inventory))
      for (field in fields) match <- match & inventory[[field]] == as.character(selection[[field]][i])
      which(match)
    })
  } else stop("selection must be accessions, recipe filenames or selected recipes.tsv rows")
  if (any(lengths(hits) != 1L))
    stop("Each selection must match exactly one recipe; use recipe_file and ancestry/input_md5 to disambiguate")
  indices <- unlist(hits, use.names = FALSE)
  if (anyDuplicated(indices)) stop("The same recipe was selected more than once")
  rows <- lapply(indices, function(i) .gact_indexed_recipe(recipes, inventory[i, , drop = FALSE]))
  manifest <- as.data.frame(data.table::rbindlist(rows, fill = TRUE))
  result <- .gact_run_gwas_manifest(manifest, descriptor, GAlist = current, descriptor_stamp = descriptor_stamp,
    data_dir = data_dir, out_dir = out_dir,
    import = import, engine = "cpp", workers = workers, scratch_dir = scratch_dir, storage = storage,
    recipe_dir = recipes, warn_coverage_below = warn_coverage_below)
  if (!import) return(invisible(result$report))
  report <- result$report
  result$GAlist$ingest_report <- report
  diagnostics <- report$issues
  no_issue <- is.na(diagnostics) | !nzchar(diagnostics)
  diagnostics[no_issue] <- report$warnings[no_issue]
  flagged <- which(!is.na(diagnostics) & nzchar(diagnostics))
  if (length(flagged)) {
    first <- flagged[1L]
    summary <- if (length(flagged) > 1L)
      paste(length(flagged), "GWAS imports have diagnostics.\n")
    message(summary, "GWAS ", report$accession[first], " (", manifest$ancestry[first], ")\n",
            diagnostics[first], "\nSee GAlist$ingest_report for details.")
  }
  invisible(result$GAlist)
}

.gact_recipe_filename <- function(name) {
  !is.na(name) & grepl("^[A-Za-z0-9][A-Za-z0-9._-]*\\.json$", name)
}

.gact_indexed_recipe <- function(recipes, key) {
  name <- key$recipe_file
  if (!.gact_recipe_filename(name))
    stop("Invalid recipe_file in recipes.tsv")
  path <- file.path(recipes, name)
  recipe <- .gact_study_design(jsonlite::read_json(path))
  for (field in c("accession", "ancestry", "input_md5")) {
    if (!identical(recipe[[field]], key[[field]])) stop("Recipe identity differs from recipes.tsv: ", name)
  }
  if (!identical(name, basename(.gact_verified_recipe_path(recipes, recipe$accession, recipe$input_md5))))
    stop("Recipe filename does not match its accession/checksum: ", name)
  fields <- intersect(c("accession", "filename", "cohort_evidence", .gact_design_fields,
                        .gact_gwas_metadata_fields), names(recipe))
  row <- lapply(recipe[fields], function(value) {
    if (is.null(value) || !length(value)) return(NA)
    if (!is.atomic(value) || length(value) != 1L) stop("Recipe study metadata must be scalar: ", name)
    value
  })
  row$url <- recipe$input_url
  row$md5 <- recipe$input_md5
  row <- as.data.frame(row, stringsAsFactors = FALSE)
  if (is.null(.gact_read_verified_recipe(path, row))) stop("Recipe is not verified: ", name)
  if (row$ancestry == "UNKNOWN")
    stop("Ancestry is unresolved. Review the recipe metadata before import: ", name)
  row$recipe_file <- name
  row
}

#' Download, review, and ingest GWAS studies from a manifest
#'
#' Each row represents one study. New inputs are downloaded or read from the
#' local cache and checked against the supplied MD5. Automatic import requires
#' a verified source and header match from [inspectGWAS()] and a passing
#' preview. Review the per-study inspection files for rows marked for review.
#' Files downloaded by gact are removed after a successful import and descriptor
#' save. Preview runs, failed imports, and inputs supplied directly to the
#' cache retain their files.
#'
#' @param manifest A TSV path or data frame with `accession`, `filename`,
#'   `url`, `md5`, `source`, `trait`, `type`, `build`, and `ancestry`.
#'   Use unique accessions and filenames, a basename with a supported file
#'   extension, and an HTTPS URL. URL can be blank for a cached file.
#'   Original Pan-UKB ancestry recipes may share a filename when their URL and
#'   checksum agree and the ancestries differ. The download cache reuses that file.
#'   Shared study metadata can be supplied through `defaults`. Other metadata
#'   fields from [inspectGWAS()] are optional.
#' @param descriptor Path to the existing database's GAlist RDS. Successful
#'   imports update this file. Previously imported studies are detected by
#'   accession and ancestry in GWAS_information.csv, including legacy Catalog
#'   study URLs in `reference`. Input checksum conflicts require review.
#' @param data_dir Download and cache directory. Defaults to the database's
#'   download directory.
#' @param out_dir New or empty report directory outside `data_dir`. Use a
#'   fresh report directory on subsequent runs to preserve earlier reports.
#'   Defaults to a new batch directory under the database's recipes/reviews.
#' @param knowledge Path to verified `formats.json` from [inspectGWAS()].
#'   With no verified match, the workflow produces a preview for review.
#' @param defaults Named list of shared study metadata for this release.
#'   Nonempty manifest values take precedence. A GWAS Catalog accession
#'   supplies the study URL when `reference` is missing.
#' @param import Import automatically after a verified preview. Use `FALSE`
#'   to check readiness without importing studies. A matching verified
#'   [scanGWAS()] recipe in the database's `recipes/` directory avoids a full
#'   download in this mode. Importing still verifies the full input checksum.
#' @param preview_rows Maximum number of rows per preview.
#' @param engine Select the R importer or the C++ batch engine for supported
#'   verified gzip TSV profiles. C++ supports optional mapped per-variant `n`.
#'   Missing counts are retained and never filled from study-level metadata.
#'   Duplicate rows with different `n` conflict. The study QC reports retained
#'   rows with and without sample sizes as `n_with_sample_size` and
#'   `n_missing_sample_size`.
#' @param workers Number of C++ staging workers on Unix. Windows uses one worker.
#' @param scratch_dir Parent directory for temporary C++ working files.
#'   Defaults to SLURM_TMPDIR when available, or R's temporary directory.
#'   Each run removes its own working directory when it exits. A writable
#'   marker directory caches the reusable C++ index across imports.
#' @param liftover_map Directory from [buildLiftoverMap()]. The C++ engine
#'   automatically uses the installed map for GRCh37 inputs targeting GRCh38.
#'   Supply this argument to override the installed map. With a map,
#'   inputs with a verified forward-strand profile are checked against both
#'   builds using the mapped chromosome, position and allele columns.
#'   The declared build must agree. GRCh37
#'   variants are lifted during alignment to the GRCh38 catalog using the saved
#'   index. The study QC includes lifted rows and unmapped liftover drops.
#' @return Invisibly, the per-study report written to `manifest_review.tsv`.
#'   Status is `imported`, `already_imported`, `ready`, or `needs_review`.
#'   Preview QC warnings are reported separately. Full-data QC counts are
#'   included for newly imported studies. The `cleanup` column records the
#'   outcome for managed downloads.
#'   The out_dir attribute gives the batch report directory.
#' @export
runGWASManifest <- function(manifest, descriptor, data_dir = NULL, out_dir = NULL,
                            knowledge = NULL, defaults = list(), import = TRUE,
                            preview_rows = 1000L, engine = c("R", "cpp"), workers = 1L,
                            scratch_dir = NULL, liftover_map = NULL) {
  result <- .gact_run_gwas_manifest(manifest, descriptor, data_dir = data_dir,
    out_dir = out_dir, knowledge = knowledge, defaults = defaults, import = import,
    preview_rows = preview_rows, engine = match.arg(engine), workers = workers,
    scratch_dir = scratch_dir, liftover_map = liftover_map)
  invisible(result$report)
}

.gact_run_gwas_manifest <- function(manifest, descriptor, GAlist = readRDS(descriptor),
                                    data_dir = NULL, out_dir = NULL, knowledge = NULL,
                                    defaults = list(), import = TRUE, preview_rows = 1000L,
                                    engine, workers = 1L, scratch_dir = NULL, liftover_map = NULL,
                                    descriptor_stamp = NULL, storage = NULL, recipe_dir = NULL,
                                    warn_coverage_below = 0) {
  if (missing(GAlist)) {
    .gact_recover_gwas(GAlist$dirs[["gstat"]], import)
    descriptor_stamp <- .gact_gwas_stamp(descriptor)
    GAlist <- readRDS(descriptor)
  }
  if (import) .check_shared(GAlist, append=TRUE)
  if (!is.null(liftover_map) && engine != "cpp") stop("liftover_map requires engine = 'cpp'")
  if (length(workers) != 1L || !is.finite(workers) || workers < 1 ||
      workers > .Machine$integer.max || workers != floor(workers)) stop("workers must be a positive integer")
  required <- c("accession", "filename", "url", "md5", "source", "trait",
                "type", "build", "ancestry")
  required_values <- setdiff(required, "url")
  if (is.character(manifest) && length(manifest) == 1L) {
    manifest <- data.table::fread(file = manifest, sep = "\t", data.table = FALSE)
  }
  if (!is.data.frame(manifest) || !nrow(manifest) || anyDuplicated(names(manifest)) ||
      !all(required %in% union(names(manifest), names(defaults)))) {
    stop("Supply a nonempty manifest with columns: ", paste(required, collapse = ", "))
  }
  if (!is.list(defaults) || (length(defaults) &&
      (is.null(names(defaults)) || anyDuplicated(names(defaults)) ||
       !all(names(defaults) %in% .gact_gwas_metadata_fields) ||
       !all(lengths(defaults) == 1L)))) {
    stop("defaults must be a named list of scalar study metadata")
  }
  if (!identical(import, TRUE) && !identical(import, FALSE)) {
    stop("import must be TRUE or FALSE")
  }
  if (!is.numeric(warn_coverage_below) || length(warn_coverage_below) != 1L ||
      !is.finite(warn_coverage_below) || warn_coverage_below < 0 || warn_coverage_below > 1)
    stop("warn_coverage_below must be a fraction in [0,1]")
  factors <- vapply(manifest, is.factor, logical(1))
  manifest[factors] <- lapply(manifest[factors], as.character)
  for (field in names(defaults)) {
    if (!field %in% names(manifest)) manifest[[field]] <- NA
    value <- manifest[[field]]
    value[is.na(value) | !nzchar(trimws(as.character(value)))] <- defaults[[field]]
    manifest[[field]] <- value
  }
  manifest[required] <- lapply(manifest[required], function(x) trimws(as.character(x)))
  if (!is.null(knowledge)) knowledge <- normalizePath(knowledge, mustWork = TRUE)
  descriptor <- normalizePath(descriptor, winslash = "/", mustWork = TRUE)
  build <- .gact_catalog_build(GAlist)
  map_info <- NULL
  gstat <- GAlist$dirs[["gstat"]]
  if (length(gstat) != 1L || is.na(gstat) || !dir.exists(gstat)) {
    stop("GAlist must point to an existing gstat directory")
  }
  inventory <- file.path(gstat, "GWAS_information.csv")
  imported <- data.frame()
  inventory_ids <- if (file.exists(inventory)) {
    imported <- read.csv2(inventory, colClasses = "character")
    ids <- imported$id
    if (is.null(ids)) stop("GWAS_information.csv is missing the id column")
    ids
  } else character()
  study_ids <- as.character(GAlist$study$id)
  if (anyDuplicated(study_ids) || anyDuplicated(inventory_ids) ||
      !setequal(study_ids, as.character(inventory_ids))) {
    stop("GAlist study IDs differ from GWAS_information.csv. Load the current descriptor.")
  }
  for (field in intersect(c("accession", "reference", "ancestry", "input_md5", "recipe_checksum"),
                          intersect(names(imported), names(GAlist$study)))) {
    expected <- as.character(GAlist$study[[field]][match(imported$id, study_ids)])
    actual <- imported[[field]]
    same <- (is.na(expected) & is.na(actual)) | (!is.na(expected) & !is.na(actual) & expected == actual)
    if (!all(same)) stop("GAlist import identity differs from GWAS_information.csv: ", field)
  }

  database <- dirname(gstat)
  recipes <- .gact_recipe_dir(GAlist, recipe_dir)
  if (is.null(data_dir)) {
    if ("download" %in% names(GAlist$dirs)) data_dir <- GAlist$dirs[["download"]]
    if (!length(data_dir) || is.na(data_dir)) data_dir <- file.path(database, "download")
  }
  if (is.null(out_dir)) {
    out_dir <- tempfile("batch-", tmpdir = file.path(recipes, "reviews"))
  }
  data_dir <- .gact_gwas_output_path(path.expand(data_dir))
  out_dir <- .gact_gwas_output_path(path.expand(out_dir))
  input_key <- .gact_gwas_path_key(data_dir)
  output_key <- .gact_gwas_path_key(out_dir)
  if (output_key == input_key || startsWith(output_key, paste0(input_key, "/"))) {
    stop("out_dir must be outside data_dir")
  }
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
    stop("out_dir must be new or empty")
  }
  for (path in c(data_dir, out_dir)) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE)) {
      stop("Cannot create directory: ", path)
    }
  }

  data.table::fwrite(manifest, file.path(out_dir, "manifest.tsv"), sep = "\t", na = "NA")
  accessions <- toupper(manifest$accession)
  filenames <- .gact_gwas_path_key(manifest$filename)
  repeated_file <- duplicated(filenames) | duplicated(filenames, fromLast = TRUE)
  identity <- paste(accessions, toupper(manifest$ancestry))
  duplicate <- duplicated(identity) | duplicated(identity, fromLast = TRUE) |
    (repeated_file & !.gact_shared_panukb_inputs(manifest))
  jobs <- vector("list", nrow(manifest))
  verified_files <- new.env(parent = emptyenv())
  report <- data.frame(accession = manifest$accession, filename = manifest$filename,
    status = "needs_review", study_id = NA_character_, recipe = NA_character_,
    issues = NA_character_, warnings = NA_character_, cleanup = NA_character_,
    n_input = NA_integer_, n_final = NA_integer_, n_dropped = NA_integer_,
    n_flipped = NA_integer_, n_observed_z = NA_integer_, n_unusable_effect = NA_integer_,
    n_missing_backbone = NA_integer_, n_backbone = NA_integer_,
    n_provider_low_confidence = NA_integer_, n_provider_info = NA_integer_,
    qc_file = NA_character_, stringsAsFactors = FALSE)
  for (i in seq_len(nrow(manifest))) {
    row <- manifest[i, , drop = FALSE]
    tryCatch({
      accession <- accessions[[i]]
      if (!grepl("^[A-Z0-9][A-Z0-9._-]*$", accession) || duplicate[[i]]) {
        stop("Invalid or duplicate accession or duplicate filename")
      }
      hits <- .gact_gwas_inventory_match(imported, row, strict = "recipe_file" %in% names(row))
      if (length(hits) > 1L) stop("Accession matches multiple imported studies")
      if (length(hits)) {
        study_id <- imported$id[hits]
        study_file <- unname(GAlist$studyfiles[study_id])
        if (identical(imported$storage[hits], "z")) {
          .gact_matrix_column(GAlist, study_id)
        } else if (length(study_file) != 1L || is.na(study_file) || !file.exists(study_file)) {
          stop("Stored summary statistics are missing for ", study_id)
        }
        old_md5 <- imported$input_md5[hits]
        if (length(old_md5) && !is.na(old_md5) &&
            !identical(tolower(old_md5), tolower(row$md5))) {
          stop("Accession was imported with a different input checksum")
        }
        old_recipe <- imported$recipe_checksum[hits]
        if (length(old_recipe) && !is.na(old_recipe) && "recipe_file" %in% names(row)) {
          recipe_path <- file.path(recipes, basename(row$recipe_file))
          actual <- unname(tools::md5sum(recipe_path))
          if (is.na(actual) || !identical(actual, old_recipe)) stop("Imported study has a different verified recipe; review before retrying")
          previous <- jsonlite::read_json(recipe_path)
          if (!.gact_same_quality_policy(previous$quality_filters,
                                         .gact_quality_filters(previous, previous$quality_filters)))
            stop("Imported study uses an older quality policy. Review it before retrying.")
        }
        report$status[i] <- "already_imported"
        report$study_id[i] <- study_id
        next
      }
      if (anyNA(row[required_values]) || any(!nzchar(unlist(row[required_values])))) {
        stop("Missing required study metadata")
      }
      if (!row$type %in% c("binary", "quantitative") ||
          !row$build %in% c("GRCh37", "GRCh38")) {
        stop("Specify type (binary or quantitative) and build (GRCh37 or GRCh38)")
      }
      needs_lift <- !identical(build, row$build)
      map_dir <- liftover_map
      if (is.null(map_dir) && needs_lift && engine == "cpp" && identical(build, "GRCh38")) {
        installed <- .gact_liftover_dir(GAlist)
        if (dir.exists(installed)) map_dir <- installed
      }
      if (needs_lift && (is.null(map_dir) || !identical(build, "GRCh38") ||
                         !identical(row$build, "GRCh37"))) {
        stop("Verify that the study and marker catalog use the same genome build")
      }
      if (!grepl("^[[:alnum:]][[:alnum:]_. -]*\\.(tsv|txt|csv|sumstats|imp)(\\.(gz|bgz|bz2|xz))?$",
                 row$filename, ignore.case = TRUE)) {
        stop("filename must be a basename with a supported summary-statistics extension")
      }
      if (grepl("^GCST[0-9]+$", accession) &&
          (is.null(row$reference) || is.na(row$reference) || !nzchar(row$reference))) {
        row$reference <- .gact_gwas_catalog_url(accession)
      }
      path <- .gact_verified_recipe_path(recipes, accession, row$md5)
      recipe <- .gact_read_verified_recipe(path, row)
      if (is.null(recipe) && "recipe_file" %in% names(row))
        stop("Selected verified recipe is missing or unverified; rescan before ingestion")
      inspected <- is.null(recipe)
      file <- NULL
      if (inspected) {
        file <- .gact_gwas_manifest_file(row, data_dir, verified_files)
        pattern <- paste0("^", gsub(".", "[.]", row$filename, fixed = TRUE), "$")
        inspection <- inspectGWAS(data_dir, row, file.path(out_dir, sprintf("study_%05d", i)),
                                  file_column = "filename", knowledge = knowledge,
                                  preview_rows = preview_rows,
                                  pattern = pattern, recursive = FALSE, reader = engine)
        entry <- inspection$review
        if (nrow(entry) != 1L || !identical(entry$file, file) || entry$metadata_matches != 1L) {
          stop("Could not isolate the manifest input in the download directory")
        }
        report$recipe[i] <- entry$recipe
        recipe <- jsonlite::read_json(entry$recipe)
        issues <- recipe$inspection_issues
        if (!isTRUE(entry$preview_ok) || !isTRUE(recipe$inspection$profile_reused) || length(issues)) {
          stop(paste(c("Review the preview or verified format", issues), collapse = " | "))
        }
        recipe$accession <- accession
        recipe$input_md5 <- tolower(row$md5)
        recipe$input_url <- row$url
        if (engine == "cpp") .gact_cpp_gwas_mapping(recipe)
      } else {
        report$recipe[i] <- path
        if (!.gact_same_quality_policy(recipe$quality_filters,
                       .gact_quality_filters(recipe, recipe$quality_filters)))
          stop("Pan-UKB recipe predates ancestry-specific quality filtering. Rescan in a new recipe directory.")
        if (import && engine != "cpp") {
          file <- .gact_gwas_manifest_file(row, data_dir, verified_files)
          recipe$file_name <- file
        }
      }
      forward <- identical(recipe$strand, "forward")
      if (identical(recipe$source, "GWAS Catalog original") && is.null(map_dir)) {
        map_dir <- .gact_liftover_dir(GAlist)
        if (is.null(recipe$build_check)) stop("Original Catalog recipe needs a verified build")
      }
      if (!is.null(map_dir) && (needs_lift || forward)) {
        if (!forward || !identical(build, "GRCh38"))
          stop("Liftover requires a GRCh38 catalog and a verified forward-strand profile")
        if (is.null(map_info)) map_info <- .gact_liftover_index(map_dir, GAlist)
        check <- recipe$build_check
        if (is.null(check)) {
          if (is.null(file)) file <- .gact_gwas_manifest_file(row, data_dir, verified_files)
          preview <- .gact_cpp_gwas_preview(file, preview_rows, 0L)
          mapping <- unlist(recipe$mapping)
          preview <- stats::setNames(preview[unname(mapping[c("chr", "pos", "nea", "ea")])],
                                    .gact_liftover_stat_keys)
          check <- verifyGWASBuild(preview, map_dir)
          check$index_md5 <- map_info$md5
          recipe$build_check <- check
          if (inspected) jsonlite::write_json(recipe, entry$recipe, pretty = TRUE, auto_unbox = TRUE)
        }
        if (!identical(check$index_md5, map_info$md5) || !identical(check$build, row$build)) {
          stop("Preview does not verify the declared build ", row$build, " with this map (",
               check$grch37_only, " GRCh37-only, ", check$grch38_only, " GRCh38-only)")
        }
        recipe$filename <- row$filename
        recipe$verified <- TRUE
      }
      report$warnings[i] <- paste(c(unlist(recipe$validation$warnings), .gact_quality_warnings(recipe)),
                                  collapse = " | ")
      if (!import) {
        report$status[i] <- "ready"
        next
      }
      if (engine == "cpp") {
        jobs[[i]] <- list(recipe = recipe, row = row,
                          lift_index = if (needs_lift) map_info$path else NULL)
        next
      }
      supplied_fields <- setdiff(.gact_gwas_metadata_fields, c("study_n_total", "study_n_case", "study_n_control"))
      supplied <- Filter(Negate(is.null), recipe[intersect(supplied_fields, names(recipe))])
      result <- do.call(ingestStatDB, c(list(GAlist = GAlist,
        stat = .gact_gwas_read_source(file, skip = 0L), schema = recipe$mapping,
        recipe = recipe, descriptor = descriptor), supplied))
      GAlist <- result$GAlist
      report$status[i] <- "imported"
      report$study_id[i] <- tail(GAlist$study$id, 1L)
      if (!is.null(result$cleanup)) {
        report$cleanup[i] <- result$cleanup$status
        warnings <- c(recipe$validation$warnings, result$cleanup$warning)
        report$warnings[i] <- paste(unlist(warnings), collapse = " | ")
      }
      for (field in c("n_input", "n_final", "n_dropped", "n_flipped")) {
        report[[field]][i] <- result$qc[[field]]
      }
      rm(result)
    }, error = function(e) {
      report$issues[i] <<- conditionMessage(e)
    })
  }
  if (any(lengths(jobs) > 0L)) {
    work_dir <- .gact_gwas_work_dir(scratch_dir)
    on.exit(unlink(work_dir, recursive = TRUE), add = TRUE)
    batch <- .gact_cpp_gwas_batch(GAlist, descriptor, jobs, report, recipes, work_dir,
                                  as.integer(workers), descriptor_stamp, data_dir, verified_files, storage,
                                  out_dir, warn_coverage_below)
    GAlist <- batch$GAlist
    report <- batch$report
  }
  data.table::fwrite(report, file.path(out_dir, "manifest_review.tsv"), sep = "\t", na = "NA")
  attr(report, "out_dir") <- out_dir
  list(GAlist = GAlist, report = report)
}

.gact_gwas_catalog_url <- function(accession) {
  paste0("https://www.ebi.ac.uk/gwas/studies/", accession)
}

.gact_gwas_manifest_matches <- function(study, accession) {
  explicit <- which(toupper(study$accession) == accession)
  catalog_url <- .gact_gwas_catalog_url(accession)
  legacy <- which(sub("/$", "", as.character(study$reference)) == catalog_url)
  union(explicit, legacy)
}

.gact_gwas_inventory_match <- function(study, row, strict = FALSE) {
  hits <- .gact_gwas_manifest_matches(study, toupper(row$accession))
  if (!length(hits)) return(hits)
  ancestry <- toupper(trimws(as.character(study$ancestry[hits])))
  if (length(ancestry) != length(hits)) ancestry <- rep(NA_character_, length(hits))
  unknown <- is.na(ancestry) | !nzchar(ancestry) | ancestry %in% c("UNKNOWN", "NOT REPORTED")
  if (strict && any(unknown)) stop("Stored ancestry is missing; review the existing import")
  hits <- hits[unknown | ancestry == toupper(trimws(row$ancestry))]
  if (strict && length(hits)) {
    checksum <- study$input_md5[hits]
    if (length(checksum) != length(hits) || anyNA(checksum) || any(!nzchar(checksum)))
      stop("Stored input checksum is missing; review the existing import")
  }
  hits
}

.gact_gwas_stamp <- function(path) {
  info <- file.info(path)
  if (anyNA(info$size) || any(info$isdir)) stop("Missing GWAS input: ", paste(path, collapse = ", "))
  sprintf("%.0f/%.17g/%.17g", info$size, as.numeric(info$mtime), as.numeric(info$ctime))
}

.gact_gwas_manifest_file <- function(row, data_dir, verified = new.env(parent = emptyenv())) {
  expected <- tolower(row$md5)
  if (!grepl("^[a-f0-9]{32}$", expected)) stop("Supply the provider's MD5 checksum")
  file <- file.path(data_dir, row$filename)
  cached <- file.exists(file)
  if (!cached) {
    lock <- paste0(file, ".download-lock")
    if (!dir.create(lock, showWarnings = FALSE)) {
      stop("Cannot lock download cache for ", row$filename)
    }
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)
    cached <- file.exists(file)
  }
  candidate <- file
  if (cached) {
    candidate <- normalizePath(file, winslash = "/", mustWork = TRUE)
    if (!identical(dirname(candidate), data_dir) || dir.exists(candidate)) {
      stop("Cached input must be a file inside data_dir")
    }
  } else {
    if (is.na(row$url) || !grepl("^https://", row$url, ignore.case = TRUE)) {
      stop("Missing cached input or HTTPS download URL")
    }
    candidate <- tempfile(".gact-download-", tmpdir = data_dir)
    on.exit(unlink(candidate), add = TRUE)
    curl::curl_download(row$url, candidate, mode = "wb")
  }
  stamp <- .gact_gwas_stamp(candidate)
  if (!identical(verified[[candidate]], list(md5 = expected, stamp = stamp))) {
    if (!identical(unname(tools::md5sum(candidate)), expected) ||
        !identical(.gact_gwas_stamp(candidate), stamp))
      stop("Input MD5 checksum mismatch or file changed: ", row$filename)
  }
  if (!cached) {
    receipt <- tempfile(".gact-download-receipt-", tmpdir = data_dir)
    on.exit(unlink(receipt, expand = FALSE), add = TRUE)
    jsonlite::write_json(list(url = row$url, md5 = expected), receipt, auto_unbox = TRUE)
    .publish_gwas_import_file(candidate, file)
    .publish_gwas_import_file(receipt, paste0(file, ".gact-download.json"), replace = TRUE)
  }
  file <- normalizePath(file, winslash = "/", mustWork = TRUE)
  verified[[file]] <- list(md5 = expected, stamp = if (cached) stamp else .gact_gwas_stamp(file))
  file
}

.gact_gwas_cleanup_download <- function(recipe, verified_stamp = NULL) {
  if (!is.list(recipe)) return(NULL)
  file <- recipe[["file_name"]]
  url <- recipe[["input_url"]]
  md5 <- recipe[["input_md5"]]
  fields <- list(file, url, md5)
  if (!all(lengths(fields) == 1L) || !all(vapply(fields, is.character, logical(1))) ||
      anyNA(unlist(fields)) || !nzchar(file) ||
      !grepl("^https://", url, ignore.case = TRUE) || !grepl("^[a-f0-9]{32}$", md5)) {
    return(NULL)
  }
  receipt <- paste0(file, ".gact-download.json")
  if (!file.exists(receipt)) return(NULL)
  tryCatch({
    lock <- paste0(file, ".download-lock")
    if (!dir.create(lock, showWarnings = FALSE)) stop("the download cache is locked")
    on.exit(unlink(lock, recursive = TRUE, expand = FALSE), add = TRUE)
    if (!identical(jsonlite::read_json(receipt), list(url = url, md5 = md5))) {
      stop("the download receipt does not match")
    }
    if (!file.exists(file)) return(list(status = "already_absent"))
    if (dir.exists(file) || !identical(normalizePath(file, winslash = "/", mustWork = TRUE), file) ||
        (!identical(.gact_gwas_stamp(file), verified_stamp) &&
         !identical(unname(tools::md5sum(file)), md5))) {
      stop("the input path or checksum changed")
    }
    if (!suppressWarnings(file.remove(file))) stop("the file could not be removed")
    list(status = "removed")
  }, error = function(e) {
    list(status = "retained", warning = paste0("Download cleanup skipped: ", conditionMessage(e)))
  })
}

.gact_cpp_gwas_preview <- function(file, rows, skip, prefix = FALSE) {
  if (!grepl("\\.tsv\\.(gz|bgz)$", file, ignore.case = TRUE) || skip != 0L ||
      rows >= .Machine$integer.max) {
    stop("The C++ reader expects a gzip TSV with a header on the first line")
  }
  text <- .Call(C_gact_gwas_preview, file, as.integer(rows), prefix)
  if (length(strsplit(text, "\n", fixed = TRUE)[[1L]]) < 2L) stop("Preview has no data rows")
  data.table::fread(text = text, sep = "\t", nrows = rows, data.table = FALSE, check.names = FALSE)
}

.gact_quality_filters <- function(recipe, filters = NULL) {
  headers <- unlist(recipe$inspection$headers, use.names = FALSE)
  ancestry <- recipe$ancestry
  panukb <- startsWith(recipe$source %||% "", "Pan-UK Biobank ")
  original <- startsWith(recipe$source %||% "", "Pan-UK Biobank original ")
  filters <- filters %||% list()
  if (!is.list(filters) || (length(filters) &&
      (is.null(names(filters)) || anyDuplicated(names(filters)) ||
       !all(names(filters) %in% c("low_confidence", "info")))))
    stop("Quality policy supports low_confidence and info")
  column <- paste0("low_confidence_", ancestry)
  if (!original && !column %in% headers) column <- "low_confidence"
  if (panukb && length(ancestry) == 1L && ancestry %in% .gact_panukb_ancestries &&
      column %in% headers && is.null(filters$low_confidence))
    filters$low_confidence <- list(column = column,
      evidence = "https://pan.ukbb.broadinstitute.org/docs/per-phenotype-files/#population-specific-fields-1")
  for (name in names(filters)) {
    rule <- filters[[name]]
    if (!is.list(rule) || !is.character(rule$column) || length(rule$column) != 1L ||
        !rule$column %in% headers || !is.character(rule$evidence) || length(rule$evidence) != 1L ||
        is.na(rule$evidence) || !nzchar(trimws(rule$evidence)))
      stop("Quality filters require a preview column and provider evidence: ", name)
    if (panukb && name == "low_confidence" && !identical(rule$column, column))
      stop("Pan-UKB low_confidence column must match the recipe ancestry")
    suffix <- toupper(sub("^.*_", "", rule$column))
    if (panukb && name == "info" && suffix %in% .gact_panukb_ancestries && suffix != ancestry)
      stop("Pan-UKB INFO column must match the recipe ancestry")
    if (name == "info" && (!is.numeric(rule$min) || length(rule$min) != 1L ||
                          !is.finite(rule$min) || rule$min < 0 || rule$min > 1))
      stop("INFO filter requires min in [0,1]")
    filters[[name]] <- rule[if (name == "info") c("column", "evidence", "min") else c("column", "evidence")]
  }
  filters[intersect(c("low_confidence", "info"), names(filters))]
}

.gact_same_quality_policy <- function(a, b) {
  canonical <- function(filters) {
    filters <- filters %||% list()
    lapply(filters[sort(names(filters) %||% character())], function(rule) rule[sort(names(rule))])
  }
  isTRUE(all.equal(canonical(a), canonical(b), tolerance = 0))
}

.gact_quality_preview <- function(sample, filters) {
  if (length(filters$low_confidence)) {
    flag <- tolower(as.character(sample[[filters$low_confidence$column]]))
    if (any(!is.na(flag) & !flag %in% c("", "true", "false", "0", "1", ".", "na", "nan")))
      stop("Invalid low-confidence flag in preview")
    sample <- sample[flag %in% c("false", "0"), , drop = FALSE]
  }
  if (length(filters$info)) {
    raw <- sample[[filters$info$column]]
    info <- suppressWarnings(as.numeric(raw))
    if (any(!is.na(raw) & !as.character(raw) %in% c("", ".", "NA", "NaN") &
            (!is.finite(info) | info < 0 | info > 1)))
      stop("Invalid INFO in preview")
    sample <- sample[is.finite(info) & info >= filters$info$min, , drop = FALSE]
  }
  if (length(filters) && !nrow(sample)) stop("No preview rows pass the provider quality filters")
  sample
}

.gact_quality_columns <- function(headers) {
  grep("^(low_confidence|info|imputation_info|imputation_quality)(_|$)",
       headers, value = TRUE, ignore.case = TRUE)
}

.gact_quality_warnings <- function(recipe) {
  columns <- .gact_quality_columns(unlist(recipe$inspection$headers, use.names = FALSE))
  active <- vapply(recipe$quality_filters, `[[`, character(1), "column")
  unused <- setdiff(columns, active)
  if (length(unused)) paste("Unused provider quality columns:", paste(unused, collapse = ", "))
}

.gact_cpp_gwas_mapping <- function(recipe) {
  fields <- c("chr", "pos", "ea", "nea", "b", "seb", "p", "eaf", "n")
  mapping <- unlist(recipe$mapping)
  mapping <- mapping[!is.na(mapping)]
  header <- unlist(recipe$inspection$headers, use.names = FALSE)
  if (!all(fields[1:7] %in% names(mapping)) ||
      !all(names(mapping) %in% c("marker", fields)) ||
      anyDuplicated(header) || any(!nzchar(header)) ||
      any(grepl('[,"\t\r\n]', header)) ||
      any(c("ncase", "ncontrol", "z", "z_score") %in% header) ||
      !identical(recipe$effect_scale, "beta") ||
      !isTRUE(recipe$p_scale %in% c("p", "neglog10p")) ||
      !is.null(recipe[["n"]])) {
    stop("Verified recipe is outside the C++ profile. Use the R engine for this study")
  }
  if (length(setdiff(.gact_gwas_n_columns(header), mapping["n"])) ||
      ("n" %in% names(mapping) && !mapping[["n"]] %in% header))
    stop("Per-variant n columns require an explicit, unambiguous sample-size mapping")
  if (startsWith(recipe$source %||% "", "Pan-UK Biobank original ") &&
      "eaf" %in% names(mapping) && mapping[["eaf"]] != paste0("af_", recipe$ancestry))
    stop("Pan-UKB study EAF must match the recipe ancestry")
  native <- unname(as.character(mapping[fields]))
  filters <- .gact_quality_filters(recipe, recipe$quality_filters %||% list())
  if (length(filters$low_confidence)) attr(native, "low_confidence") <- filters$low_confidence$column
  if (length(filters$info)) {
    attr(native, "info") <- filters$info$column
    attr(native, "min_info") <- filters$info$min
  }
  native
}

.gact_liftover_index <- function(map_dir, ga) {
  manifest <- .gact_liftover_map_manifest(map_dir)
  index <- manifest$index
  if (!identical(index$file, "index.bin") || !isTRUE(grepl("^[a-f0-9]{32}$", index$md5)))
    stop("Use buildLiftoverMap() to prepare the reusable liftover index")
  catalog <- file.path(ga$dirs[["marker"]], "markers.txt.gz")
  if (!identical(unname(tools::md5sum(catalog)), manifest$inputs$marker_catalog$md5))
    stop("Liftover map was built for a different GRCh38 marker catalog")
  path <- normalizePath(file.path(map_dir, index$file), winslash = "/", mustWork = TRUE)
  if (!identical(unname(tools::md5sum(path)), index$md5)) stop("Liftover index checksum mismatch")
  list(path = path, md5 = index$md5)
}

.gact_gwas_work_dir <- function(parent) {
  if (is.null(parent)) {
    parent <- Sys.getenv("SLURM_TMPDIR", unset = "")
    if (!nzchar(parent) || !dir.exists(parent)) parent <- tempdir()
  }
  if (!is.character(parent) || length(parent) != 1L || is.na(parent) || !nzchar(parent)) {
    stop("scratch_dir must name a directory")
  }
  parent <- path.expand(parent)
  if (!dir.exists(parent) && !dir.create(parent, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create scratch_dir: ", parent)
  }
  work <- tempfile("gact-gwas-", tmpdir = normalizePath(parent, winslash = "/", mustWork = TRUE))
  if (!dir.create(work, mode = "0700")) stop("Cannot create a GWAS work directory in ", parent)
  work
}

.gact_cached_gwas_index <- function(files, stamps, work_dir, shared = FALSE) {
  key <- as.character(openssl::md5(paste(c(.Platform$endian, stamps), collapse = "/")))
  target <- file.path(dirname(files[1L]), paste0("gwas-index-v1-", key))
  if (!dir.exists(target) && (shared || file.access(dirname(target), 2L) != 0L))
    target <- file.path(work_dir, basename(target))
  if (!dir.exists(target)) {
    stage <- tempfile(".gwas-index-", tmpdir = dirname(target))
    if (!dir.create(stage)) stop("Cannot stage GWAS marker index.")
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    path <- file.path(stage, "index.bin")
    .Call(C_gact_gwas_index, files[1L], files[2L], path)
    if (!identical(stamps, .gact_gwas_stamp(files))) stop("Marker catalog changed while indexing")
    saveRDS(.gact_gwas_stamp(path), file.path(stage, "stamp.rds"))
    if (!suppressWarnings(file.rename(stage, target)) && !dir.exists(target))
      stop("Cannot publish GWAS marker index.")
  }
  index <- file.path(target, "index.bin")
  if (!identical(.gact_gwas_stamp(index), readRDS(file.path(target, "stamp.rds"))))
    stop("Cached GWAS marker index changed: ", target)
  index
}

.gact_cpp_gwas_batch <- function(ga, descriptor, jobs, report, recipe_dir, work_dir, workers,
                                 descriptor_stamp, data_dir, verified_files, storage,
                                 out_dir, warn_coverage_below) {
  files <- file.path(ga$dirs[["marker"]], c("markers.txt.gz", "cpra.txt.gz"))
  fingerprint <- .gact_gwas_stamp(files)
  index <- .gact_cached_gwas_index(files, fingerprint, work_dir)
  .Call(C_gact_gwas_check_ids, index, as.character(ga$rsids))
  dir.create(recipe_dir, showWarnings = FALSE)
  if (!dir.exists(recipe_dir)) stop("Cannot create database recipe directory")
  active <- which(lengths(jobs) > 0L)
  for (i in active) {
    recipe <- jobs[[i]]$recipe
    path <- file.path(recipe_dir, paste0(recipe$accession, "-", recipe$input_md5, ".json"))
    if (!file.exists(path)) {
      temp <- tempfile(tmpdir = recipe_dir)
      tryCatch({
        jsonlite::write_json(recipe, temp, auto_unbox = TRUE, pretty = TRUE)
        if (!file.rename(temp, path)) stop("Cannot save verified recipe: ", path)
      }, finally = unlink(temp))
    }
    stored <- jsonlite::read_json(path)
    if (!is.null(recipe$acn)) stored <- .gact_study_design(stored)
    fields <- c("accession", "input_md5", "mapping", "quality_filters", .gact_design_fields,
                .gact_gwas_metadata_fields)
    if (!identical(stored[fields], recipe[fields]) ||
        (!is.null(stored$build_check) && !identical(stored$build_check, recipe$build_check)) ||
        !identical(stored$inspection$headers, recipe$inspection$headers)) {
      stop("Existing recipe disagrees with reviewed recipe: ", path)
    }
    report$recipe[i] <- path
    jobs[[i]]$recipe_path <- path
  }

  stage_one <- function(i) {
    job <- jobs[[i]]
    tryCatch({
      base <- file.path(work_dir, sprintf("study_%05d", i))
      job$file <- .gact_gwas_manifest_file(job$row, data_dir, verified_files)
      job$input_stamp <- verified_files[[job$file]]$stamp
      job$recipe$file_name <- job$file
      full <- if (identical(storage, "z")) NA_character_ else paste0(base, ".txt.gz")
      z <- if (!is.null(storage)) paste0(base, ".z.bin")
      qc <- paste0(base, ".qc.json")
      recipe <- jsonlite::read_json(job$recipe_path)
      if (!identical(.gact_gwas_stamp(job$file), job$input_stamp)) stop("Verified input changed before staging")
      .Call(C_gact_gwas_stage, index, job$file, c(full, z), qc,
            unlist(recipe$inspection$headers, use.names = FALSE),
            .gact_cpp_gwas_mapping(recipe), identical(recipe$strand, "forward"),
            job$lift_index, identical(recipe$p_scale, "neglog10p"))
      if (!identical(.gact_gwas_stamp(job$file), job$input_stamp)) stop("Verified input changed during staging")
      metrics <- jsonlite::read_json(qc, simplifyVector = TRUE)
      if (!is.null(storage) && metrics$n_observed_z == 0)
        return(list(error = "No finite Z values after alignment and filtering", qc = metrics, qc_file = qc))
      file <- if (is.na(full)) z else full
      checksum <- unname(tools::md5sum(file))
      stopifnot(!is.na(checksum), metrics$n_final > 0,
                metrics$n_input == metrics$n_final + metrics$n_dropped,
                metrics$n_dropped == sum(unlist(metrics$dropped_by_reason)),
                metrics$n_flipped <= metrics$n_final)
      c(job, list(staged = file, z = z, storage = storage, qc_file = qc, qc = metrics, checksum = checksum))
    }, error = function(e) list(error = conditionMessage(e)))
  }
  # Ancestry-specific recipes can share an input. Give it a single cache owner.
  keys <- .gact_gwas_path_key(report$filename[active])
  groups <- split(active, match(keys, unique(keys)))
  run_group <- function(indices) lapply(indices, stage_one)
  count <- min(workers, length(groups))
  batches <- if (.Platform$OS.type == "unix" && count > 1L) {
    parallel::mclapply(groups, run_group, mc.cores = count, mc.preschedule = FALSE)
  } else lapply(groups, run_group)
  staged <- vector("list", length(active))
  for (k in seq_along(groups)) {
    if (is.list(batches[[k]]))
      staged[match(groups[[k]], active)] <- batches[[k]]
  }
  passed <- vapply(staged, function(value) is.list(value) && !is.null(value$staged), logical(1))
  for (j in seq_along(staged)) {
    value <- staged[[j]]
    i <- active[j]
    metrics <- if (is.list(value)) value$qc
    if (!is.null(metrics)) {
      for (field in intersect(names(report), names(metrics))) report[[field]][i] <- metrics[[field]]
      report$n_provider_low_confidence[i] <- metrics$dropped_by_reason$provider_low_confidence
      report$n_provider_info[i] <- metrics$dropped_by_reason$provider_info
      fraction <- metrics$n_observed_z / metrics$n_backbone
      if (fraction < warn_coverage_below) {
        warnings <- c(report$warnings[i], sprintf("Usable Z coverage %.2f%% is below %.2f%% of the backbone",
          100 * fraction, 100 * warn_coverage_below))
        report$warnings[i] <- paste(warnings[!is.na(warnings) & nzchar(warnings)], collapse = " | ")
      }
    }
    if (!passed[j]) {
      report$issues[i] <- if (is.list(value) && length(value$error)) value$error else
        "C++ worker exited before producing a validated result"
      if (!is.null(metrics)) {
        path <- file.path(out_dir, sprintf("study_%05d.qc.json", i))
        if (file.copy(value$qc_file, path)) report$qc_file[i] <- path
      }
    }
  }
  if (!any(passed)) return(list(GAlist = ga, report = report))
  if (!identical(fingerprint, .gact_gwas_stamp(files))) stop("Marker catalog changed during staging")
  result <- tryCatch(.gact_publish_cpp_gwas(ga, descriptor, staged[passed], descriptor_stamp),
                     error = function(e) e)
  if (inherits(result, "error")) {
    report$issues[active[passed]] <- conditionMessage(result)
    return(list(GAlist = ga, report = report))
  }
  for (j in seq_along(result$ids)) {
    i <- active[passed][j]
    item <- staged[passed][[j]]
    report$status[i] <- "imported"
    report$study_id[i] <- result$ids[j]
    report$qc_file[i] <- file.path(ga$dirs[["gstat"]], paste0(result$ids[j], ".qc.json"))
    if (keys[passed][j] %in% keys[!passed]) {
      report$cleanup[i] <- "retained"
      next
    }
    cleanup <- .gact_gwas_cleanup_download(item$recipe, item$input_stamp)
    if (!is.null(cleanup)) {
      report$cleanup[i] <- cleanup$status
      if (length(cleanup$warning)) {
        warnings <- c(report$warnings[i], cleanup$warning)
        report$warnings[i] <- paste(warnings[!is.na(warnings) & nzchar(warnings)], collapse = " | ")
      }
    }
  }
  list(GAlist = result$GAlist, report = report)
}

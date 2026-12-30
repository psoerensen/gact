#' Inventory a gact database and its prepared recipes
#'
#' Reports installed study files and matrix columns, prepared recipes, marker
#' and reference resources, annotation counts, and registered release sources.
#' Reads metadata and annotation objects without changing the database.
#'
#' @param GAlist A database descriptor or path to its saved RDS.
#' @param recipe_dir Optional directory containing recipes.tsv and recipe JSONs.
#' @param counts Count rows in PLINK BIM and FAM files and read annotation
#'   objects to count features and memberships. Set FALSE for a file inventory.
#' @return Named data frames `studies`, `recipes`, `references`,
#'   `annotations` and `sources`. Missing counts are NA. Study sample sizes
#'   are the numbers recorded in the source metadata. Linked releases also
#'   report physical columns, missing counts, banks and resource paths.
#'   Registered annotations appear under registered. Membership counts
#'   count distinct IDs per set, or rows for stored association tables.
#'   With a scientific study supplement, filter studies by trait, category,
#'   ancestry or cohort. Fields, groups and relationships are keyed by
#'   study_id. Bounds and estimated overlap are conditional scenarios.
#' @seealso [validateDB()], [scanGWAS()], [getFeatureSets()]
#' @export
inventoryDB <- function(GAlist, recipe_dir = NULL, counts = TRUE) {
  if (is.character(GAlist) && length(GAlist) == 1L) GAlist <- readRDS(GAlist)
  if (!is.list(GAlist) || is.null(GAlist$dirs))
    stop("Supply a gact database descriptor or its RDS path.")
  if (!is.logical(counts) || length(counts) != 1L || is.na(counts))
    stop("counts must be TRUE or FALSE.")
  build <- .gact_catalog_build(GAlist) %||% NA_character_
  release <- GAlist$version %||% NA_character_
  release_sources <- .gact_version_metadata(release)$sources
  if (identical(release, "hsa.0.0.1"))
    release_sources <- .gact_version_metadata("hsa.GRCh37.0.0.1")$sources
  sources <- data.frame(
    resource = names(release_sources) %||% character(), source = unlist(release_sources, use.names = FALSE) %||% character(),
    build = rep(build, length(release_sources)), release = rep(release, length(release_sources)),
    status = rep("available", length(release_sources))
  )

  out <- list(
    studies = .gact_inventory_studies(GAlist, build, release),
    recipes = .gact_inventory_recipes(GAlist, recipe_dir),
    references = .gact_inventory_references(GAlist, build, release, counts),
    annotations = .gact_inventory_annotations(GAlist, build, release, counts),
    sources = sources
  )
  if (!is.null(GAlist$research)) {
    out$studies$column <- match(out$studies$study_id, GAlist$research$studies$study_id)
    out$banks <- data.frame(name = names(GAlist$research$banks), path = unname(GAlist$research$banks))
    out$resources <- GAlist$research$resources
    out$studies$observed <- GAlist$research$studies$observed[out$studies$column]
    out$studies$missing <- GAlist$research$studies$missing[out$studies$column]
  }
  if (length(GAlist$annotations))
    out$registered <- do.call(rbind, lapply(GAlist$annotations, as.data.frame))
  out$annotation_versions <- .annotation_versions(GAlist)
  out$versions <- .gact_versions(GAlist, out$annotation_versions)
  if(length(GAlist$metadata$integrity)) out$selected_files <- GAlist$metadata$integrity
  if (!is.null(GAlist$gtex$release)) {
    out$gtex <- GAlist$gtex
    x <- out$gtex$summary
    out$annotations <- rbind(out$annotations,data.frame(resource=paste("GTEx",x$resource),
      build=build,release=out$gtex$release,file=out$gtex$directory,
      status="installed",features=x$tissues,memberships=NA_real_))
    for (k in c("GTEx10_eQTL","GTEx10_sQTL"))
      out$banks <- rbind(out$banks,data.frame(name=k,path=GAlist$memberships[[k]]$directory))
  }
  out <- .study_inventory(GAlist,out)
  for (field in names(GAlist$fieldAlternatives)) {
    a <- GAlist$fieldAlternatives[[field]][[.selected(GAlist,paste0("field/",field))]]
    if(is.null(a)||isTRUE(a$baseline)) next
    old <- out$fields
    if(length(old)) old <- old[old$field!=field,,drop=FALSE]
    out$fields <- as.data.frame(data.table::rbindlist(list(old,a$fields),fill=TRUE))
  }
  out
}

.gact_inventory_file <- function(path) {
  !is.na(path) & nzchar(path) & file.exists(path) & !dir.exists(path)
}

.gact_inventory_dir <- function(GAlist, component) {
  dirs <- GAlist$dirs
  if (component %in% names(dirs) && length(dirs[[component]]) == 1L)
    return(dirs[[component]])
  NA_character_
}

.gact_inventory_field <- function(table, fields, numeric = FALSE) {
  value <- rep(NA_character_, nrow(table))
  for (field in intersect(fields, names(table))) {
    missing <- is.na(value) | !nzchar(value)
    value[missing] <- as.character(table[[field]][missing])
  }
  if (numeric) suppressWarnings(as.numeric(sub(",", ".", value, fixed = TRUE))) else value
}

.gact_inventory_studies <- function(GAlist, build, release) {
  gstat <- .gact_inventory_dir(GAlist, "gstat")
  inventory <- if (!is.na(gstat)) file.path(gstat, "GWAS_information.csv") else NA_character_
  matrix_index <- if (!is.na(gstat)) file.path(gstat, "matrix", "studies.tsv") else NA_character_
  matrix_binary <- if (!is.na(gstat)) file.path(gstat, "matrix", "z.f64.bin") else NA_character_
  studies <- as.data.frame(GAlist[["study"]] %||% GAlist[["studies"]] %||% list())
  if (!nrow(studies) && .gact_inventory_file(inventory))
    studies <- utils::read.csv2(inventory, colClasses = "character")
  study_id <- .gact_inventory_field(studies, "id")
  if (anyNA(study_id) || any(!nzchar(study_id)) || anyDuplicated(study_id))
    stop("Study inventory must contain unique study IDs.")
  if (.gact_inventory_file(inventory)) .gact_assert_study_snapshot(inventory, study_id)
  matrix_ids <- character()
  if (all(.gact_inventory_file(c(matrix_index, matrix_binary)))) {
    entries <- data.table::fread(matrix_index, colClasses = "character", data.table = FALSE)
    if (!is.null(entries$study_id) && !anyDuplicated(entries$study_id) &&
        all(entries$study_id %in% study_id) &&
        isTRUE(file.size(matrix_binary) == 8 * length(GAlist$rsids) * nrow(entries)))
      matrix_ids <- entries$study_id
  }
  files <- as.character(GAlist$studyfiles[study_id])
  if (length(files) != length(study_id)) files <- rep(NA_character_, length(study_id))
  recorded <- basename(.gact_inventory_field(studies, "file"))
  use_recorded <- is.na(files) & !is.na(recorded) & nzchar(recorded) & !is.na(gstat)
  if (any(use_recorded)) {
    paths <- file.path(gstat, recorded[use_recorded])
    files[use_recorded] <- ifelse(.gact_inventory_file(paths), paths, paste0(paths, ".gz"))
  }
  full <- .gact_inventory_file(files)
  in_matrix <- study_id %in% matrix_ids
  data.frame(study_id, accession = .gact_inventory_field(studies, "accession"),
    trait = .gact_inventory_field(studies, "trait"), ancestry = .gact_inventory_field(studies, "ancestry"),
    type = .gact_inventory_field(studies, "type"), sex = .gact_inventory_field(studies, "gender"),
    sample_size = .gact_inventory_field(studies, c("study_n_total", "n"), numeric = TRUE),
    cases = .gact_inventory_field(studies, c("study_n_case", "ncase"), numeric = TRUE),
    controls = .gact_inventory_field(studies, c("study_n_control", "ncontrol"), numeric = TRUE),
    effective_n = .gact_inventory_field(studies, "neff", numeric = TRUE),
    build = rep(build, length(study_id)), release = rep(release, length(study_id)),
    reference = .gact_inventory_field(studies, "reference"),
    storage = ifelse(full, "full", ifelse(in_matrix, "z", NA_character_)),
    matrix = in_matrix, status = ifelse(full | in_matrix, "installed", "missing"))
}

.gact_inventory_recipes <- function(GAlist, recipe_dir) {
  if (is.null(recipe_dir)) {
    recipe_dir <- .gact_inventory_dir(GAlist, "recipes")
    if (is.na(recipe_dir) && !is.na(.gact_inventory_dir(GAlist, "gstat")))
      recipe_dir <- .gact_recipe_dir(GAlist)
  }
  if (!is.character(recipe_dir) || length(recipe_dir) != 1L)
    stop("recipe_dir must be one directory path.")
  path <- if (!is.na(recipe_dir)) file.path(recipe_dir, "recipes.tsv") else NA_character_
  rows <- if (.gact_inventory_file(path))
    data.table::fread(path, sep = "\t", colClasses = "character", data.table = FALSE) else data.frame()
  fields <- c("accession", "ancestry", "input_md5", "recipe_file")
  if (nrow(rows) && !all(fields %in% names(rows))) stop("recipes.tsv is missing recipe identity columns.")
  name <- .gact_inventory_field(rows, "recipe_file")
  filename <- .gact_recipe_filename(name)
  present <- rep(FALSE, length(name))
  present[filename] <- .gact_inventory_file(file.path(recipe_dir, name[filename]))
  accession <- .gact_inventory_field(rows, "accession")
  checksum <- .gact_inventory_field(rows, "input_md5")
  status <- rep("missing", length(name))
  status[present] <- vapply(which(present), function(i) {
    tryCatch({
      .gact_indexed_recipe(recipe_dir, rows[i, , drop = FALSE])
      "prepared"
    }, error = function(e) "needs review")
  }, character(1))
  data.frame(accession,
    trait = .gact_inventory_field(rows, "trait"), ancestry = .gact_inventory_field(rows, "ancestry"),
    type = .gact_inventory_field(rows, "type"), sex = .gact_inventory_field(rows, "gender"),
    sample_size = .gact_inventory_field(rows, "study_n_total", numeric = TRUE),
    cases = .gact_inventory_field(rows, "study_n_case", numeric = TRUE),
    controls = .gact_inventory_field(rows, "study_n_control", numeric = TRUE),
    source_build = .gact_inventory_field(rows, "build"), reference = .gact_inventory_field(rows, "reference"),
    provider = .gact_inventory_field(rows, "source"), recipe_file = ifelse(filename, name, NA_character_),
    input_md5 = checksum, status)
}

.gact_inventory_lines <- function(path) {
  connection <- file(path, "rt")
  on.exit(close(connection))
  total <- 0
  repeat {
    batch <- readLines(connection, n = 65536L, warn = FALSE)
    total <- total + length(batch)
    if (length(batch) < 65536L) return(total)
  }
}

.gact_inventory_references <- function(GAlist, build, release, counts) {
  marker <- .gact_inventory_dir(GAlist, "marker")
  backbone <- if (!is.na(marker)) file.path(marker, "markers.txt.gz") else NA_character_
  installed <- .gact_inventory_file(backbone)
  row <- function(resource, ancestry, status, markers = NA_real_, samples = NA_real_, file = NA_character_) {
    data.frame(resource, ancestry, build, release, status, markers, samples, file = basename(file))
  }
  rows <- list(row("Marker backbone", NA_character_, if (installed) "installed" else "missing",
                   if (installed && length(GAlist$rsids)) length(GAlist$rsids) else NA_real_, file = backbone))
  if (!is.na(marker) && dir.exists(marker)) {
    panels <- list.files(marker, pattern = "^g1000_[[:alpha:]]+\\.(bed|bim|fam)$")
    for (stem in unique(tools::file_path_sans_ext(panels))) {
      paths <- file.path(marker, paste0(stem, c(".bed", ".bim", ".fam")))
      complete <- all(.gact_inventory_file(paths))
      rows[[length(rows) + 1L]] <- row("1000 Genomes PLINK panel", toupper(sub("^g1000_", "", stem)),
        if (complete) "installed" else "missing",
        if (complete && counts) .gact_inventory_lines(paths[2L]) else NA_real_,
        if (complete && counts) .gact_inventory_lines(paths[3L]) else NA_real_, paths[1L])
    }
    scores <- list.files(marker, pattern = "^markers_1000G_.*_filtered\\.txt\\.gz$", full.names = TRUE)
    for (path in scores)
      rows[[length(rows) + 1L]] <- row("Stored LD scores", toupper(sub("^markers_1000G_(.*)_filtered.*$", "\\1",
        basename(path))), "installed", file = path)
  }
  registered <- list("Sparse LD descriptor" = GAlist$ldPanels,
                     "LD scores" = GAlist$ldscorePanels, "LD regions" = GAlist$ldRegions[[build]])
  for (kind in names(registered)) for (ancestry in names(registered[[kind]])) {
    entry <- registered[[kind]][[ancestry]]
    if (!is.list(entry)) next
    path <- entry$descriptor %||% entry$file %||% NA_character_
    if (length(path) != 1L) next
    rows[[length(rows) + 1L]] <- row(kind, ancestry,
      if (.gact_inventory_file(path)) "prepared" else "missing", file = path)
  }
  for (x in GAlist$packedLD) {
    rows[[length(rows) + 1L]] <- row(paste("Packed LD chr", x$meta$chromosome),
      x$meta$panel, if (all(file.exists(x$stamp$paths))) "registered" else "missing",
      x$meta$retained, file = x$directory)
  }
  do.call(rbind, rows)
}

.gact_inventory_annotations <- function(GAlist, build, release, counts) {
  files <- c(
    "Genes with coordinates" = "genesplus_annotation.rds",
    "Gene-marker sets" = "ensg2rsids.rds",
    "Regulatory elements" = "regulatory_annotation.rds",
    "Regulatory marker sets" = "ensr2rsids.rds",
    "Regulatory category sets" = "reg2rsids.rds",
    "Gene Ontology" = "go.rds", "Reactome pathways" = "reactome2ensg.rds",
    "STRING interactions" = "string2ensg.rds", "STITCH interactions" = "stitch2ensg.rds",
    "Drug-target mappings" = "drug2ensg.rds", "Drug interaction networks" = "drug2string2ensg.rds",
    "DISEASES gene mappings" = "disease2ensg_human_disease_integrated_full.rds",
    "Variant consequences" = "rs2vep.rds"
  )
  directory <- .gact_inventory_dir(GAlist, "gsets")
  paths <- if (is.na(directory)) rep(NA_character_, length(files)) else .set_file(GAlist, files)
  present <- .gact_inventory_file(paths)
  features <- memberships <- rep(NA_real_, length(files))
  if (counts) for (i in which(present)) {
    object <- tryCatch(readRDS(paths[i]), error = function(e)
      stop("Cannot read annotation resource ", files[i], ": ", conditionMessage(e), call. = FALSE))
    size <- .gact_inventory_annotation_size(object)
    features[i] <- size[["features"]]
    memberships[i] <- size[["memberships"]]
  }
  entries <- data.frame(resource = names(files), build, release, file = unname(files),
    status = ifelse(present, "installed", "missing"), features, memberships,
    stringsAsFactors = FALSE)
  gtex <- .gact_inventory_dir(GAlist, "gtex")
  if (!is.na(gtex) && dir.exists(gtex)) {
    assays <- list.files(gtex, pattern = "signif_variant_gene_pairs.*[.]gz$", recursive = TRUE)
    if (length(assays))
      entries <- rbind(entries, data.frame(resource = "GTEx tissue eQTL",
        build = NA_character_, release, file = "GTEx significant variant-gene pairs",
        status = "installed", features = length(assays), memberships = NA_real_))
  }
  entries
}

.gact_inventory_annotation_size <- function(object) {
  if (is.data.frame(object) || is.matrix(object))
    return(c(features = nrow(object), memberships = NA_real_))
  if (!is.list(object)) return(c(features = NA_real_, memberships = NA_real_))
  count <- function(members) {
    if (is.data.frame(members)) return(as.double(nrow(members)))
    ids <- unlist(members, use.names = FALSE)
    as.double(length(unique(ids[!is.na(ids) & nzchar(ids)])))
  }
  c(features = length(object), memberships = sum(vapply(object, count, numeric(1))))
}

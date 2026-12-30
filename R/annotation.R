#' Ingest a versioned annotation on an existing gact axis
#'
#' Use TSV columns id, feature and value. For categorical data use id and
#' value. Only listed IDs are covered. Unlisted pairs within these IDs
#' require explicit zero coverage. Molecular TSV follows prepareMolecularDB
#' with marker containing the declared identifier. No strand inference.
#' See the installed examples for selective access and registration.
#' @param GAlist Trusted database descriptor.
#' @param file Local TSV source.
#' @param name Unique safe resource name.
#' @param entity variant, gene, regulatory, transcript, protein, pathway,
#'   ontology, drug or a custom axis.
#' @param identifier rsid, cpra, interval, ensembl or a source identifier system.
#'   For interval supply binary variant data with unique id and numeric chr,
#'   start and end (closed one-based). Each interval is a distinct column.
#' @param type quantitative, binary, categorical, network or molecular.
#'   Network features are directed targets on the same axis. Explicitly
#'   declare zero coverage for a sparse graph with known absent edges.
#' @param assembly Source assembly matching the database.
#' @param version Source and policy version. Change for revised inputs.
#' @param directory Parent of versioned resources for ingestion, or a specific
#'   prepared version directory for registration.
#' @param axis Optional ordered IDs for a custom non-variant axis.
#' @param entities Molecular entity metadata as for prepareMolecularDB.
#' @param coverage Require complete pairs or explicitly interpret omitted
#'   pairs as zero within covered IDs. Molecular states override this policy.
#' @param memory_mb Admission budget for each sparse writer. Also limits input
#'   rows at 256 estimated bytes per record. Axis metadata, long strings,
#'   mappings and verification are additional.
#' @return Updated GAlist. See annotations for the persistent directory and
#'   ingestion report. Reopen version directories with registerAnnotationDB.
#'   annotationLinks returns the positional mapping policy and one-based edges.
#'   Missing set positions indicate no registered mapping. Never infer causality.
#' @export
ingestAnnotation <- function(GAlist, file, name, entity, identifier, type,
                             assembly = GAlist$assembly, version = "1",
                             directory = .annotation_root(GAlist),
                             axis = NULL, entities = NULL,
                             coverage = c("complete", "zero"), memory_mb = 1024) {
  if(isTRUE(GAlist$metadata$pinned)) stop("Pinned analysis is read-only.")
  type <- match.arg(type, c("quantitative","binary","categorical","network","molecular"))
  coverage <- match.arg(coverage)
  variant <- identical(entity, "variant")
  signed <- type == "molecular"
  categorical <- type == "categorical"
  interval <- variant && identical(identifier, "interval")
  for (s in list(name, version, entity, identifier))
    stopifnot(is.character(s), length(s) == 1L, grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", s))
  .annotation_name(GAlist, name, type)
  if (!identical(assembly, .gact_catalog_build(GAlist)) || is.null(assembly))
    stop("Incompatible assembly.")
  if (signed && !variant) stop("Molecular records require a variant axis.")
  if (type == "network" && variant) stop("Use a biological entity axis for a network.")
  if (variant && (!is.null(axis) || !identifier %in% c("cpra","rsid","interval")))
    stop("Use rsid, cpra or interval on the registered variant axis.")
  if (interval && type != "binary") stop("Intervals are binary positional memberships.")
  if (!variant && is.null(axis)) {
    system <- switch(entity, pathway = "reactome", ontology = "go", drug = "drug", "ensembl")
    if (identifier != system) stop("Use ", system, " or supply an explicit axis.")
  }
  if (is.null(GAlist$dbdir) && missing(directory)) stop("Supply a persistent directory.")
  parent <- file.path(directory, name)
  if (!dir.exists(parent)) stopifnot(dir.create(parent, recursive = TRUE))
  dest <- file.path(normalizePath(parent, winslash = "/"), version)
  source <- .packed_ld_hash(file)
  policy <- .membership_hash(list(source, name, version, assembly, entity, identifier,
                                  type, coverage, axis, entities))
  if (dir.exists(dest)) {
    if (!identical(.annotation_info(dest)$policy, policy))
      stop("Changed input or policy. Choose a new version.")
    return(registerAnnotationDB(GAlist, dest))
  }
  tmp <- tempfile(".prepare-", tmpdir = parent)
  stopifnot(dir.create(tmp))
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  out <- file.path(tmp, "bank")
  limit <- min(.Machine$integer.max - 1, floor(.gact_positive(memory_mb, "memory_mb") * 4096))
  x <- data.table::fread(file = file, sep = "\t", header = TRUE, nrows = limit + 1,
                         colClasses = "character",
                         data.table = FALSE, check.names = FALSE, na.strings = "NA")
  if (nrow(x) > limit) stop("Input exceeds the row budget. Partition by feature or increase memory_mb.")
  stopifnot(nrow(x) > 0L, .gact_ids(names(x)))
  required <- if (signed) c("marker","id","state","ea","nea","beta","se") else
    c("id","value",if (type != "categorical") "feature")
  optional <- if (signed) c("n","af","z")
  if (interval) required <- c("id","chr","start","end")
  if (!all(required %in% names(x)) || length(setdiff(names(x), c(required, optional))))
    stop("Unexpected annotation schema.")
  ids <- x[[if (signed) "marker" else "id"]]
  stopifnot(is.character(ids), !anyNA(ids), all(nzchar(ids)))
  links <- character()
  if (variant) {
    axis <- GAlist$rsids
    if (!.gact_ids(axis)) stop("Ambiguous variant backbone.")
    rows <- if (identifier == "rsid") data.table::chmatch(ids, axis) else integer()
    if (signed || identifier == "cpra" || interval) {
      files <- file.path(GAlist$dirs[["marker"]], c("markers.txt.gz","cpra.txt.gz"))
      index <- .gact_cached_gwas_index(files, .gact_gwas_stamp(files), tempdir(), TRUE)
      .Call(C_gact_gwas_check_ids, index, axis)
      if (interval) {
        ranges <- as.matrix(x[c("chr","start","end")])
        stopifnot(.gact_ids(ids), all(grepl("^[0-9]+$", ranges)))
        storage.mode(ranges) <- "integer"
        spans <- .Call(C_gact_annotation_intervals, index, ranges,
                       .gact_positive(memory_mb, "memory_mb") * 2^20 / 64)
        rows <- unlist(spans, use.names = FALSE)
        if (!length(rows)) stop("No marker overlaps.")
        data.table::fwrite(cbind(x, count = lengths(spans)), file.path(tmp,"intervals.tsv"), sep = "\t")
      } else {
        hit <- .Call(C_gact_annotation_lookup, index,
                     if (identifier == "cpra") ids else character(), rows)
        rows <- hit[,1L]
      }
    }
  } else {
    if (is.null(axis)) {
      key <- switch(entity, gene = "ensg2enst", regulatory = "ensr2rsids",
                    protein = "ensp2ensg", transcript = "ensg2enst",
                    pathway = "reactome2ensg", ontology = "go", drug = "drug2ensg",
                    stop("Supply ordered source IDs for this entity."))
      links <- .set_file(GAlist, paste0(key, ".rds"))
      map <- readRDS(links)
      axis <- if (entity == "transcript") unique(unlist(map, use.names = FALSE)) else names(map)
      if (entity != "regulatory") links <- c(links, .set_file(GAlist, "ensg2rsids.rds"))
    }
    if (!.gact_ids(axis)) stop("Ambiguous entity axis.")
    rows <- data.table::chmatch(ids, axis)
  }
  if (anyNA(rows)) stop("Unmatched IDs (exact versions required): ", sum(is.na(rows)))
  covered <- sort(unique(rows))
  if (interval) covered <- seq_along(axis)
  relation <- NULL
  if (length(links)) {
    relation <- .annotation_relations(GAlist, entity, axis, covered, map, links, tmp)
  }
  provenance <- paste(name, version, policy)
  numeric_field <- function(v) {
    y <- suppressWarnings(as.numeric(v))
    if (any(!is.na(v) & !is.finite(y))) stop("Invalid numeric value.")
    y
  }
  if (signed) {
    alleles <- c("A","C","G","T")
    markers <- unique(data.frame(marker = axis[rows], ea = alleles[hit[,2]], nea = alleles[hit[,3]]))
    x$marker <- axis[rows]
    for (k in intersect(c("beta","se","z","af","n"), names(x))) x[[k]] <- numeric_field(x[[k]])
    ga <- prepareMolecularDB(GAlist, name, out, markers, entities, x, provenance, memory_mb)
    features <- entities$id
    seal <- ga$molecular[[name]]$identity
    data.table::fwrite(entities, file.path(tmp,"entities.tsv"), sep = "\t")
    data.table::fwrite(markers[order(unique(rows)), ], file.path(tmp,"markers.tsv"), sep = "\t")
    if ("gsets" %in% names(GAlist$dirs)) {
      maps <- .set_file(GAlist, c("ensg2enst.rds","ensg2rsids.rds"))
      if (all(file.exists(maps))) {
        links <- maps
        relation <- .annotation_relations(GAlist, "molecular", entities$phenotype,
          seq_len(nrow(entities)), readRDS(links[1L]), links, tmp)
      }
    }
  } else if (interval) {
    features <- ids
    design <- Matrix::sparseMatrix(i = rows, j = rep.int(seq_along(ids), lengths(spans)),
      dims = c(length(axis), length(ids)), dimnames = list(axis, ids))
    ga <- prepareMembershipDB(GAlist, name, out, covered = covered, provenance = provenance,
                              design = design, memory_mb = memory_mb)
    seal <- ga$memberships[[name]]$seal
  } else {
    feature <- if (categorical) x$value else x$feature
    stopifnot(is.character(feature), !anyNA(feature), all(nzchar(feature)), !is.null(x$value))
    features <- unique(feature)
    if (type == "network") {
      target <- data.table::chmatch(features, axis)
      if (anyNA(target)) stop("Unmatched network target.")
      data.table::fwrite(data.frame(feature = seq_along(target), position = target),
                         file.path(tmp,"targets.tsv"), sep = "\t")
    }
    if (anyDuplicated(data.frame(rows, feature)) || (categorical && anyDuplicated(rows)))
      stop("Duplicate annotation cell.")
    if (!categorical && coverage == "complete" &&
        nrow(x) != as.double(length(covered)) * length(features))
      stop("Missing coverage. Declare zero only for known structural zeros.")
    value <- if (categorical) rep(1, nrow(x)) else numeric_field(x$value)
    if (anyNA(value) || (type == "binary" && !all(value %in% 0:1))) stop("Invalid annotation value.")
    design <- Matrix::sparseMatrix(i = match(rows, covered), j = match(feature, features),
      x = value, dimnames = list(axis[covered], features), dims = c(length(covered), length(features)))
    ga <- prepareMembershipDB(GAlist, name, out, axis, covered, provenance,
      storage = if (type %in% c("quantitative","network")) "csc" else "unit", design = design,
      axis = if (variant) "marker" else "entity", memory_mb = memory_mb)
    seal <- ga$memberships[[name]]$seal
  }
  if (!interval) data.table::fwrite(data.frame(source_id = ids, position = rows),
                     file.path(tmp,"alignment.tsv"), sep = "\t")
  data.table::fwrite(data.frame(feature = features, position = seq_along(features)),
                     file.path(tmp,"features.tsv"), sep = "\t")
  if (!variant) data.table::fwrite(data.frame(id = axis, position = seq_along(axis)),
                                   file.path(tmp,"axis.tsv"), sep = "\t")
  stopifnot(identical(source, .packed_ld_hash(file)))
  report <- list(name = name, version = version, entity = entity, identifier = identifier,
    assembly = assembly, type = type, source = normalizePath(file, winslash = "/"),
    sha256 = source, policy = policy, seal = seal, coverage = if (signed) "state" else if (categorical) "one-hot" else coverage,
    records = nrow(x), covered = length(covered),
    unmatched = if (interval) sum(!lengths(spans)) else 0L, features = length(features))
  # Describe existing native slots without introducing another numeric format.
  slots <- if (signed) ga$molecular[[name]]$slots else list(bank = ga$memberships[[name]])
  layout <- lapply(slots, function(slot) {
    a <- membershipInfo(slot)
    list(format = a$version, storage = a$storage, orientation = a$orientation,
         hashes = as.list(a$hashes), identity = a$identity, axis_sha = a$backbone_sha)
  })
  data.table::fwrite(data.frame(position = covered), file.path(tmp,"covered.tsv"), sep = "\t")
  tables <- list.files(tmp, pattern = "[.]tsv$", full.names = TRUE)
  digests <- stats::setNames(vapply(tables, .packed_ld_hash, "", USE.NAMES = FALSE), basename(tables))
  jsonlite::write_json(list(report = report, links = as.list(links), tables = as.list(digests),
    mappings = as.list(vapply(links, .packed_ld_hash, "", USE.NAMES = FALSE)),
    relation = relation, projection = "none", layout = layout, index_base = 1L,
    states = if (signed) ga$molecular[[name]]$meta$states), file.path(tmp,"annotation.json"),
    auto_unbox = TRUE, pretty = TRUE)
  stopifnot(!file.exists(dest), file.rename(tmp, dest))
  registerAnnotationDB(GAlist, dest)
}

.annotation_info <- function(directory) {
  jsonlite::read_json(file.path(directory, "annotation.json"))$report
}

.annotation_name <- function(GAlist, k, type) {
  if (k %in% c(names(GAlist$memberships), names(GAlist$molecular)) &&
      !k %in% names(GAlist$annotations)) stop("Resource name already registered.")
  if (k %in% names(GAlist$annotations) && GAlist$annotations[[k]]$type != type)
    stop("Use a different name for a different annotation type.")
}

#' @rdname ingestAnnotation
#' @export
registerAnnotationDB <- function(GAlist, directory) {
  meta <- jsonlite::read_json(file.path(directory, "annotation.json"))
  a <- meta$report
  k <- a$name
  .annotation_name(GAlist, k, a$type)
  stopifnot(identical(a$assembly, GAlist$assembly))
  for (f in names(meta$tables))
    stopifnot(identical(.packed_ld_hash(file.path(directory, f)), meta$tables[[f]]))
  if (!is.null(meta$relation$identity)) {
    bank <- GAlist$memberships[[meta$relation$bank]]
    stopifnot(identical(membershipInfo(bank)$identity, meta$relation$identity))
  }
  for (i in seq_along(meta$links)) {
    path <- meta$links[[i]]
    if (!identical(.packed_ld_hash(path),meta$mappings[[i]]) ||
        !identical(.packed_ld_hash(.set_file(GAlist,basename(path))),meta$mappings[[i]]))
      stop("Incompatible annotation mapping for ",k,": ",basename(path))
  }
  bank <- file.path(directory, "bank")
  if (a$type == "molecular") {
    GAlist <- registerMolecularDB(GAlist, bank)
    stopifnot(identical(GAlist$molecular[[k]]$identity, a$seal))
  } else {
    GAlist <- registerMembershipDB(GAlist, bank)
    stopifnot(identical(GAlist$memberships[[k]]$seal, a$seal))
  }
  a$directory <- normalizePath(directory, winslash = "/")
  GAlist$annotations[[k]] <- a
  GAlist
}

# Store each entity-to-set edge once. Multiple transcripts, genes or
# proteins may point to the same set. Never expand values onto markers.
.annotation_relations <- function(ga, entity, axis, covered, map, links, tmp) {
  ids <- axis[covered]
  if (entity %in% c("transcript","molecular")) {
    tx <- unlist(map, use.names = FALSE)
    genes <- rep.int(names(map), lengths(map))
    edges <- split(genes, tx)[ids]
    if (entity == "molecular") {
      direct <- ids %in% names(map)
      edges[direct] <- as.list(ids[direct])
    }
  } else if (entity %in% c("protein","pathway","ontology","drug")) {
    edges <- map[ids]
  } else edges <- as.list(ids)
  edges <- lapply(edges, function(x) if (length(x)) x else NA_character_)
  target <- unlist(edges, use.names = FALSE)
  key <- if (entity == "regulatory") "Regulatory Regions" else "Genesplus"
  bank <- ga$memberships[[key]]
  if (is.null(bank)) {
    levels <- names(if (entity == "regulatory") map else readRDS(links[2L]))
    info <- list(source = basename(utils::tail(links, 1)))
  } else {
    a <- membershipInfo(bank)
    levels <- a$features
    info <- list(bank = key, identity = a$identity)
  }
  stopifnot(.gact_ids(levels))
  z <- data.frame(position = rep.int(covered, lengths(edges)), target = target,
                  set_position = data.table::chmatch(target, levels))
  data.table::fwrite(z, file.path(tmp, "relations.tsv"), sep = "\t", na = "NA")
  c(info, list(edges = nrow(z), unmatched = sum(is.na(z$set_position))))
}

#' @rdname ingestAnnotation
#' @export
annotationLinks <- function(GAlist, name) {
  directory <- GAlist$annotations[[name]]$directory
  meta <- jsonlite::read_json(file.path(directory, "annotation.json"))
  if (is.null(meta$relation)) stop("No positional links for this annotation.")
  path <- file.path(directory, "relations.tsv")
  stopifnot(identical(.packed_ld_hash(path), meta$tables[["relations.tsv"]]))
  list(mapping = meta$relation, edges = data.table::fread(path, data.table = FALSE))
}

# The atomically published version directories are the registry. Never
# choose between multiple revisions by date or lexical ordering.
.annotation_versions <- function(ga) {
  if (is.null(ga$dbdir)) return(NULL)
  root <- .annotation_root(ga)
  if (!dir.exists(root)) return(NULL)
  roots <- list.dirs(root, full.names = TRUE, recursive = FALSE)
  paths <- unlist(lapply(roots, list.dirs, full.names = TRUE, recursive = FALSE),
                  use.names = FALSE)
  if (!length(paths)) return(NULL)
  paths <- paths[!startsWith(basename(paths), ".") & file.exists(file.path(paths, "annotation.json"))]
  if (!length(paths)) return(NULL)
  data.frame(name = basename(dirname(paths)), version = basename(paths), directory = paths)
}

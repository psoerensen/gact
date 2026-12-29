# Immutable per-axis indexes. No study identity or Z values enter the keys.
.prepare_region_indexes <- function(ga) {
  if (!length(ga$ldRegions) || !length(ga$rsids) || is.null(ga$dirs[["marker"]]) ||
      !file.exists(file.path(ga$dirs[["marker"]], "markers.txt.gz"))) return(ga)
  stage <- tempfile("regions-")
  if (!dir.create(stage)) stop("Cannot stage region indexes")
  on.exit(unlink(stage, recursive = TRUE))
  keys <- .stage_region_indexes(ga, stage, prepare = TRUE)
  for (pop in names(keys))
    ga$ldRegions[[ga$assembly]][[pop]]$indexes <- keys[[pop]]
  ga
}

.stage_region_indexes <- function(ga, stage, prepare = FALSE) {
  if (!length(ga$ldRegions) || (!prepare && !length(ga$ldPanels)))
    return(.stage_ld_regions(ga, stage))
  dir <- ga$dirs[["marker"]]
  marker <- file.path(dir, "markers.txt.gz")
  if (length(ga$ldPanels) && any(vapply(ga$ldPanels, function(x) !length(x$markers), logical(1))))
    stop("Missing LD marker file")
  pops <- names(ga$ldRegions[[ga$assembly]])
  if (prepare) {
    for (pop in setdiff(pops, names(ga$ldPanels))) ga$ldPanels[[pop]] <- list()
  }
  beds <- .stage_ld_regions(ga, stage)
  if (!any(nzchar(beds))) return(beds)
  axis <- .membership_hash(list(1L, ga$assembly, .packed_ld_hash(marker), ga$rsids))
  root <- file.path(dir, "ld-index")
  if (!dir.exists(root) && !dir.create(root) && !dir.exists(root))
    stop("Cannot create LD index directory")
  panels <- names(ga$ldPanels)
  jobs <- keys <- list()
  for (i in which(nzchar(beds))) {
    pop <- panels[i]
    path <- ga$ldPanels[[i]]$markers
    stem <- tools::file_path_sans_ext(beds[i])
    bed_hash <- .packed_ld_hash(file.path(stage, beds[i]))
    for (kind in c(if (prepare) "backbone", if (length(path)) "panel")) {
      panel <- kind == "panel"
      key <- .membership_hash(list(axis, pop, bed_hash, kind, if (panel) .packed_ld_hash(path)))
      files <- c(if (panel) paste0("ld-", pop, ".u32le.bin"),
                 paste0(if (panel) "" else "backbone-", stem, c(".tsv", ".u32le.bin")))
      keys[[pop]][[kind]] <- key
      jobs[[key]] <- list(i = i, panel = panel, files = files, dest = file.path(root, substr(key, 1L, 32L)))
    }
  }
  if (!length(jobs)) return(beds)
  missing <- Filter(function(j) !dir.exists(j$dest), jobs)
  if (length(missing)) {
    indices <- function(panel) unname(vapply(Filter(function(j) j$panel == panel, missing),
                                             function(j) j$i, integer(1)))
    at <- indices(TRUE)
    build <- beds[at]
    attr(build, "backbone_beds") <- beds[indices(FALSE)]
    # Keep temporary paths short inside nested Windows release staging.
    work <- tempfile(".p", tmpdir = root)
    if (!dir.create(work)) stop("Cannot stage LD index")
    on.exit(unlink(work, recursive = TRUE))
    if (!all(file.copy(file.path(stage, beds[nzchar(beds)]), work))) stop("Cannot stage intervals")
    .Call(C_gact_write_z, enc2utf8(ga$rsids), enc2utf8(marker), character(), character(),
          character(), enc2utf8(work), panels[at],
          enc2utf8(vapply(ga$ldPanels[at], "[[", "", "markers")), build, ga$assembly, FALSE)
    if (length(at)) ld <- utils::read.delim(file.path(work, "ld.tsv"), quote = "")
    for (key in names(missing)) {
      j <- missing[[key]]
      tmp <- file.path(work, "next")
      if (!dir.create(tmp) || !all(file.rename(file.path(work, j$files), file.path(tmp, j$files))))
        stop("Cannot collect LD indexes")
      counts <- if (j$panel) {
        row <- match(panels[j$i], ld$ancestry)
        c(ld$ld_rows[row], ld$matched[row])
      }
      saveRDS(list(key = key, coverage = counts,
                   hashes = vapply(file.path(tmp, j$files), .packed_ld_hash, "", USE.NAMES = FALSE)),
              file.path(tmp, "receipt.rds"))
      if (!file.rename(tmp, j$dest)) {
        if (!dir.exists(j$dest)) stop("Cannot publish LD index")
        unlink(tmp, recursive = TRUE)
      }
    }
  }
  coverage <- numeric(2L * length(beds))
  for (key in names(jobs)) {
    j <- jobs[[key]]
    receipt <- readRDS(file.path(j$dest, "receipt.rds"))
    paths <- file.path(j$dest, j$files)
    if (!identical(key, receipt$key) ||
        !identical(receipt$hashes, vapply(paths, .packed_ld_hash, "", USE.NAMES = FALSE)))
      stop("Invalid LD index ", key)
    if (!prepare && j$panel) {
      if (!all(file.copy(paths, stage))) stop("Cannot stage cached LD map")
      if (length(receipt$coverage) != 2L || any(!is.finite(receipt$coverage)) ||
          any(receipt$coverage < 0 | receipt$coverage > 2^32)) stop("Invalid LD row counts")
      coverage[2L * j$i - c(1L, 0L)] <- receipt$coverage
    }
  }
  if (prepare) return(keys)
  attr(beds, "cached_coverage") <- coverage
  beds
}

# Counts refer to aligned LD rows. Never cross a chromosome or a gap.
.merge_ld_intervals <- function(d, minimum) {
  stopifnot(nrow(d) > 0L, all(d$count >= 0), all(d$start < d$stop),
            identical(d$region, seq_len(nrow(d)) - 1L))
  m <- as.double(d$count)
  block <- cumsum(c(TRUE, d$chr[-1L] != d$chr[-nrow(d)] |
                         d$start[-1L] != d$stop[-nrow(d)]))
  if (any(rowsum(m, block) < minimum))
    stop("Minimum exceeds the aligned marker count of a contiguous chromosome segment.")
  group <- seq_along(m)
  while (min(m) < minimum) {
    i <- which.min(m)
    near <- intersect(c(i - 1L, i + 1L), which(block == block[i]))
    j <- near[which.min(m[near])]
    m[j] <- m[j] + m[i]
    group[group == i] <- j
    group[group > i] <- group[group > i] - 1L
    m <- m[-i]
    block <- block[-i]
  }
  intervals <- d[!duplicated(group), c("chr", "start", "stop")]
  intervals$stop <- d$stop[!duplicated(group, fromLast = TRUE)]
  list(intervals = intervals, original_to_merged = group, aligned_counts = m)
}

.merge_registered_regions <- function(ga, minimum) {
  build <- ga$assembly
  for (pop in names(minimum)) {
    original <- ga$ldRegions[[build]][[pop]]
    key <- original$indexes$panel
    if (is.null(key)) stop("Register a matching sparse LD panel before merging ", pop, ".")
    file <- file.path(ga$dirs[["marker"]], "ld-index", substr(key, 1L, 32L),
                      paste0("ld-regions-", build, "-", pop, ".tsv"))
    merged <- .merge_ld_intervals(utils::read.delim(file), minimum[[pop]])
    merged$original <- original
    merged$min_markers <- minimum[[pop]]
    ga$ldRegions[[build]][[pop]] <- merged
  }
  .prepare_region_indexes(ga)
}

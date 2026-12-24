# Study discovery and manifests --------

#' Prepare a Pan-UK Biobank manifest for harmonised Catalog files
#'
#' Resolve reviewed Pan-UKB phenotype filename and Catalog accession pairs
#' against their provider metadata. Keep cohort counts as study metadata.
#'
#' @param selection Data frame with filename, accession, and analysis (EUR, hq,
#'   or all). Each row identifies a reviewed Catalog match.
#' @param out_dir New or empty directory for the manifest and format profiles.
#' @param phenotype_manifest Official compressed Pan-UKB manifest URL or local path.
#' @param metadata_dir Optional directory with Catalog per-file YAML and
#'   accession-named .md5 lists. Otherwise fetch them from the Catalog.
#' @return Paths to the gact manifest and verified format profiles.
#' @export
panUKBManifest <- function(selection, out_dir,
    phenotype_manifest = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz",
    metadata_dir = NULL) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("Install yaml to read Catalog metadata")
  required <- c("filename", "accession", "analysis")
  if (!is.data.frame(selection) || !nrow(selection) ||
      !all(required %in% names(selection)) || anyNA(selection[required]) ||
      anyDuplicated(selection$accession) ||
      !all(grepl("^GCST[0-9]{8}$", selection$accession)) ||
      !all(selection$analysis %in% c("EUR", "hq", "all"))) stop("Supply a unique Catalog accession and analysis per selection")
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
    stop("out_dir must be new or empty")
  }
  phenotype <- .gact_read_panukb_manifest(phenotype_manifest)
  rows <- phenotype[match(selection$filename, phenotype$filename), , drop = FALSE]
  if (anyNA(rows$filename)) stop("A selected filename is absent from the Pan-UKB manifest")
  output <- lapply(seq_len(nrow(rows)), function(i) {
    .gact_panukb_catalog_row(rows[i, ], selection$accession[i], selection$analysis[i], metadata_dir)
  })
  result <- do.call(rbind, output)
  if (anyDuplicated(result$md5)) stop("Selected Catalog accessions share an input checksum")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  manifest <- file.path(out_dir, "manifest.tsv")
  knowledge <- file.path(out_dir, "formats.json")
  format <- .gact_panukb_catalog_profile(result$source[1L])
  data.table::fwrite(result, manifest, sep = "\t", na = "NA")
  jsonlite::write_json(list(formats = list(format)), knowledge, auto_unbox = TRUE, pretty = TRUE)
  invisible(list(manifest = manifest, knowledge = knowledge))
}

.gact_read_panukb_manifest <- function(phenotype_manifest) {
  manifest_file <- phenotype_manifest
  if (grepl("^https://", manifest_file)) {
    manifest_file <- tempfile(fileext = ".bgz")
    on.exit(unlink(manifest_file), add = TRUE)
    curl::curl_download(phenotype_manifest, manifest_file, quiet = TRUE)
  }
  connection <- gzfile(manifest_file, "rt")
  phenotype <- tryCatch(read.delim(connection, colClasses = "character", quote = "",
    check.names = FALSE, na.strings = "NA"), finally = close(connection))
  if (anyDuplicated(phenotype$filename)) stop("Pan-UKB manifest contains duplicate filenames")
  phenotype
}

.gact_panukb_catalog_profile <- function(source) {
  fields <- c(chr = "chromosome", pos = "base_pair_location", ea = "effect_allele",
    nea = "other_allele", b = "beta", seb = "standard_error",
    eaf = "effect_allele_frequency", p = "p_value", marker = "rsid")
  header <- c(unname(fields), "hm_coordinate_conversion", "hm_code", "variant_id")
  list(source = source, headers = header, mapping = as.list(fields),
    effect_scale = "beta", p_scale = "p", verified = TRUE,
    evidence = "GWAS-SSF v1.0 column definitions and verified harmonised GRCh38 Catalog metadata")
}

.gact_gwas_n_columns <- function(headers) {
  headers[gsub("[^a-z0-9]", "", tolower(headers)) %in%
    c("n", "nsamplesize", "samplesize", "ntotal", "totalsamplesize")]
}

.gact_catalog_preview_profile <- function(sample, source) {
  profile <- .gact_panukb_catalog_profile(source)
  mapping <- unlist(profile$mapping)
  legacy <- any(c("hm_chrom", "hm_pos", "hm_effect_allele", "hm_other_allele") %in% names(sample))
  if (legacy) {
    mapping[c("chr", "pos", "ea", "nea", "b", "eaf", "marker")] <-
      c("hm_chrom", "hm_pos", "hm_effect_allele", "hm_other_allele", "hm_beta",
        "hm_effect_allele_frequency", "hm_rsid")
  }
  if (!all(mapping[.gwas_required_fields] %in% names(sample))) return(profile)
  mapping <- mapping[mapping %in% names(sample)]
  n_columns <- .gact_gwas_n_columns(names(sample))
  if (length(n_columns) == 1L) mapping["n"] <- n_columns
  if (length(n_columns) > 1L) profile$issues <- "Ambiguous per-variant n columns; review the sample-size mapping"
  profile$mapping <- as.list(mapping)
  profile$headers <- names(sample)
  profile$evidence <- paste("Catalog harmonised GRCh38 metadata and explicit",
    if (legacy) "hm_* harmonised" else "standard", "column definitions; beta and SE on signed effect scale")
  # Extra ratio columns are acceptable only when they agree with the mapped beta.
  beta <- suppressWarnings(as.numeric(sample[[mapping[["b"]]]]))
  ratios <- if (legacy) "hm_odds_ratio" else c("odds_ratio", "hazard_ratio")
  for (column in intersect(ratios, names(sample))) {
    ratio <- suppressWarnings(as.numeric(sample[[column]]))
    valid <- is.finite(beta) & is.finite(ratio) & ratio > 0
    if (any(abs(beta[valid] - log(ratio[valid])) > 5e-4 * (1 + abs(beta[valid]))))
      profile$issues <- c(profile$issues, paste("Mapped beta disagrees with log", column))
  }
  pos <- suppressWarnings(as.numeric(sample[[mapping[["pos"]]]]))
  se <- suppressWarnings(as.numeric(sample[[mapping[["seb"]]]]))
  p <- suppressWarnings(as.numeric(sample[[mapping[["p"]]]]))
  usable <- is.finite(pos) & pos > 0 & is.finite(beta) & is.finite(se) & se > 0 &
    is.finite(p) & p >= 0 & p <= 1 &
    toupper(sample[[mapping[["ea"]]]]) %in% c("A", "C", "G", "T") &
    toupper(sample[[mapping[["nea"]]]]) %in% c("A", "C", "G", "T")
  if (!any(usable)) profile$issues <- c(profile$issues, "No usable harmonised variants in the bounded preview")
  profile
}

.gact_panukb_original_row <- function(row, ancestry) {
  if (!ancestry %in% .gact_panukb_ancestries ||
      !ancestry %in% trimws(strsplit(row$pops, ",", fixed = TRUE)[[1L]]))
    stop("Selected ancestry is absent from the Pan-UKB phenotype")
  required <- c("filename", "aws_path", "md5_hex", "pheno_sex", "trait_type")
  missing <- required[vapply(required, function(field) {
    value <- row[[field]]
    length(value) != 1L || is.na(value) || !nzchar(trimws(value))
  }, logical(1))]
  if (length(missing))
    stop("Missing original Pan-UKB metadata: ", paste(missing, collapse = ", "))
  if (!isTRUE(grepl("^[[:xdigit:]]{32}$", row$md5_hex)))
    stop("Invalid original Pan-UKB provider MD5")
  trait <- row$description
  fallback <- length(trait) != 1L || is.na(trait) || !nzchar(trimws(trait))
  if (fallback) {
    trait <- row$phenocode
    if (row$trait_type != "prescriptions" || length(trait) != 1L ||
        is.na(trait) || !nzchar(trimws(trait)))
      stop("Missing original Pan-UKB metadata: description")
  }
  filename <- trimws(row$filename)
  if (!identical(basename(filename), filename)) stop("Invalid Pan-UKB filename")
  url <- sub("^s3://pan-ukb-us-east-1/", "https://pan-ukb-us-east-1.s3.amazonaws.com/",
             row$aws_path)
  if (!startsWith(url, "https://pan-ukb-us-east-1.s3.amazonaws.com/") ||
      !identical(basename(url), filename)) stop("Unexpected original Pan-UKB download URL")
  url <- paste0(dirname(url), "/", utils::URLencode(filename, reserved = TRUE))
  quantitative <- row$trait_type %in% c("continuous", "biomarkers")
  if (!row$trait_type %in% c("continuous", "biomarkers", "prescriptions", "icd10", "phecode", "categorical"))
    stop("Unknown Pan-UKB trait type")
  cases <- suppressWarnings(as.numeric(row[[paste0("n_cases_", ancestry)]]))
  controls <- if (quantitative) 0 else
    suppressWarnings(as.numeric(row[[paste0("n_controls_", ancestry)]]))
  if (length(cases) != 1L || length(controls) != 1L ||
      !all(is.finite(c(cases, controls))) || cases <= 0 || controls < 0 ||
      any(c(cases, controls) %% 1 != 0) || (!quantitative && controls == 0))
    stop("Missing or invalid ancestry-specific sample counts")
  gender <- unname(c(both_sexes = "both", females = "females", males = "males")[row$pheno_sex])
  if (is.na(gender)) stop("Unknown Pan-UKB sex")
  id <- toupper(substr(as.character(openssl::sha256(filename)), 1L, 24L))
  cache_filename <- filename
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_. -]*\\.tsv\\.bgz$", filename))
    cache_filename <- paste0("panukb-", tolower(id), ".tsv.bgz")
  comments <- paste("Original Pan-UKB", filename, "ancestry", ancestry)
  if (fallback) comments <- paste(comments,
    "(trait label from provider phenocode, description missing)")
  data.frame(accession = paste0("PANUKB-", id, "-", ancestry), filename = cache_filename,
    url = url, md5 = tolower(row$md5_hex), source = paste("Pan-UK Biobank original", ancestry),
    trait = trait, type = if (quantitative) "quantitative" else "binary",
    build = "GRCh37", ancestry = ancestry, gender = gender, strand = "forward",
    category = row$category %||% NA_character_, study_n_total = cases + controls,
    study_n_case = if (quantitative) NA_real_ else cases,
    study_n_control = if (quantitative) NA_real_ else controls,
    cohort_evidence = "Pan-UKB ancestry-specific GWAS columns and phenotype manifest counts",
    study_design = "single_cohort",
    study_design_evidence = "Pan-UKB UK Biobank ancestry-specific GWAS and phenotype manifest",
    reference = "https://pan.ukbb.broadinstitute.org/docs/per-phenotype-files/",
    comments = comments, coverage = "genome_wide",
    coverage_evidence = "Pan-UKB official genome-wide per-phenotype SNP release")
}

.gact_panukb_original_profile <- function(ancestry) {
  fields <- c(chr = "chr", pos = "pos", ea = "alt", nea = "ref",
    b = paste0("beta_", ancestry), seb = paste0("se_", ancestry),
    p = paste0("neglog10_pval_", ancestry))
  list(source = paste("Pan-UK Biobank original", ancestry), mapping = as.list(fields),
    effect_scale = "beta", p_scale = "neglog10p", verified = TRUE,
    evidence = "Pan-UKB original per-phenotype definitions, ALT effect and forward-strand REF")
}

.gact_panukb_code_pattern <- "\\((phecode|ukb data field|icd-?10(?: code)?)[ :]+([a-z0-9.]+)\\)"

.gact_panukb_catalog_code <- function(label) {
  label <- tolower(label)
  parts <- regmatches(label, regexec(.gact_panukb_code_pattern, label, perl = TRUE))
  vapply(parts, function(part) {
    if (!length(part)) return(NA_character_)
    namespace <- if (part[2L] == "ukb data field") "ukb" else
      if (part[2L] == "phecode") "phecode" else "icd10"
    code <- if (namespace == "icd10") gsub(".", "", part[3L], fixed = TRUE) else part[3L]
    paste0(namespace, ":", code)
  }, character(1))
}

.gact_panukb_provider_code <- function(type, code) {
  if (!length(type) || !length(code)) return(character())
  namespace <- unname(c(biomarkers = "ukb", continuous = "ukb", categorical = "ukb",
                        phecode = "phecode", icd10 = "icd10")[type])
  code <- tolower(code)
  icd <- which(type == "icd10")
  code[icd] <- gsub(".", "", code[icd], fixed = TRUE)
  result <- paste0(namespace, ":", code)
  result[is.na(namespace) | is.na(code) | !nzchar(code)] <- NA_character_
  result
}

.gact_panukb_trait_key <- function(x) {
  x <- trimws(gsub(.gact_panukb_code_pattern, "", tolower(x), perl = TRUE))
  x <- sub(" levels$", "", x)
  gsub("[^a-z0-9]", "", gsub("haemoglobin", "hemoglobin", x, fixed = TRUE))
}

.gact_panukb_label_keys <- function(row) {
  labels <- row$description
  if (!is.null(row$coding_description) && !is.na(row$coding_description) &&
      nzchar(row$coding_description)) {
    labels <- c(labels, paste(row$description, row$coding_description))
  }
  .gact_panukb_trait_key(labels)
}

.gact_panukb_keys <- function(row) {
  code <- .gact_panukb_provider_code(row$trait_type, row$phenocode)
  unique(c(paste0("label:", .gact_panukb_label_keys(row)), code[!is.na(code)]))
}

.gact_panukb_trait_score <- function(row, labels) {
  code <- .gact_panukb_provider_code(row$trait_type, row$phenocode)
  codes <- unique(na.omit(.gact_panukb_catalog_code(labels)))
  if (length(codes) && (length(code) != 1L || is.na(code) || !all(codes == code))) return(0L)
  if (any(.gact_panukb_label_keys(row) %in% .gact_panukb_trait_key(labels))) return(2L)
  if (length(codes)) 1L else 0L
}
.gact_panukb_pop_code <- function(sample) {
  categories <- tolower(unlist(sample$sample_ancestry_category))
  keys <- c(EUR = "^european$", CSA = "south asian|central asian",
    EAS = "east asian", MID = "middle eastern", AFR = "african unspecified|sub-saharan african",
    AMR = "hispanic|latin american|admixed american")
  match <- names(keys)[vapply(keys, function(x) any(grepl(x, categories)), logical(1))]
  if (length(match) != 1L) stop("Cannot map Catalog sample ancestry")
  match
}

.gact_panukb_ancestries <- c("AFR", "AMR", "CSA", "EAS", "EUR", "MID")

.gact_catalog_root <- "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"

.gact_recipe_dir <- function(ga, recipe_dir = NULL) {
  if (!is.null(recipe_dir)) return(recipe_dir)
  if ("recipes" %in% names(ga$dirs)) return(ga$dirs[["recipes"]])
  file.path(dirname(ga$dirs[["gstat"]]), "recipes")
}

.gact_design_fields <- c("study_design", "acn", "study_design_evidence",
  "meta_analysis_method", "n_cohorts", "ancestry_composition", "metadata_corrections")

.gact_study_design <- function(study) {
  ancestry <- toupper(trimws(study$ancestry %||% "UNKNOWN"))
  if (is.na(ancestry) || ancestry %in% c("", "NOT REPORTED", "NOT AVAILABLE")) ancestry <- "UNKNOWN"
  if (ancestry %in% c("MULTIPLE", "MULTI-ANCESTRY")) ancestry <- "MIXED"
  acn <- study$acn %||% ancestry
  if (length(acn) != 1L || is.na(acn) || !identical(acn, ancestry))
    stop("Recipe acn and ancestry disagree")
  study$acn <- study$ancestry <- ancestry
  if (!length(study$study_design) ||
      study$study_design %in% c(NA_character_, "not_reported_as_meta_analysis"))
    study$study_design <- "unknown"
  if (!study$study_design %in% c("single_cohort", "meta_analysis", "unknown"))
    stop("Invalid recipe study_design")
  if (!length(study$study_design_evidence) || is.na(study$study_design_evidence))
    study$study_design_evidence <- "Provider metadata does not specify cohort design"
  if (study$study_design != "unknown" && !nzchar(trimws(study$study_design_evidence)))
    stop("Supply study-design evidence")
  n <- study$n_cohorts
  if (!length(n)) n <- NA_real_
  if (length(n) != 1L || (!is.na(n) && (!is.numeric(n) || !is.finite(n) || n < 1 || n != floor(n))))
    stop("Invalid n_cohorts")
  study$n_cohorts <- n
  if (!length(study$meta_analysis_method)) study$meta_analysis_method <- NA_character_
  study
}

.gact_catalog_listing <- function(url) {
  response <- curl::curl_fetch_memory(url, handle = curl::new_handle(timeout = 45,
    maxfilesize = 2 * 1024^2))
  if (response$status_code == 404L) return(character())
  if (response$status_code != 200L) stop("Cannot list Catalog assets: ", url)
  links <- regmatches(rawToChar(response$content),
    gregexpr('href="[A-Za-z0-9][A-Za-z0-9._-]*/?"', rawToChar(response$content)))[[1L]]
  unique(sub('^href="(.*)"$', "\\1", links))
}

.gact_catalog_index <- function() {
  url <- paste0(.gact_catalog_root, "harmonised_list.txt")
  response <- curl::curl_fetch_memory(url, handle = curl::new_handle(timeout = 120))
  if (response$status_code != 200L) stop("Cannot read the GWAS Catalog harmonised-file index")
  .gact_parse_catalog_index(strsplit(rawToChar(response$content), "\n", fixed = TRUE)[[1L]])
}

.gact_parse_catalog_index <- function(lines) {
  paths <- unique(sub("^\\./", "", trimws(lines)))
  pattern <- "^GCST[0-9]{6,8}-GCST[0-9]{6,8}/(GCST[0-9]{6,8})/harmonised/[A-Za-z0-9._-]+\\.h\\.tsv\\.gz$"
  paths <- paths[grepl(pattern, paths)]
  if (!length(paths)) stop("No harmonised gzip TSV files in the GWAS Catalog index")
  accession <- sub(pattern, "\\1", paths)
  ambiguous <- duplicated(accession) | duplicated(accession, fromLast = TRUE)
  keep <- !duplicated(accession)
  data.frame(filename = basename(paths[keep]), analysis = "catalog", accession = accession[keep],
             catalog_path = paths[keep], ambiguous = ambiguous[keep])
}

.gact_catalog_file <- function(id, metadata_dir = NULL, catalog_path = NULL, asset_file = NULL) {
  file <- paste0(id, ".h.tsv.gz")
  num <- as.integer(sub("^GCST", "", id))
  upper <- ceiling(num / 1000) * 1000
  width <- nchar(id) - 4L
  range <- sprintf("GCST%0*d-GCST%0*d", width, upper - 999L, width, upper)
  root <- paste0(.gact_catalog_root, range, "/", id, "/")
  base <- paste0(root, "harmonised/")
  availability <- "harmonised"
  if (is.null(metadata_dir) && is.null(catalog_path)) {
    assets <- .gact_catalog_listing(root)
    harmonised <- if ("harmonised/" %in% assets)
      grep("\\.h\\.tsv\\.gz$", .gact_catalog_listing(base), value = TRUE)
    originals <- grep("\\.(tsv|txt|csv|sumstats|imp)(\\.(gz|bgz|bz2|xz|zip))?$",
                      assets, value = TRUE, ignore.case = TRUE)
    originals <- originals[!grepl("^(read[_ -]?me|notes|md5sum)\\.", originals, ignore.case = TRUE)]
    if (!is.null(asset_file)) {
      if (!asset_file %in% originals) stop("Reviewed original file is absent from the Catalog listing: ", asset_file)
      harmonised <- character()
      originals <- asset_file
    }
    candidates <- if (length(harmonised)) harmonised else originals
    if (!length(candidates))
      stop(errorCondition(paste("No summary-statistics assets listed for", id),
        class = "gact_catalog_asset_review", availability = "unavailable"))
    if (!length(harmonised)) {
      availability <- "original_only"
      base <- root
    }
    if (length(candidates) != 1L)
      stop(errorCondition(paste("Review which Catalog file to use:", paste(candidates, collapse = ", ")),
        class = "gact_catalog_asset_review", availability = availability))
    file <- candidates
    if (availability == "original_only" && !grepl("\\.(tsv|txt)\\.(gz|bgz)$", file, ignore.case = TRUE))
      stop(errorCondition(paste("Original Catalog asset", file, "is available but requires a verified gzip TSV input."),
        class = "gact_catalog_asset_review", availability = availability, filename = file))
  }
  if (!is.null(catalog_path)) {
    file <- basename(catalog_path)
    base <- paste0(.gact_catalog_root, dirname(catalog_path), "/")
  }
  url <- paste0(base, file)
  fetch <- function(remote, local) {
    if (is.null(metadata_dir)) {
      response <- curl::curl_fetch_memory(remote, handle = curl::new_handle(timeout = 45,
        maxfilesize = 2 * 1024^2))
      if (response$status_code != 200L) stop("Cannot fetch Catalog metadata: ", remote)
      text <- rawToChar(response$content)
      Encoding(text) <- "UTF-8"
      text
    } else paste(readLines(file.path(metadata_dir, local), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  }
  meta <- if (availability == "harmonised" || paste0(file, "-meta.yaml") %in% assets)
    yaml::yaml.load(fetch(paste0(url, "-meta.yaml"), paste0(file, "-meta.yaml")), eval.expr = FALSE)
  list(file = file, base = base, url = url, meta = meta %||% list(), fetch = fetch,
       availability = availability)
}

.gact_catalog_md5 <- function(asset, id, reviewed_md5 = NULL) {
  list_url <- paste0(asset$base, "md5sum.txt")
  contents <- tryCatch(asset$fetch(list_url, paste0(id, ".md5")), error = function(e) "")
  listing <- strsplit(contents,
                      "\n", fixed = TRUE)[[1L]]
  entries <- strsplit(trimws(listing), "[[:space:]]+")
  match <- Filter(function(x) length(x) == 2L && sub("^\\*", "", x[2L]) == asset$file, entries)
  checksums <- vapply(match, function(x) x[1L], character(1))
  checksum <- tolower(asset$meta$data_file_md5sum %||% reviewed_md5 %||% checksums)
  if (length(checksum) != 1L || !isTRUE(grepl("^[0-9a-f]{32}$", checksum)) ||
      (!is.null(reviewed_md5) && !identical(tolower(reviewed_md5), checksum)) ||
      (length(checksums) && !identical(tolower(checksums), checksum))) {
    stop("Provide a verified input MD5, or resolve disagreement with the Catalog checksum list: ", id)
  }
  checksum
}

.gact_panukb_catalog_row <- function(row, id, analysis, metadata_dir,
                                    catalog_label = NULL, alternatives = NULL) {
  asset <- .gact_catalog_file(id, metadata_dir)
  meta <- asset$meta
  file <- asset$file
  if (!identical(meta$gwas_id, id) || !identical(meta$data_file_name, file) ||
      !identical(meta$genome_assembly, "GRCh38") ||
      !identical(meta$coordinate_system, "1-based") || !isTRUE(meta$is_harmonised) ||
      !isTRUE(grepl("^GWAS-SSF", meta$file_type)) ||
      !any(grepl("pan.ukbb.broadinstitute.org", meta$author_notes, fixed = TRUE))) {
    .gact_panukb_mismatch("Catalog metadata does not match the selected Pan-UKB phenotype: ", id)
  }
  labels <- c(unlist(meta$trait_description, use.names = FALSE), catalog_label)
  score <- .gact_panukb_trait_score(row, labels)
  if (!score) .gact_panukb_mismatch("Catalog phenotype code or label differs: ", id)
  sexes <- c(both_sexes = "combined", females = "female", males = "male")
  if (!identical(meta$sex, unname(sexes[row$pheno_sex]))) .gact_panukb_mismatch("Catalog sex scope differs: ", id)
  pops <- switch(analysis, hq = strsplit(row$pops_pass_qc, ",", fixed = TRUE)[[1L]],
                 all = strsplit(row$pops, ",", fixed = TRUE)[[1L]], analysis)
  catalog_pops <- vapply(meta$samples, .gact_panukb_pop_code, character(1))
  if (!length(pops) || anyNA(pops) || anyDuplicated(catalog_pops) ||
      !setequal(pops, catalog_pops)) .gact_panukb_mismatch("Catalog ancestry scope differs: ", id)
  sizes <- vapply(meta$samples, function(sample) as.numeric(sample$sample_size), numeric(1))
  flags <- lapply(meta$samples, `[[`, "case_control_study")
  counts <- .gact_panukb_cohort_counts(row, catalog_pops, sizes, flags)
  if (is.null(counts)) {
    .gact_panukb_mismatch("Catalog cohort counts differ from the selected Pan-UKB analysis: ", id)
  }
  coverage <- .gact_require_gwas_coverage(meta,
    "Pan-UKB official genome-wide per-phenotype SNP release", id)
  for (i in seq_len(nrow(alternatives) %||% 0L)) {
    other <- alternatives[i, , drop = FALSE]
    if (.gact_panukb_trait_score(other, labels) >= score &&
        !is.null(.gact_panukb_cohort_counts(other, catalog_pops, sizes, flags))) {
      .gact_panukb_mismatch("Catalog phenotype, sex and cohort also match ", other$filename, ": ", id)
    }
  }
  binary <- counts$binary
  data.frame(accession = id, filename = file, url = asset$url, md5 = .gact_catalog_md5(asset, id),
    source = "Pan-UK Biobank Catalog harmonised GWAS-SSF v1.0", trait = row$description,
    type = if (binary) "binary" else "quantitative", build = "GRCh38",
    ancestry = if (length(pops) == 1L) pops else "Mixed",
    gender = switch(row$pheno_sex, both_sexes = "both", females = "females", males = "males"),
    category = row$category, strand = "forward", study_n_total = sum(sizes),
    study_n_case = if (binary) sum(counts$cases) else NA_real_,
    study_n_control = if (binary) sum(counts$controls) else NA_real_,
    comments = paste0("Pan-UKB ", row$filename, "; analysis=", analysis, "; groups=", paste(pops, collapse = ",")),
    cohort_evidence = if (analysis %in% .gact_panukb_ancestries)
      "Pan-UKB separate ancestry GWAS and matching Catalog sample metadata" else NA_character_,
    reference = .gact_gwas_catalog_url(id), coverage = coverage$coverage,
    coverage_evidence = coverage$evidence, stringsAsFactors = FALSE)
}

.gact_panukb_cohort_counts <- function(row, pops, sizes, flags) {
  if (!is.null(row$pops) &&
      !all(pops %in% trimws(strsplit(row$pops, ",", fixed = TRUE)[[1L]]))) return(NULL)
  binary <- !row$trait_type %in% c("continuous", "biomarkers")
  cases <- as.numeric(unlist(row[paste0("n_cases_", pops)]))
  controls <- if (binary) as.numeric(unlist(row[paste0("n_controls_", pops)])) else
    rep(0, length(pops))
  if (length(cases) != length(pops) || length(controls) != length(pops) ||
      anyNA(c(cases, controls, sizes)) || !all(sizes == cases + controls) ||
      !all(vapply(flags, identical, logical(1), binary))) return(NULL)
  list(binary = binary, cases = cases, controls = controls)
}

.gact_gwas_coverage <- function(meta, evidence = NULL) {
  notes <- tolower(paste(unlist(meta[c("author_notes", "file_type")]), collapse = " "))
  technology <- tolower(paste(unlist(meta$genotyping_technology), collapse = " "))
  restricted <- c(
    cis_only = "\\bcis[-_ ]only\\b|\\bonly (cis|variants within)\\b|\\bcis[-_ ](pqtl|eqtl|sqtl|mqtl) summary",
    targeted = "\\b(targeted|candidate)[-_ ](region|gene|variant|snp)|\\bregional[-_ ]only\\b",
    exome = "\\b(exome[-_ ]only|exome[-_ ]wide|whole[-_ ]exome)\\b",
    gene_based = "\\bgene[-_ ](based|level)\\b|\\bburden (test|results|analysis)\\b",
    hits_only = "\\b(significant|lead|top)[-_ ](variants|snps|hits)[-_ ]only\\b"
  )
  matched <- names(restricted)[vapply(restricted, function(pattern)
    grepl(pattern, notes, perl = TRUE), logical(1L))]
  if (!length(matched) && grepl("\\bexome\\b|exomechip", technology, perl = TRUE) &&
      !grepl("genome[-_ ]wide|whole[-_ ]genome", technology, perl = TRUE))
    matched <- "exome"
  if (length(matched)) return(list(coverage = "restricted",
    evidence = paste("Metadata indicates", paste(matched, collapse = ", "))))
  explicit <- grepl("\\bgenome[-_ ]wide[ -](association|summary|snp|variant|pqtl|mqtl|scan|analysis|results)\\b",
                    notes, perl = TRUE)
  negated <- grepl("\\b(not(?: a)?|non)[-_ ]genome[-_ ]wide\\b", notes, perl = TRUE)
  if (negated) return(list(coverage = "restricted", evidence = "Metadata indicates non-genome-wide results"))
  if (explicit) return(list(coverage = "genome_wide", evidence = paste(
    "Provider metadata", paste(unlist(meta[c("author_notes", "file_type")]), collapse = " "))))
  if (!is.null(evidence)) return(list(coverage = "genome_wide", evidence = evidence))
  list(coverage = "unclear", evidence = "Metadata does not establish genome-wide SNP coverage")
}

.gact_require_gwas_coverage <- function(meta, evidence, id) {
  coverage <- .gact_gwas_coverage(meta, evidence)
  if (coverage$coverage != "genome_wide")
    stop(errorCondition(paste(coverage$evidence, id), class = "gact_coverage_review",
                        coverage = coverage$coverage, coverage_evidence = coverage$evidence))
  coverage
}

.gact_catalog_coverage <- function(asset, evidence, id) {
  coverage <- .gact_gwas_coverage(asset$meta, evidence)
  if (coverage$coverage == "unclear") {
    technology <- paste(unlist(asset$meta$genotyping_technology), collapse = " ")
    # The small provider log supplies file-level evidence, not just an assay label.
    if (grepl("genome[-_ ]wide|whole[-_ ]genome", technology, ignore.case = TRUE)) {
      url <- paste0(asset$base, id, ".running.log")
      log <- tryCatch(asset$fetch(url, paste0(id, ".running.log")), error = function(e) "")
      lines <- strsplit(paste(log, collapse = "\n"), "\n", fixed = TRUE)[[1L]]
      line <- grep("sites successfully harmoni[sz]ed", lines, value = TRUE)
      pattern <- "\\([[:space:]]*([0-9,]+)[[:space:]]+of[[:space:]]+[0-9,]+[[:space:]]*\\)"
      matches <- regmatches(line, regexec(pattern, line))
      counts <- vapply(matches, function(x) if (length(x) > 1L)
        as.numeric(gsub(",", "", x[2L], fixed = TRUE)) else NA_real_, numeric(1))
      if (length(counts) == 1L && is.finite(counts) && counts >= 1000000) {
        coverage <- list(coverage = "genome_wide", evidence = paste0(
          "Genome-wide assay and provider harmonisation log: ", counts,
          " successfully harmonised variants; ", url,
          " (coverage screening, not a full-file coverage audit)"))
      }
    }
  }
  if (coverage$coverage != "genome_wide")
    stop(errorCondition(paste(coverage$evidence, id), class = "gact_coverage_review",
                        coverage = coverage$coverage, coverage_evidence = coverage$evidence))
  coverage
}

.gact_catalog_study_scope <- function(meta, id) {
  design <- trimws(paste(unlist(meta[c("study_design", "analysis_software", "author_notes")]),
                        collapse = " "))
  is_meta <- grepl(paste0("\\b(METAL|METASOFT|GWAMA|MR[-_ ]MEGA|METACARPA|",
                         "meta[-_ ]?analys[ie]s|meta[-_ ]?analy[sz](ed|ing))\\b"),
                   design, ignore.case = TRUE, perl = TRUE)
  single <- grepl("\\bsingle[-_ ]cohort\\b", design, ignore.case = TRUE)
  samples <- meta$samples
  ancestry <- unique(trimws(unlist(lapply(samples, `[[`, "sample_ancestry_category"),
                                  use.names = FALSE)))
  categories <- unique(trimws(unlist(strsplit(ancestry, ",|;| and | or ", perl = TRUE))))
  codes <- unique(vapply(categories, function(x) tryCatch(
    .gact_panukb_pop_code(list(sample_ancestry_category = x)), error = function(e)
      if (grepl("African American|Afro-Caribbean", x, ignore.case = TRUE)) "AFR" else
        if (toupper(x) %in% .gact_panukb_ancestries) toupper(x) else "UNKNOWN"), ""))
  explicit_mixed <- any(grepl("^(mixed|multiple|multi[- ]ancestry|trans[- ]ancestry)( ancestry| ancestries)?$",
                              categories, ignore.case = TRUE))
  known <- setdiff(codes, "UNKNOWN")
  code <- if (explicit_mixed || length(known) > 1L) "MIXED" else
    if (length(known) == 1L && !"UNKNOWN" %in% codes) known else "UNKNOWN"
  list(ancestry = code,
       ancestry_composition = if (length(ancestry)) paste(ancestry, collapse = "; ") else NA_character_,
       study_design = if (is_meta) "meta_analysis" else if (single) "single_cohort" else "unknown",
       study_design_evidence = if (is_meta || single) paste("Catalog metadata", design) else
         "Provider metadata does not specify cohort design",
       meta_analysis_method = meta$meta_analysis_method %||% NA_character_,
       n_cohorts = meta$n_cohorts %||% NA_real_)
}

.gact_catalog_recipe_row <- function(id, evidence, catalog_path = NULL, coverage_evidence = NULL,
                                     correction = NULL) {
  asset <- if (is.null(correction$filename)) .gact_catalog_file(id, catalog_path = catalog_path) else
    .gact_catalog_file(id, asset_file = correction$filename)
  meta <- asset$meta
  original <- identical(asset$availability, "original_only")
  if (original && is.null(correction$mapping))
    stop(errorCondition(paste("Original Catalog asset", asset$file,
      "requires reviewed mapping, build, strand, effect/SE scale and checksum before import."),
      class = "gact_catalog_asset_review", availability = "original_only", filename = asset$file))
  scope <- .gact_catalog_study_scope(meta, id)
  if (!original && (!identical(meta$gwas_id, id) || !identical(meta$data_file_name, asset$file) ||
      !identical(meta$genome_assembly, "GRCh38") || !identical(meta$coordinate_system, "1-based") ||
      !isTRUE(meta$is_harmonised))) {
    stop("Expected a harmonised, 1-based GRCh38 file: ", id)
  }
  if (original && (!isTRUE(correction$build %in% c("GRCh37", "GRCh38")) ||
      !identical(correction$strand, "forward") || !identical(correction$coordinate_system, "1-based") ||
      !identical(correction$effect_scale, "beta") || !identical(correction$se_scale, "beta") ||
      !isTRUE(correction$p_scale %in% c("p", "neglog10p"))))
    stop("Review source build, 1-based positions, forward alleles, signed beta and SE scale for ", id)
  coverage <- .gact_catalog_coverage(asset, coverage_evidence %||% correction$coverage_evidence, id)
  trait <- correction$trait %||% unlist(meta$trait_description, use.names = FALSE)
  samples <- meta$samples
  for (field in intersect(names(scope), names(correction))) scope[[field]] <- correction[[field]]
  if (!is.null(correction$acn)) {
    if (!is.null(correction$ancestry) && !identical(correction$acn, correction$ancestry))
      stop("Reviewed acn and ancestry disagree")
    scope$ancestry <- correction$acn
  }
  if (!is.null(correction$study_design)) scope$study_design_evidence <- correction$evidence
  flags <- lapply(samples, `[[`, "case_control_study")
  if (!is.null(correction$type)) flags <- list(identical(correction$type, "binary"))
  if (!length(flags) || !all(vapply(flags, function(x) identical(x, TRUE) || identical(x, FALSE),
                                   logical(1))) || length(unique(flags)) != 1L) {
    stop(errorCondition(paste0("Catalog metadata does not establish the study type for ", id,
         ". Supply metadata_corrections with a reviewed type and evidence."),
         class = "gact_catalog_asset_review", availability = asset$availability %||% "harmonised",
         filename = asset$file))
  }
  if (length(trait) != 1L || anyNA(trait) || !nzchar(trait))
    stop("Catalog metadata does not establish a single trait: ", id)
  size <- if (length(samples) == 1L) samples[[1L]]$sample_size else NULL
  counts <- stats::setNames(rep(NA_real_, 2L), c("case_count", "control_count"))
  if (flags[[1L]] && length(samples) == 1L) {
    for (field in names(counts)) {
      value <- samples[[1L]][[field]]
      if (is.null(value)) next
      if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
          value <= 0 || value %% 1 != 0 ||
          (is.numeric(size) && length(size) == 1L && is.finite(size) && value > size))
        stop("Invalid Catalog ", field, ": ", id)
      counts[field] <- value
    }
    if (all(is.finite(counts)) && is.numeric(size) && length(size) == 1L &&
        is.finite(size) && sum(counts) != size)
      stop("Catalog case/control counts disagree with sample_size: ", id)
  }
  result <- data.frame(accession = id, filename = asset$file, url = asset$url,
    md5 = .gact_catalog_md5(asset, id, correction$md5),
    source = if (original) "GWAS Catalog original" else paste("GWAS Catalog harmonised", meta$file_type %||% "legacy"),
    trait = trait, type = if (flags[[1L]]) "binary" else "quantitative",
    build = if (original) correction$build else "GRCh38",
    strand = "forward", cohort_evidence = evidence %||% NA_character_,
    gender = unname(c(combined = "both", female = "females", male = "males")[meta$sex %||% ""]),
    study_n_total = if (is.numeric(size) && length(size) == 1L && is.finite(size) && size > 0)
      size else NA_real_,
    study_n_case = unname(counts["case_count"]),
    study_n_control = unname(counts["control_count"]),
    comments = paste("Catalog ancestry:", scope$ancestry_composition),
    metadata_corrections = if (length(correction))
      as.character(jsonlite::toJSON(correction, auto_unbox = TRUE, digits = NA)) else NA_character_,
    reference = .gact_gwas_catalog_url(id), coverage = coverage$coverage,
    coverage_evidence = coverage$evidence, stringsAsFactors = FALSE)
  for (field in names(scope)) result[[field]] <- scope[[field]]
  .gact_study_design(result)
}

.gact_panukb_mismatch <- function(...) {
  stop(errorCondition(paste0(...), class = "gact_panukb_mismatch"))
}

#' Scan Pan-UK Biobank and GWAS Catalog studies for ingestion
#'
#' Match phenotypes or Catalog accessions to verifiable variant files. Use the
#' C++ reader on a bounded gzip prefix and prepare recipes and an import manifest.
#' Verified recipes are keyed by accession and input MD5. Use the same
#' `recipe_dir` to reuse them on later scans; metadata is checked again.
#' Sample counts are compared numerically so JSON integer and double
#' representations of the same count reuse the same recipe.
#' Pan-UKB discovery uses phenotype codes and labels, then checks sex,
#' ancestry and cohort counts against the Catalog metadata. Ambiguous
#' phenotype matches and shared checksums require review.
#' Unresolved studies appear in the review report. The scanner only writes
#' recipes and reports. The importer verifies the full file MD5.
#' On completion, recipes.tsv in recipe_dir is refreshed from all top-level
#' verified JSON recipes, including those outside the current selection. It
#' contains one metadata row per recipe. JSONs are not modified. Unverified
#' drafts are omitted; unreadable or malformed JSONs are skipped with a warning.
#' The TSV is replaced only after the new file has been fully written. It is
#' an inventory of cached recipes; the scan manifest records current readiness.
#' Explicit Catalog case_count/control_count fields are retained as study
#' metadata and checked against sample_size. Missing breakdowns are not inferred.
#' Original Pan-UKB scans use the provider manifest's download paths, MD5s,
#' sex and ancestry-specific counts. Recipes select one ancestry's signed beta,
#' SE and negative log10 p-value columns. Cross-ancestry meta-analysis columns
#' remain unmapped. Binary case/control frequencies remain unmapped.
#' Prescription traits with no description use the provider phenocode as the
#' label and record that choice. Reserved filename characters are URL-encoded
#' and use a stable safe local cache filename.
#' Catalog scans accept standard and legacy harmonised columns after preview
#' validation; a GWAS-SSF label is not required. Legacy hm_* coordinates and
#' alleles take precedence over source columns. Conflicting beta/ratio effects
#' and inferred or missing mappings require review.
#' Coverage is screened before previews and recipe reuse. Explicit restricted
#' scope is excluded. If scope wording is absent, a genome-wide assay plus at
#' least one million successfully harmonised variants in the provider's running
#' log supplies screening evidence. Neither an assay label nor a leading preview
#' alone suffices. Catalog recipes record study design, evidence and ancestry
#' code (`acn`). Supported meta-analyses use a single ancestry code or `MIXED`.
#' Unspecified designs are `unknown`.
#' A unique standard sample-size column (n, N, N_sample_size, sample_size,
#' n_total or total_sample_size) is mapped to per-variant n. Missing n stays
#' missing; observed values must be finite and positive. Multiple candidates
#' require review. Study-level sample counts are not assigned to variants.
#'
#' @param selection Pan-UKB data frame with filename, an ancestry in the
#'   analysis column, and optional accession, or a vector of Catalog accessions.
#'   Omit it to select all available phenotype and ancestry pairs.
#' @param out_dir New or empty scan report directory. Defaults to a new
#'   directory under `recipe_dir/reviews`.
#' @param phenotype_manifest Official compressed Pan-UKB manifest URL or local path.
#' @param preview_rows Number of complete leading rows to inspect.
#' @param max_preview_bytes Maximum compressed bytes requested per file.
#' @param recipe_dir Persistent recipe directory. Defaults to `out_dir/recipes`.
#' @param source `"panukb"` or `"catalog"`.
#' @param analysis `"per_ancestry"` (default) or one Pan-UKB ancestry code
#'   for scans of the full phenotype manifest.
#' @param cohort_evidence Optional named character vector of reviewed
#'   study-design evidence keyed by Catalog accession, retained in the recipe.
#'   Use `metadata_corrections` to supply a reviewed classification.
#' @param metadata_corrections List keyed by Catalog accession. Each correction
#'   includes `evidence` and any reviewed metadata, for example `type`.
#'   For an original asset also document the mapping, 1-based coordinates,
#'   genome build, forward strand, signed beta and SE scales, and p-value scale.
#'   Supply a verified MD5 if the Catalog does not provide one.
#' @param quality_filters List keyed by accession. Each policy can define
#'   `low_confidence = list(column, evidence)` and
#'   `info = list(column, min, evidence)`. The selected Pan-UKB low-confidence
#'   flag is used when present. Missing values in a selected filter fail it.
#' @param coverage_evidence Optional named character vector of reviewed evidence
#'   establishing genome-wide SNP coverage, keyed by Catalog accession.
#'   Explicitly restricted metadata takes precedence. Unclear coverage needs review.
#'   Proteins and metabolites are included when their files meet the same coverage rules.
#' @param GAlist Existing GRCh38 database descriptor. Its recipes directory is
#'   the default when supplied.
#' @param repository Provider name: `"pan-ukb"` or `"gwas-catalog"`.
#'   Catalog scans with no selection use the published harmonised-file index.
#' @param workers Number of concurrent recipe scans. Defaults to 1.
#' @param files For Pan-UKB, use `"catalog"` (default) for harmonised Catalog
#'   matches or `"original"` for the provider's GRCh37 files. Original files
#'   require GAlist and its installed liftover map. Each recipe selects one
#'   ancestry and records the preview build check and liftover index checksum.
#' @return Paths to the manifest and format profiles, and a per-study review table.
#'   Coverage is `genome_wide`, `restricted`, or `unclear`. Restricted files
#'   have status `excluded` and unclear files have status `needs_review`.
#'   The import manifest contains only ready studies.
#'   `recipes_tsv` is the path to the refreshed inventory and `recipe_dir`
#'   can be passed to [ingestGWAS()].
#' @export
scanGWAS <- function(selection = NULL, out_dir = NULL,
    phenotype_manifest = "https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_release/phenotype_manifest.tsv.bgz",
    preview_rows = 1000L, max_preview_bytes = 1024L * 1024L, recipe_dir = NULL,
    source = c("panukb", "catalog"), analysis = "per_ancestry", cohort_evidence = NULL,
    GAlist = NULL, repository = NULL, workers = 1L,
    files = c("catalog", "original"), coverage_evidence = NULL,
    metadata_corrections = NULL, quality_filters = NULL) {
  if (!is.null(repository)) {
    provider <- c("pan-ukb" = "panukb", "gwas-catalog" = "catalog")
    selected <- unname(provider[match.arg(repository, names(provider))])
    if (!missing(source) && !identical(match.arg(source), selected))
      stop("source and repository specify different providers")
    source <- selected
  }
  source <- match.arg(source)
  files <- match.arg(files)
  original <- files == "original"
  if (original && (source != "panukb" || is.null(GAlist)))
    stop("Original Pan-UKB scans require repository = 'pan-ukb' and GAlist")
  map_dir <- map_info <- NULL
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1L || workers > .Machine$integer.max || workers != floor(workers))
    stop("workers must be a positive integer")
  if (!is.null(GAlist)) {
    if (!identical(.gact_catalog_build(GAlist), "GRCh38"))
      stop("scanGWAS() requires a GRCh38 database when GAlist is supplied")
    recipe_dir <- .gact_recipe_dir(GAlist, recipe_dir)
    if (original) {
      map_dir <- .gact_liftover_dir(GAlist)
      map_info <- .gact_liftover_index(map_dir, GAlist)
    }
  }
  if (!original && !requireNamespace("yaml", quietly = TRUE)) stop("Install yaml to read Catalog metadata")
  if (is.null(out_dir) && is.null(recipe_dir)) stop("Supply GAlist, out_dir, or recipe_dir")
  if (is.null(out_dir)) out_dir <- tempfile("scan-", tmpdir = file.path(recipe_dir, "reviews"))
  if (is.null(recipe_dir)) recipe_dir <- file.path(out_dir, "recipes")
  if (!is.null(cohort_evidence) && (!is.character(cohort_evidence) ||
      is.null(names(cohort_evidence)) || anyNA(cohort_evidence) ||
      any(!nzchar(trimws(cohort_evidence))) || anyDuplicated(names(cohort_evidence)) ||
      !all(grepl("^GCST[0-9]{6,8}$", names(cohort_evidence))))) {
    stop("cohort_evidence must contain reviewed evidence named by Catalog accession")
  }
  cohort_evidence <- as.list(cohort_evidence)
  if (!is.null(coverage_evidence) && (!is.character(coverage_evidence) ||
      is.null(names(coverage_evidence)) || anyNA(coverage_evidence) ||
      any(!nzchar(trimws(coverage_evidence))) || anyDuplicated(names(coverage_evidence)) ||
      !all(grepl("^GCST[0-9]{6,8}$", names(coverage_evidence)))))
    stop("coverage_evidence must contain reviewed evidence named by Catalog accession")
  coverage_evidence <- as.list(coverage_evidence)
  for (policies in list(metadata_corrections, quality_filters)) {
    if (!is.null(policies) && (!is.list(policies) || is.null(names(policies)) ||
        anyDuplicated(names(policies)) || anyNA(names(policies)) ||
        !all(nzchar(names(policies))) || !all(vapply(policies, is.list, logical(1)))))
      stop("metadata_corrections and quality_filters must be lists named by accession")
  }
  for (correction in metadata_corrections) {
    if (!is.character(correction$evidence) || length(correction$evidence) != 1L ||
        is.na(correction$evidence) || !nzchar(trimws(correction$evidence)) ||
        (!is.null(correction$type) && !isTRUE(correction$type %in% c("binary", "quantitative"))))
      stop("Supply evidence and a valid study type for each reviewed metadata correction")
  }
  if (source == "panukb") {
    phenotype <- .gact_read_panukb_manifest(phenotype_manifest)
    if (is.null(selection)) {
      if (length(analysis) != 1L || !analysis %in% c("per_ancestry", .gact_panukb_ancestries))
        stop("Choose per_ancestry or one Pan-UKB ancestry code")
      populations <- lapply(strsplit(phenotype$pops, ",", fixed = TRUE), function(pops) {
        eligible <- if (analysis == "per_ancestry") .gact_panukb_ancestries else analysis
        intersect(trimws(pops), eligible)
      })
      selection <- data.frame(filename = rep(phenotype$filename, lengths(populations)),
                              analysis = unlist(populations, use.names = FALSE))
    }
  } else {
    if (is.null(selection)) {
      selection <- .gact_catalog_index()
    } else {
      if (!is.character(selection) || !length(selection) || anyNA(selection) ||
          anyDuplicated(selection) || !all(grepl("^GCST[0-9]{6,8}$", selection))) {
        stop("Supply unique GWAS Catalog accessions")
      }
      selection <- data.frame(filename = paste0(selection, ".h.tsv.gz"),
                              analysis = "catalog", accession = selection)
    }
  }
  required <- c("filename", "analysis")
  if (!is.data.frame(selection) || !nrow(selection) || !all(required %in% names(selection)) ||
      anyNA(selection[required]) || (source == "panukb" &&
      (anyDuplicated(selection[required]) || !all(selection$analysis %in% .gact_panukb_ancestries)))) {
    stop("Supply unique Pan-UKB filename and single-ancestry analysis pairs")
  }
  if (!"accession" %in% names(selection)) selection$accession <- NA_character_
  selection$accession <- as.character(selection$accession)
  explicit <- !is.na(selection$accession) & nzchar(selection$accession)
  if (original && any(explicit)) stop("Original Pan-UKB scans use provider IDs. Omit Catalog accessions")
  if (!all(grepl("^GCST[0-9]{6,8}$", selection$accession[explicit]))) stop("Invalid Catalog accession")
  for (value in list(preview_rows, max_preview_bytes)) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value >= .Machine$integer.max || value != floor(value)) {
      stop("Preview limits must be positive integers")
    }
  }
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE))) {
    stop("out_dir must be new or empty")
  }
  at <- if (source == "panukb") match(selection$filename, phenotype$filename)
  catalog <- if (source == "panukb" && !original && any(!explicit & !is.na(at))) {
    tryCatch(.gact_panukb_index_catalog(.gact_panukb_catalog_studies()),
             error = function(e) e)
  } else list()
  phenotype_index <- if (source == "panukb") .gact_panukb_index_phenotypes(phenotype)
  for (path in c(out_dir, recipe_dir)) {
    if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE))
      stop("Cannot create scan directory: ", path)
  }
  out_dir <- normalizePath(out_dir, winslash = "/", mustWork = TRUE)
  recipe_dir <- normalizePath(recipe_dir, winslash = "/", mustWork = TRUE)
  review <- data.frame(filename = selection$filename, analysis = selection$analysis,
    accession = selection$accession, status = "needs_review", preview_bytes = NA_integer_,
    preview_rows = NA_integer_, reused = FALSE, recipe = NA_character_, issues = NA_character_,
    coverage = NA_character_, coverage_evidence = NA_character_,
    availability = NA_character_, warnings = NA_character_)
  rows <- formats <- vector("list", nrow(selection))
  context <- list(
    selection = selection, review = review, source = source, at = at, explicit = explicit,
    phenotype = if (source == "panukb") phenotype else NULL, catalog = catalog,
    phenotype_index = phenotype_index, cohort_evidence = cohort_evidence,
    coverage_evidence = coverage_evidence,
    metadata_corrections = metadata_corrections, quality_filters = quality_filters,
    build_descriptor = if (!is.null(GAlist)) list(dirs = GAlist$dirs),
    out_dir = out_dir, recipe_dir = recipe_dir, preview_rows = preview_rows,
    max_preview_bytes = max_preview_bytes, original = original,
    map_dir = map_dir, map_info = map_info
  )
  count <- min(as.integer(workers), nrow(selection))
  if (count > 1L) {
    cluster <- parallel::makePSOCKcluster(count)
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, .libPaths, .libPaths())
    .gact_scan_context <- context
    parallel::clusterExport(cluster, ".gact_scan_context", envir = environment())
  }
  for (start in seq.int(1L, nrow(selection), by = 100L)) {
    indices <- seq.int(start, min(start + 99L, nrow(selection)))
    message("Scanning GWAS recipes ", start, "\u2013", tail(indices, 1L), "/", nrow(selection),
            " (", count, " workers)")
    results <- if (count > 1L) {
      parallel::parLapplyLB(cluster, indices, .gact_scan_recipe_worker, chunk.size = 1L)
    } else {
      lapply(indices, .gact_scan_recipe_one, context = context)
    }
    for (j in seq_along(indices)) {
      i <- indices[j]
      result <- results[[j]]
      review[i, ] <- result$review
      if (identical(result$review$status, "ready")) {
        rows[[i]] <- result$manifest
        formats[[i]] <- result$format
      }
    }
  }
  accepted <- which(review$status == "ready")
  for (field in c("accession", "md5")) {
    values <- vapply(rows[accepted], function(row) row[[field]], character(1))
    duplicate <- accepted[duplicated(values) | duplicated(values, fromLast = TRUE)]
    if (original && field == "md5" && length(duplicate)) {
      shared <- do.call(rbind, rows[duplicate])
      same_file <- vapply(split(shared$filename, shared$md5),
                          function(x) length(unique(x)) == 1L, logical(1L))
      allowed <- .gact_shared_panukb_inputs(shared) & same_file[shared$md5]
      duplicate <- duplicate[!allowed]
    }
    review$status[duplicate] <- "needs_review"
    review$issues[duplicate] <- paste("Multiple selections resolved to the same", field)
  }
  accepted <- which(review$status == "ready")
  manifest <- file.path(out_dir, "manifest.tsv")
  knowledge <- file.path(out_dir, "formats.json")
  report <- file.path(out_dir, "scan_review.tsv")
  prepared <- if (length(accepted)) data.table::rbindlist(rows[accepted], fill = TRUE) else
    as.data.frame(stats::setNames(rep(list(character()), 9L),
      c("accession", "filename", "url", "md5", "source", "trait", "type", "build", "ancestry")))
  data.table::fwrite(prepared, manifest, sep = "\t", na = "NA")
  data.table::fwrite(review, report, sep = "\t", na = "NA")
  jsonlite::write_json(list(formats = unique(formats[accepted])), knowledge,
    auto_unbox = TRUE, pretty = TRUE)
  recipes_tsv <- .gact_write_recipe_inventory(recipe_dir)
  invisible(list(manifest = manifest, knowledge = knowledge, review = review, report = report,
                 recipes_tsv = recipes_tsv, recipe_dir = recipe_dir))
}

.gact_write_recipe_inventory <- function(recipe_dir) {
  fields <- c("accession", "filename", "source", "trait", "type", "ancestry",
    "build", "gender", "study_n_total", "study_n_case", "study_n_control",
    "reference", "input_url", "input_md5", .gact_design_fields)
  numeric_fields <- c("study_n_total", "study_n_case", "study_n_control", "n_cohorts")
  skipped <- character()
  paths <- list.files(recipe_dir, pattern = "\\.json$", full.names = TRUE)
  rows <- lapply(paths, function(path) {
    tryCatch({
      recipe <- jsonlite::read_json(path, simplifyVector = TRUE)
      if (!is.list(recipe) || !isTRUE(recipe$verified)) return(NULL)
      recipe <- .gact_study_design(recipe)
      row <- stats::setNames(lapply(fields, function(field) {
        value <- recipe[[field]]
        if (is.null(value) || !length(value)) return(if (field %in% numeric_fields) NA_real_ else NA_character_)
        if (!is.atomic(value) || length(value) != 1L) stop("Nonscalar recipe metadata")
        value
      }), fields)
      if (anyNA(unlist(row[c("accession", "input_md5")])) ||
          any(!nzchar(unlist(row[c("accession", "input_md5")]))))
        stop("Missing recipe identity")
      row$recipe_file <- basename(path)
      row
    }, error = function(e) {
      skipped <<- c(skipped, basename(path))
      NULL
    })
  })
  # Keep a stable header even when no verified recipes exist.
  empty <- stats::setNames(lapply(c(fields, "recipe_file"), function(field)
    if (field %in% numeric_fields) numeric() else character()), c(fields, "recipe_file"))
  table <- data.table::rbindlist(c(list(empty), Filter(Negate(is.null), rows)), fill = TRUE)
  if (nrow(table)) {
    order <- order(table$accession, table$recipe_file, method = "radix")
    table <- table[order]
  }
  output <- file.path(recipe_dir, "recipes.tsv")
  staged <- tempfile(".recipes-", tmpdir = recipe_dir, fileext = ".tsv")
  on.exit(unlink(staged), add = TRUE)
  data.table::fwrite(table, staged, sep = "\t", na = "NA")
  .publish_gwas_import_file(staged, output, replace = TRUE)
  if (length(skipped)) warning("Skipped ", length(skipped),
    " unreadable or malformed recipe JSON file(s) while updating recipes.tsv: ",
    paste(head(skipped, 5L), collapse = ", "), call. = FALSE)
  output
}

.gact_scan_recipe_worker <- function(i) {
  .gact_scan_recipe_one(i, get(".gact_scan_context", envir = .GlobalEnv))
}

.gact_scan_recipe_one <- function(i, context) {
  with(context, {
    entry <- review[i, , drop = FALSE]
    reviewed <- metadata_corrections[[selection$accession[i]]]
    result <- tryCatch({
      picked <- if (original) {
        if (is.na(at[i])) stop("Filename is absent from the Pan-UKB phenotype manifest")
        .gact_panukb_original_row(phenotype[at[i], , drop = FALSE], selection$analysis[i])
      } else if (source == "catalog") {
        id <- selection$accession[i]
        if (isTRUE(selection$ambiguous[i])) stop("Multiple harmonised files listed for ", id)
        .gact_catalog_recipe_row(id, cohort_evidence[[id]], selection$catalog_path[i],
                                 coverage_evidence[[id]], reviewed)
      } else {
        if (is.na(at[i])) stop("Filename is absent from the Pan-UKB phenotype manifest")
        row <- phenotype[at[i], , drop = FALSE]
        candidates <- if (explicit[i]) {
          data.frame(accession = selection$accession[i], label = NA_character_)
        } else {
          if (inherits(catalog, "error")) stop(catalog)
          .gact_panukb_candidates(row, catalog, selection$analysis[i])
        }
        alternatives <- if (!explicit[i]) {
          siblings <- unlist(phenotype_index[paste(.gact_panukb_keys(row), row$pheno_sex)],
                             use.names = FALSE)
          phenotype[setdiff(siblings, at[i]), , drop = FALSE]
        }
        .gact_panukb_scan_match(row, candidates, selection$analysis[i], alternatives)
      }
      picked <- .gact_study_design(picked)
      catalog_original <- identical(picked$source, "GWAS Catalog original")
      if (source == "catalog") {
        entry$filename <- picked$filename
        entry$availability <- if (catalog_original) "original_only" else "harmonised"
      }
      if (picked$acn == "UNKNOWN") stop("Ancestry is unresolved. Supply reviewed ancestry evidence.")
      if (catalog_original) {
        if (is.null(build_descriptor)) stop("Supply GAlist with an installed build-check liftover map for original Catalog assets")
        map_dir <- .gact_liftover_dir(build_descriptor)
        map_info <- .gact_liftover_index(map_dir, build_descriptor)
      }
      if (source == "panukb" && is.null(picked$coverage)) {
        picked$coverage <- "genome_wide"
        picked$coverage_evidence <- "Pan-UKB documented genome-wide per-phenotype SNP release"
      }
      entry$accession <- picked$accession
      entry$coverage <- picked$coverage
      entry$coverage_evidence <- picked$coverage_evidence
      path <- .gact_verified_recipe_path(recipe_dir, picked$accession, picked$md5)
      stored <- .gact_read_verified_recipe(path, picked)
      specified <- quality_filters[[picked$accession]]
      profile <- .gact_panukb_catalog_profile(picked$source)
      if (original) profile <- .gact_panukb_original_profile(picked$ancestry)
      if (is.null(stored)) {
        prefix <- tempfile(fileext = ".tsv.gz")
        sample <- tryCatch({
          bytes <- .gact_fetch_gwas_prefix(picked$url, prefix, max_preview_bytes)
          entry$preview_bytes <- bytes
          .gact_cpp_gwas_preview(prefix, preview_rows, 0L, prefix = TRUE)
        }, finally = unlink(prefix))
        entry$preview_rows <- nrow(sample)
        if (nrow(sample) < preview_rows)
          stop("Byte limit reached before the requested number of complete rows")
        if (catalog_original) {
          profile <- list(source = picked$source, headers = names(sample), mapping = reviewed$mapping,
            effect_scale = reviewed$effect_scale, p_scale = reviewed$p_scale, verified = TRUE,
            evidence = reviewed$evidence)
        } else if (source == "catalog") profile <- .gact_catalog_preview_profile(sample, picked$source)
        standard <- all(unlist(profile$mapping) %in% names(sample)) &&
          (source == "catalog" ||
           !any(c("odds_ratio", "hazard_ratio", "neg_log_10_p_value") %in% names(sample)))
        known_panukb <- all(names(sample) %in% c(profile$headers, .gact_quality_columns(names(sample))))
        if (original) {
          eaf <- paste0("af_", picked$ancestry)
          if (picked$type == "quantitative" && eaf %in% names(sample))
            profile$mapping$eaf <- eaf
        }
        if (original || (source != "catalog" && standard && known_panukb)) {
          profile$headers <- names(sample)
        }
        recipe <- .gact_gwas_scan_recipe(picked, sample, bytes, profile, specified)
        entry$warnings <- paste(unlist(recipe$quality_warnings), collapse = " | ")
        if (original || catalog_original) {
          mapping <- unlist(recipe$mapping)
          keys <- c("chr", "pos", "nea", "ea")
          if (!all(unname(mapping[keys]) %in% names(sample))) stop("Preview lacks reviewed build-check columns")
          build_sample <- stats::setNames(sample[unname(mapping[keys])], .gact_liftover_stat_keys)
          recipe$build_check <- verifyGWASBuild(build_sample, map_dir)
          recipe$build_check$index_md5 <- map_info$md5
          if (picked$build == "GRCh37")
            recipe$liftover <- list(source_build = "GRCh37", build = "GRCh38",
                                    index_md5 = map_info$md5)
          if (!identical(recipe$build_check$build, picked$build))
            recipe$inspection_issues <- c(recipe$inspection_issues,
              paste("Preview does not verify the declared original build", picked$build))
        }
        if (length(recipe$inspection_issues)) {
          draft <- file.path(out_dir, sprintf("study_%05d.json", i))
          jsonlite::write_json(recipe, draft, auto_unbox = TRUE, pretty = TRUE,
                               na = "null", digits = NA)
          entry$recipe <- draft
          stop(paste(recipe$inspection_issues, collapse = " | "))
        }
        recipe$verified <- TRUE
        .gact_save_verified_recipe(recipe, path, picked)
      } else {
        if ((original || catalog_original) && (!identical(stored$build_check$build, picked$build) ||
                         !identical(stored$build_check$index_md5, map_info$md5)))
          stop("Saved recipe build check differs from the installed liftover index. Review the recipe")
        expected <- .gact_quality_filters(stored, specified)
        if (!.gact_same_quality_policy(stored$quality_filters, expected))
          stop("Saved recipe quality policy differs. Rescan into a new recipe directory for review")
        entry$warnings <- paste(.gact_quality_warnings(stored), collapse = " | ")
        entry$reused <- TRUE
        entry$preview_bytes <- 0L
        entry$preview_rows <- stored$inspection$preview_rows
        profile$headers <- unlist(stored$inspection$headers, use.names = FALSE)
        profile$mapping <- stored$mapping
        profile$effect_scale <- stored$effect_scale
        profile$p_scale <- stored$p_scale
      }
      entry$recipe <- path
      list(manifest = picked, format = profile)
    }, error = function(e) e)
    if (inherits(result, "error")) {
      if (inherits(result, "gact_coverage_review")) {
        entry$coverage <- result$coverage
        entry$coverage_evidence <- result$coverage_evidence
        if (result$coverage == "restricted") entry$status <- "excluded"
      }
      if (inherits(result, "gact_scan_excluded")) entry$status <- "excluded"
      if (inherits(result, "gact_catalog_asset_review")) {
        entry$availability <- result$availability
        if (!is.null(result$filename)) entry$filename <- result$filename
      }
      entry$issues <- conditionMessage(result)
      return(list(review = entry))
    }
    entry$status <- "ready"
    c(list(review = entry), result)
  })
}

.gact_verified_recipe_path <- function(directory, accession, md5) {
  md5 <- tolower(md5)
  if (!isTRUE(grepl("^[A-Z0-9][A-Z0-9._-]*$", accession)) ||
      !isTRUE(grepl("^[a-f0-9]{32}$", md5))) {
    stop("Supply a valid accession and the provider's MD5 checksum")
  }
  file.path(directory, paste0(accession, "-", md5, ".json"))
}

.gact_shared_panukb_inputs <- function(manifest) {
  result <- rep(FALSE, nrow(manifest))
  groups <- split(seq_len(nrow(manifest)), .gact_gwas_path_key(manifest$filename))
  for (rows in groups[lengths(groups) > 1L]) {
    selected <- manifest[rows, , drop = FALSE]
    if (!all(c("source", "ancestry") %in% names(selected))) next
    valid <- !anyNA(selected[c("url", "md5", "source", "ancestry")]) &&
      length(unique(tolower(selected$md5))) == 1L && length(unique(selected$url)) == 1L &&
      all(selected$ancestry %in% .gact_panukb_ancestries) && !anyDuplicated(selected$ancestry) &&
      all(selected$source == paste("Pan-UK Biobank original", selected$ancestry))
    if (valid) result[rows] <- TRUE
  }
  result
}

.gact_read_verified_recipe <- function(path, study) {
  if (!file.exists(path)) return(NULL)
  recipe <- jsonlite::read_json(path)
  if (!isTRUE(recipe$verified)) return(NULL)
  if (!identical(recipe$accession, toupper(study$accession)) ||
      !identical(recipe$input_md5, tolower(study$md5)) ||
      !identical(recipe$input_url, study$url) ||
      !isTRUE(recipe$inspection$profile_reused) || !isTRUE(recipe$validation$ok) ||
      length(recipe$inspection_issues)) {
    stop("Stored verified recipe does not match the input or validation: ", basename(path))
  }
  if (!is.null(study$acn)) recipe <- .gact_study_design(recipe)
  fields <- intersect(c("filename", "cohort_evidence", .gact_design_fields, .gact_gwas_metadata_fields), names(study))
  same <- vapply(fields, function(field) {
    value <- study[[field]]
    if (is.na(value)) return(TRUE)
    if (field %in% c("n", "ncase", "ncontrol", "study_n_total", "study_n_case", "study_n_control", "n_cohorts")) {
      saved <- suppressWarnings(as.numeric(recipe[[field]]))
      expected <- suppressWarnings(as.numeric(value))
      return(length(saved) == 1L && is.finite(saved) && is.finite(expected) && saved == expected)
    }
    identical(as.character(recipe[[field]]), as.character(value))
  }, logical(1))
  if (!all(same)) stop("Stored verified recipe metadata changed: ", paste(fields[!same], collapse = ", "))
  if (!all(unlist(recipe$mapping) %in% unlist(recipe$inspection$headers)))
    stop("Stored recipe mapping differs from its preview header")
  .gact_cpp_gwas_mapping(recipe)
  recipe
}

.gact_save_verified_recipe <- function(recipe, path, study) {
  key <- substr(as.character(openssl::sha256(basename(path))), 1L, 16L)
  lock <- file.path(dirname(path), paste0(".recipe-", key))
  if (!dir.create(lock, showWarnings = FALSE)) stop("Cannot lock recipe: ", basename(path))
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  if (file.exists(path)) {
    saved <- .gact_read_verified_recipe(path, study)
    if (is.null(saved) || !identical(saved$mapping, recipe$mapping) ||
        !.gact_same_quality_policy(saved$quality_filters, recipe$quality_filters) ||
        !identical(unlist(saved$inspection$headers), recipe$inspection$headers)) {
      stop("Existing recipe differs from the verified preview: ", basename(path))
    }
    return(invisible(path))
  }
  staged <- file.path(lock, "recipe.json")
  jsonlite::write_json(recipe, staged, auto_unbox = TRUE, pretty = TRUE, na = "null", digits = NA)
  .publish_gwas_import_file(staged, path)
  invisible(path)
}

.gact_panukb_scan_match <- function(row, candidates, analysis, alternatives) {
  matches <- lapply(seq_len(nrow(candidates)), function(i) {
    tryCatch(.gact_panukb_catalog_row(row, candidates$accession[i], analysis, metadata_dir = NULL,
                                    catalog_label = candidates$label[i], alternatives = alternatives),
      gact_panukb_mismatch = function(e) e)
  })
  matched <- !vapply(matches, inherits, logical(1), "gact_panukb_mismatch")
  if (!any(matched)) {
    detail <- if (length(matches)) paste(unique(vapply(matches, conditionMessage, "")), collapse = " | ")
    stop("No verified Catalog match", if (length(detail)) paste0(": ", detail))
  }
  if (sum(matched) > 1L)
    stop("Multiple verified Catalog matches: ", paste(candidates$accession[matched], collapse = ", "))
  matches[[which(matched)]]
}

.gact_gwas_scan_recipe <- function(study, sample, bytes, profile, filters = NULL) {
  recipe <- as.list(study)
  recipe$input_md5 <- study$md5
  recipe$input_url <- study$url
  reused <- identical(names(sample), profile$headers)
  recipe$inspection <- list(headers = names(sample), preview_rows = nrow(sample),
    preview_bytes = bytes, remote = TRUE, skip = 0L, profile_reused = reused,
    evidence = if (reused) profile$evidence else NULL,
    unmapped_columns = if (reused) setdiff(names(sample), unlist(profile$mapping)) else NULL)
  recipe$quality_filters <- .gact_quality_filters(recipe, filters)
  recipe$quality_warnings <- as.list(.gact_quality_warnings(recipe))
  if (reused) {
    recipe$mapping <- profile$mapping
    recipe$effect_scale <- profile$effect_scale
    recipe$p_scale <- profile$p_scale
    passed <- .gact_quality_preview(sample, recipe$quality_filters)
    recipe$validation <- validateStatSchema(normalizeStatSchema(passed, recipe$mapping,
      effect_scale = recipe$effect_scale, p_scale = recipe$p_scale))
    recipe$inspection_issues <- c(profile$issues, recipe$validation$errors)
    if (!length(recipe$inspection_issues)) {
      recipe$inspection_issues <- tryCatch({
        .gact_cpp_gwas_mapping(recipe)
        character()
      }, error = conditionMessage)
    }
  } else {
    guesses <- detectStatSchema(sample, sample_n = NULL)
    recipe$mapping <- as.list(guesses$mapping)
    recipe$inspection_issues <- c("Unexpected Catalog header. Review the inferred mapping", guesses$warnings)
  }
  recipe
}

.gact_panukb_catalog_studies <- function() {
  base <- "https://www.ebi.ac.uk/gwas/api/v2/publications/40968291/studies"
  pages <- list()
  repeat {
    page <- length(pages)
    response <- curl::curl_fetch_memory(paste0(base, "?size=500&page=", page),
      handle = curl::new_handle(timeout = 45))
    if (response$status_code != 200L) stop("Could not read the Pan-UKB Catalog study listing")
    data <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
    studies <- data[["_embedded"]]$studies
    if (!is.list(studies) || !length(studies) || !isTRUE(data$page$number == page) ||
        !isTRUE(data$page$totalPages > page)) stop("Unexpected Catalog pagination")
    pages[[page + 1L]] <- studies
    if (page + 1L == data$page$totalPages) break
  }
  unlist(pages, recursive = FALSE, use.names = FALSE)
}

.gact_panukb_index_catalog <- function(studies) {
  studies <- Filter(function(study) isTRUE(grepl("^GCST[0-9]{8}$", study$accessionId)) &&
    isTRUE(grepl("^https?://", study$summaryStatistics)), studies)
  records <- data.frame(
    accession = vapply(studies, `[[`, character(1), "accessionId"),
    label = vapply(studies, function(study) study$reportedTrait %||% "", character(1)),
    ancestry = vapply(studies, function(study) {
      groups <- unlist(study$discoverySampleAncestry, use.names = FALSE)
      if (!length(groups) || any(!grepl("^[0-9,]+ ", groups))) return(NA_character_)
      groups <- sub("^[0-9,]+ ", "", groups)
      pops <- vapply(groups, function(group) tryCatch(
        .gact_panukb_pop_code(list(sample_ancestry_category = group)),
        error = function(e) NA_character_), character(1))
      if (anyNA(pops)) return(NA_character_)
      if (length(unique(pops)) == 1L) pops[1L] else "Mixed"
    }, character(1))
  )
  keys <- c(paste0("label:", .gact_panukb_trait_key(records$label)),
            .gact_panukb_catalog_code(records$label))
  list(records = records, index = split(rep(seq_len(nrow(records)), 2L), keys))
}

.gact_panukb_index_phenotypes <- function(phenotype) {
  labels <- paste0("label:", .gact_panukb_trait_key(phenotype$description))
  codes <- .gact_panukb_provider_code(phenotype$trait_type %||% rep(NA_character_, nrow(phenotype)),
                                     phenotype$phenocode %||% rep(NA_character_, nrow(phenotype)))
  keys <- c(paste(labels, phenotype$pheno_sex),
            ifelse(is.na(codes), NA_character_, paste(codes, phenotype$pheno_sex)))
  split(rep(seq_len(nrow(phenotype)), 2L), keys)
}

.gact_panukb_candidates <- function(row, catalog, analysis) {
  indices <- unique(unlist(catalog$index[.gact_panukb_keys(row)], use.names = FALSE))
  records <- catalog$records[indices, , drop = FALSE]
  keep <- vapply(records$label, function(label)
    .gact_panukb_trait_score(row, label) > 0L, logical(1))
  keep <- keep & (is.na(records$ancestry) | records$ancestry == analysis)
  records <- records[keep, , drop = FALSE]
  records[!duplicated(records$accession), , drop = FALSE]
}

.gact_fetch_gwas_prefix <- function(url, path, max_bytes) {
  connection <- file(path, "wb")
  on.exit(close(connection), add = TRUE)
  count <- 0
  magic <- raw()
  receive <- function(chunk) {
    count <<- count + length(chunk)
    if (count > max_bytes) stop("Catalog server exceeded the preview byte limit")
    if (length(magic) < 2L) magic <<- head(c(magic, chunk), 2L)
    writeBin(chunk, connection)
    invisible(NULL)
  }
  handle <- curl::new_handle(range = sprintf("0-%d", as.integer(max_bytes) - 1L),
                             connecttimeout = 20, timeout = 45)
  response <- curl::curl_fetch_stream(url, receive, handle = handle)
  headers <- strsplit(rawToChar(response$headers), "\r?\n")[[1L]]
  range <- grep("^content-range:[[:space:]]*bytes 0-[0-9]+/[0-9]+$", trimws(headers),
                ignore.case = TRUE, value = TRUE)
  if (response$status_code != 206L || length(range) != 1L || !count ||
      as.numeric(sub("^.* 0-([0-9]+)/.*$", "\\1", range)) + 1 != count) {
    stop("Catalog server did not return a valid bounded byte range")
  }
  if (!identical(magic, as.raw(c(31L, 139L)))) stop("Catalog preview is not gzip data")
  count
}

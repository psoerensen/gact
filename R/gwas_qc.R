#' @title Map and align summary statistics to a GACT marker reference
#'
#' @description Maps chromosome-position-allele keys to the database, removes duplicate markers, aligns effect alleles and filters allele-frequency differences.
#'
#' @param GAlist GACT database list containing directory paths, study metadata and mappings.
#' @param stat Ordinary data frame with chr, pos, ea, nea and p columns; b is used when alleles are flipped. Optional eaf, seb and n columns supply frequencies, standard errors and sample sizes.
#' @param excludeMAFDIFF Maximum absolute difference between reported and reference effect-allele frequency.
#' @param excludeMAF,excludeINFO,excludeCGAT,excludeINDEL,excludeDUPS,excludeMHC,excludeMISS,excludeHWE Legacy compatibility arguments, currently unused.
#' @param return_metrics Attach the QC summary as the `qc_metrics` attribute.
#' @param strand Input allele strand. Use `"forward"` only for documented
#'   forward-strand input on the catalog build. The default `"unknown"`
#'   drops strand-ambiguous A/T and C/G SNPs.
#'
#' @details Matches either allele order against the marker catalog and keeps
#'   uniquely matched allele pairs. Unsplit allele lists and shared rsIDs are
#'   dropped. Duplicate estimates are compared after alignment, rounding EAF
#'   to 12 decimal places for that comparison. Conflicting groups are dropped.
#'   An absent study EAF column remains missing. Output follows catalog
#'   order. The summary counts each dropped row once and counts flips only
#'   among retained rows.
#'
#' @return Aligned, filtered data frame with marker IDs and optional qc_metrics.
#' @export
qcStatDB <- function(GAlist = NULL,
                     stat = NULL,
                     excludeMAF = 0.01,
                     excludeMAFDIFF = 0.05,
                     excludeINFO = 0.8,
                     excludeCGAT = TRUE,
                     excludeINDEL = TRUE,
                     excludeDUPS = TRUE,
                     excludeMHC = FALSE,
                     excludeMISS = 0.05,
                     excludeHWE = 1e-12,
                     return_metrics = TRUE,
                     strand = c("unknown", "forward")) {
 strand <- match.arg(strand)
 if (!is.data.frame(stat)) stop("stat must be a data.frame")
 stat <- as.data.frame(stat)
 required <- c("chr", "pos", "ea", "nea", "p")
 missing <- setdiff(required, names(stat))
 if (length(missing)) stop("Missing required columns: ", paste(missing, collapse = ", "))

 cpra <- data.table::fread(
  file.path(GAlist$dirs["marker"], "cpra.txt.gz"),
  header = FALSE
 )[[1]]
 if (identical(cpra[1L], "cpra")) cpra <- cpra[-1L]
 catalog <- data.table::fread(
  file.path(GAlist$dirs["marker"], "markers.txt.gz"),
  select = c("rsids", "ea", "nea", "eaf"),
  data.table = FALSE
 )
 if (length(cpra) != nrow(catalog) ||
     !identical(as.character(GAlist$rsids), as.character(catalog$rsids))) {
  stop("The marker catalog and GAlist are out of sync.")
 }

 # Give each rejected row its first reason, in processing order.
 n_input <- nrow(stat)
 drop <- rep.int("", n_input)
 drop[!complete.cases(stat[required])] <- "missing_required"
 ea <- toupper(stat$ea)
 nea <- toupper(stat$nea)
 unsplit <- grepl(",", ea, fixed = TRUE) | grepl(",", nea, fixed = TRUE)
 drop[drop == "" & unsplit] <- "unsplit_multiallelic"
 if (strand == "unknown") {
  palindromic <- paste0(ea, nea) %in% c("AT", "TA", "CG", "GC") &
   nchar(ea) == 1L & nchar(nea) == 1L
  drop[drop == "" & palindromic] <- "unresolved_strand"
 }

 rows <- which(drop == "")
 key <- paste(stat$chr[rows], stat$pos[rows], ea[rows], nea[rows], sep = "_")
 swapped_key <- paste(stat$chr[rows], stat$pos[rows], nea[rows], ea[rows], sep = "_")
 direct_match <- match(key, cpra)
 swapped_match <- match(swapped_key, cpra)
 target <- pmin(direct_match, swapped_match, na.rm = TRUE)
 repeated_keys <- cpra[duplicated(cpra)]
 ambiguous <- (!is.na(direct_match) & !is.na(swapped_match)) |
  key %in% repeated_keys | swapped_key %in% repeated_keys
 drop[rows[is.na(target)]] <- "unmatched"
 drop[rows[ambiguous]] <- "ambiguous_catalog_match"

 repeated_ids <- catalog$rsids[duplicated(catalog$rsids)]
 shared_id <- catalog$rsids[target] %in% repeated_ids
 drop[rows[drop[rows] == "" & shared_id]] <- "shared_catalog_rsid"
 mapped <- drop[rows] == ""
 rows <- rows[mapped]
 target <- target[mapped]
 flipped <- !is.na(swapped_match[mapped])
 stat <- stat[rows, , drop = FALSE]
 marker <- catalog[target, , drop = FALSE]
 stat$p <- as.numeric(stat$p)
 stat$p[stat$p == 0] <- .Machine$double.xmin

 stat$marker <- stat$rsids <- marker$rsids
 stat$ea <- marker$ea
 stat$nea <- marker$nea
 for (field in intersect(c("b", "z", "z_score"), names(stat))) {
  stat[[field]][flipped] <- -as.numeric(stat[[field]][flipped])
 }
 if (!("eaf" %in% names(stat))) {
  stat$eaf <- rep(NA_real_, nrow(stat))
 } else {
  stat$eaf[flipped] <- 1 - stat$eaf[flipped]
 }

 duplicate_rows <- which(duplicated(target) | duplicated(target, fromLast = TRUE))
 if (length(duplicate_rows)) {
  fields <- intersect(c("rsids", "b", "z", "z_score", "seb", "p", "eaf", "n", "ncase",
                         "ncontrol", "info"), names(stat))
  estimates <- stat[duplicate_rows, fields, drop = FALSE]
  estimates$eaf <- round(estimates$eaf, 12L)
  distinct_ids <- unique(estimates)$rsids
  conflicting <- stat$rsids[duplicate_rows] %in% distinct_ids[duplicated(distinct_ids)]
  drop[rows[duplicate_rows[conflicting]]] <- "conflicting_duplicate"

  # Prefer an already aligned copy, then sort its fields to break ties.
  copies <- duplicate_rows[!conflicting]
  fields <- lapply(stat[copies, , drop = FALSE], function(x) {
   if (is.list(x)) as.character(x) else x
  })
  copies <- copies[do.call(order, c(list(flipped[copies]), unname(fields), list(method = "radix")))]
  drop[rows[copies[duplicated(target[copies])]]] <- "redundant_duplicate"
 }

 maf_diff <- abs(marker$eaf - stat$eaf)
 drop[rows[drop[rows] == "" & !is.na(maf_diff) & maf_diff > excludeMAFDIFF]] <- "eaf_mismatch"
 keep <- which(drop[rows] == "")
 keep <- keep[order(target[keep])]
 stat <- stat[keep, , drop = FALSE]
 rownames(stat) <- stat$rsids

 reasons <- c("missing_required", "unsplit_multiallelic", "unresolved_strand", "unmatched",
              "ambiguous_catalog_match", "shared_catalog_rsid", "conflicting_duplicate",
              "redundant_duplicate", "eaf_mismatch")
 counts <- setNames(tabulate(match(drop, reasons), length(reasons)), reasons)
 metrics <- list(
  strand = strand,
  n_input = n_input,
  n_mapped = length(rows),
  n_final = nrow(stat),
  n_dropped = sum(counts),
  n_flipped = sum(flipped[keep]),
  n_removed_maf = unname(counts["eaf_mismatch"]),
  dropped_by_reason = as.list(counts)
 )
 message("GWAS QC: ", metrics$n_final, " of ", n_input, " rows retained, ",
         metrics$n_dropped, " dropped, ", metrics$n_flipped, " retained rows flipped.")
 if (return_metrics) {
  attr(stat, "qc_metrics") <- metrics
 }
 stat
}



#' @export
#'
#' @title Suggest summary-statistic columns using legacy heuristics
#'
#' @description Inspects column classes, cardinalities and numeric ranges to suggest column names.
#'
#' @param stat Data frame of summary-statistic columns.
#'
#' @details The heuristics are intended for inspection and may fail on inputs without the expected column types. They do not validate or normalize a schema; use detectStatSchema(), normalizeStatSchema() and validateStatSchema() for the current ingestion workflow.
#'
#' @return Character vector of candidate column names; the vector is not a named schema mapping.
#' @export
columnStatDB <- function(stat=NULL) {
 col_names <- colnames(stat)
 types <- sapply(stat,class)
 isInteger <- types=="integer"
 isNumeric <- types=="numeric"
 isCharacter <- types=="character"
 isChr <- isPos <- isMarker <- NULL

 if(any(isInteger)) {
  nlevs <- sapply(stat[,isInteger],function(x){length(unique(x))})
  maxVal <- sapply(stat[,isInteger],function(x){max(unique(x))})
  isChr <- col_names[isInteger][22 <= nlevs & nlevs <= 24]
  isPos <- col_names[isInteger][maxVal>100000000]
 }
 if(any(isCharacter)) {
  nlevs <- sapply(stat[,isCharacter],function(x){length(unique(x))})
  if(is.null(isChr)) isChr <- col_names[isCharacter][22 <= nlevs & nlevs <= 24]
  #isAllele <- col_names[isCharacter][nlevs<5]
  isAllele <- sapply(stat[,isCharacter],function(x){sum(c("A","T","C","G")%in%toupper(unique(x)))==4})
  isAllele <- col_names[isCharacter][isAllele]
  if(length(isAllele)==1) isEA <- isNEA <- isAllele
  if(length(isAllele)==2) {
   isEA <- isAllele[1]
   isNEA <- isAllele[2]
  }
  isMarker <- col_names[isCharacter][nlevs>10000]
 }
 if(any(isNumeric)) {
  minVal <- sapply(stat[,isNumeric],min, na.rm=TRUE)
  maxVal <- sapply(stat[,isNumeric],max, na.rm=TRUE)
  meanVal <- sapply(stat[,isNumeric],mean, na.rm=TRUE)
  medianVal <- sapply(stat[,isNumeric],median, na.rm=TRUE)
  isB <- col_names[isNumeric][minVal<0]
  isSEB <- col_names[isNumeric][0<minVal & maxVal<0.2]
  isP <- col_names[isNumeric][meanVal>0 & minVal<0.00001 & meanVal<0.4]
  isN <- col_names[isNumeric][minVal>1000]
  isNca <- isN[1]
  isNco <- isN[1]
  isN <- isN[1]
  if(max(maxVal)>100000000) isPos <- col_names[isNumeric][maxVal>100000000 && minVal>0]
  isEAF <- col_names[isNumeric][0<=minVal & maxVal<1 & medianVal>0.1 & medianVal<0.7]
  if(length(isEAF)==0) isEAF <- "Unknown"
  isInfo <- col_names[isNumeric][0.3<minVal & maxVal<=1 & medianVal>0.7]
  if(length(isInfo)==0) isInfo <- "Unknown"
 }
 best_guess <- c(isMarker,isChr,isPos, isEA, isNEA, isEAF,
                 isB, isSEB, isP, isN, isNca, isNco, isInfo)
 #names(best_guess) <- c("marker","chr","pos","ea","nea","eaf",
 #                      "b","seb","p","n","ncase","ncontrols","info")
 best_guess <- as.character(na.omit(best_guess))
 best_guess
}

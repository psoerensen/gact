#' Build all or selected GACT set modules
#'
#' @description
#' Creates and updates Ensembl, gene–marker, functional, drug, disease,
#' regulatory, and marker-level mapping sets.
#' Coordinate mappings use the assembly recorded in GAlist and the marker
#' catalog in that release. Supply Ensembl GTF release 87 for GRCh37 or 109
#' for GRCh38 and the corresponding regulatory GFF in the ensembl directory.
#'
#' You can selectively build specific modules by providing `what`, e.g.:
#' ```
#' createSetsDB(GAlist, what = c("ensembl", "gene", "disease"))
#' ```
#'
#' @param GAlist GACT database list (from [createDB()])
#' @param what Character vector of modules to build. Options:
#'   `"ensembl"`, `"gene"`, `"functional"`, `"drug"`, `"disease"`,
#'   `"regulatory"`, `"marker"`. Defaults to all modules.
#' @param upstream Upstream distance (kb) for gene boundaries (default: 35)
#' @param downstream Downstream distance (kb) for gene boundaries (default: 10)
#' @param min_combined_score Minimum combined score for STRING/STITCH (default: 900)
#' @param min_interactions Minimum number of members per interaction set (default: 5)
#' @param overwrite Logical; if TRUE, rebuilds existing outputs
#' @return Updated GAlist with all relevant mappings
#' @export
createSetsDB <- function(GAlist,
                         what = c("ensembl", "gene", "functional",
                                  "drug", "disease", "regulatory", "marker"),
                         upstream = 35, downstream = 10,
                         min_combined_score = 900, min_interactions = 5,
                         overwrite = FALSE) {
 .check_shared(GAlist)

 message("\U0001f9f1 Building GACT sets for: ", paste(what, collapse = ", "))

 #------------------------------------------------------------
 # Normalize directories
 #------------------------------------------------------------
 for (nm in names(GAlist$dirs))
  GAlist$dirs[[nm]] <- normalizePath(GAlist$dirs[[nm]], winslash = "/", mustWork = FALSE)

 # Helper for checking required files
 check_files <- function(files, label) {
  missing <- files[!file.exists(files)]
  if (length(missing) > 0) {
   message("\u26a0\ufe0f Skipping ", label, " \u2014 missing files:\n  ", paste(basename(missing), collapse = "\n  "))
   return(FALSE)
  }
  TRUE
 }

 #------------------------------------------------------------
 # Selective modular building
 #------------------------------------------------------------

 # ENSEMBL
 if ("ensembl" %in% what) {
  if (check_files(.gact_set_input(GAlist, "entrez"), "Ensembl"))
   GAlist <- safe_call(createEnsemblMaps, GAlist=GAlist, overwrite=overwrite)
 }

 # GENE
 if ("gene" %in% what) {
  gtf <- .gact_set_input(GAlist, "gtf")
  marker_file <- file.path(GAlist$dirs["marker"], "markers.txt.gz")
  if (check_files(c(gtf, marker_file), "Gene\u2013marker sets"))
   GAlist <- createGeneMarkerSets(GAlist=GAlist, upstream=upstream,
                       downstream=downstream, overwrite=overwrite)
 }

 if ("functional" %in% what)
  GAlist <- createFunctionalSets(GAlist, min_combined_score, min_interactions, overwrite)

 if ("string" %in% what)
  GAlist <- safe_call(createStringSets, GAlist=GAlist, min_combined_score=min_combined_score,
                      min_interactions=min_interactions, overwrite=overwrite)

 if ("stitch" %in% what)
  GAlist <- safe_call(createStitchSets, GAlist=GAlist, min_combined_score=min_combined_score,
                      min_interactions=min_interactions, overwrite=overwrite)

 # DRUG
 if ("drug" %in% what) {
  dgi_dir <- GAlist$dirs["drugdb"]
  if (check_files(file.path(dgi_dir, "interactions.tsv"), "Drug sets"))
   GAlist <- safe_call(createDrugSets, GAlist=GAlist, overwrite=overwrite)
 }

 # DISEASE
 if ("disease" %in% what) {
  disease_dir <- GAlist$dirs["diseases"]
  files <- list.files(disease_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE)
  if (length(files) > 0)
   GAlist <- safe_call(createDiseaseSets, GAlist=GAlist, overwrite=overwrite)
  else
   message("\u26a0\ufe0f Skipping Disease sets \u2014 no DISEASES files found.")
 }

 # REGULATORY
 if ("regulatory" %in% what) {
  if (check_files(.gact_set_input(GAlist, "gff"), "Regulatory sets"))
   GAlist <- createRegulatorySets(GAlist, overwrite=overwrite)
 }

 # MARKER
 if ("marker" %in% what) {
  gsets_dir <- GAlist$dirs["gsets"]
  if (check_files(file.path(gsets_dir, "ensg2rsids.rds"), "Marker sets"))
   GAlist <- createMarkerSetsDB(GAlist, what=c("GO", "reactome", "string", "stitch", "drug"),
                                overwrite=overwrite)
 }

 if ("gwas" %in% what) {
  if (check_files(file.path(GAlist$dirs["gwascatalog"], "gwas-catalog-associations_ontology-annotated.tsv"), "GWAS Catalog"))
   GAlist <- safe_call(createGWASSets, GAlist=GAlist, overwrite=overwrite)
 }

 if ("pubmed" %in% what) {
  if (check_files(file.path(GAlist$dirs["gsets"], "gene2pubmed.gz"), "PubMed"))
   GAlist <- safe_call(createPubMedSets, GAlist=GAlist, overwrite=overwrite)
 }

 if ("gene_annotation" %in% what) {
  if (check_files(file.path(GAlist$dirs["gsets"], "ensg2rsids.rds"), "Gene annotation"))
   GAlist <- safe_call(createGeneAnnotationSets, GAlist=GAlist, overwrite=overwrite)
 }

 #------------------------------------------------------------
 # Metadata update (non-destructive)
 #------------------------------------------------------------
 if (is.null(GAlist$sets_metadata)) GAlist$sets_metadata <- list()
 GAlist$sets_metadata$created <- Sys.time()
 GAlist$sets_metadata$upstream <- upstream
 GAlist$sets_metadata$downstream <- downstream
 GAlist$sets_metadata$min_combined_score <- min_combined_score
 GAlist$sets_metadata$modules <- unique(GAlist$sets_metadata$modules)

 message("\u2705 GACT set construction completed successfully.")
 return(GAlist)
}



safe_call <- function(fun, ...) {
 args <- list(...)
 formals_names <- names(formals(fun))
 fun_name <- deparse(substitute(fun))

 # Always keep first positional argument (usually GAlist)
 first_arg <- if (length(args) > 0 && is.null(names(args)[1])) list(args[[1]]) else list()

 # Keep named arguments that match the function’s formals
 named_args <- args[names(args) %in% formals_names]

 # Combine them
 all_args <- c(first_arg, named_args)

 start_time <- Sys.time()
 result <- tryCatch(
  do.call(fun, all_args),
  error = function(e) {
   warning("\u274c ", fun_name, " failed: ", e$message)
   if (length(args) > 0) return(args[[1]]) else return(NULL)
  }
 )
 end_time <- Sys.time()

 message("\u23f1 ", fun_name, " completed in ",
         round(difftime(end_time, start_time, units = "secs"), 2), " sec")
 return(result)
}



.gact_set_build <- function(GAlist, build = NULL) {
 build <- .gact_catalog_build(GAlist, build)
 if (!length(build))
  stop("Expected one consistent GRCh37 or GRCh38 assembly in GAlist.")
 build
}

.gact_set_input <- function(GAlist, type, build = NULL) {
 dir <- GAlist$dirs[["ensembl"]]
 if (type == "entrez") {
  # The release-109 stable-ID crosswalk is shared by both builds.
  name <- "GRCh38.109.entrez.tsv.gz"
  candidates <- c(name, paste0("Homo_sapiens.", name))
 } else {
  build <- .gact_set_build(GAlist, build)
  if (type == "gtf") {
   release <- if (build == "GRCh37") "87" else "109"
   name <- paste(build, release, "gtf.gz", sep = ".")
   candidates <- c(name, paste0("Homo_sapiens.", name))
  } else {
   stem <- paste0(build, ".Regulatory_Build.regulatory_features")
   date <- if (build == "GRCh37") "20201218" else "20221007"
   candidates <- c(paste0(stem, ".gff.gz"), paste("homo_sapiens", stem, date, "gff.gz", sep="."))
  }
 }
 paths <- file.path(dir, candidates)
 present <- paths[file.exists(paths)]
 if (length(present)) present[1L] else paths[1L]
}

.gact_read_set_intervals <- function(path, build) {
 con <- gzfile(path, "rt")
 on.exit(close(con))
 skip <- 0L
 repeat {
  line <- readLines(con, n = 1L)
  if (!length(line) || !startsWith(line, "#")) break
  if (grepl("^#!genome-(build|version) ", line) && !grepl(build, line, fixed=TRUE))
   stop("Genome build in annotation header disagrees with GAlist: ", path)
  skip <- skip + 1L
 }
 data.table::fread(path, sep="\t", header=FALSE, skip=skip, quote="",
                   col.names=c("chr","source","type","start","end","score","strand","phase","attributes"))
}

createEnsemblMaps <- function(GAlist, overwrite = FALSE) {
 file <- .gact_set_input(GAlist, "entrez")
 if (!file.exists(file)) stop("Missing Ensembl annotation file: ", file)

 outfiles <- file.path(GAlist$dirs["gsets"], c(
  "eg2ensg.rds", "eg2ensp.rds", "eg2enst.rds",
  "ensg2eg.rds", "ensg2ensp.rds", "ensg2enst.rds",
  "ensp2eg.rds", "ensp2ensg.rds", "ensp2enst.rds"
 ))

 if (!overwrite && all(file.exists(outfiles))) {
  message("\u2705 Ensembl maps already exist \u2014 skipping.")
  return(GAlist)
 }

 message("\U0001f4d6 Reading Ensembl annotation")
 ensembl <- data.table::fread(file, data.table = FALSE)
 ensembl <- subset(ensembl, protein_stable_id != "-")
 ensembl$xref <- tolower(ensembl$xref)

 mappings <- .gact_ensembl_maps(ensembl)
 for (name in names(mappings)) GAlist$map[[name]] <- mappings[[name]]

 for (nm in names(GAlist$map)) {
  saveRDS(GAlist$map[[nm]], file.path(GAlist$dirs["gsets"], paste0(nm, ".rds")))
 }

 message("\u2705 Ensembl mappings created (", nrow(ensembl), " entries)")
 return(GAlist)
}

.gact_ensembl_maps <- function(ensembl) {
 maps <- list()
 # Create mappings
 maps$eg2ensg  <- split(ensembl$gene_stable_id,  ensembl$xref)
 maps$eg2ensp  <- split(ensembl$protein_stable_id, ensembl$xref)
 maps$eg2enst  <- split(ensembl$transcript_stable_id, ensembl$xref)

 maps$ensp2eg  <- split(ensembl$xref, ensembl$protein_stable_id)
 maps$ensp2ensg <- split(ensembl$gene_stable_id, ensembl$protein_stable_id)
 maps$ensp2enst <- split(ensembl$transcript_stable_id, ensembl$protein_stable_id)

 maps$ensg2eg  <- split(ensembl$xref, ensembl$gene_stable_id)
 maps$ensg2ensp <- split(ensembl$protein_stable_id, ensembl$gene_stable_id)
 maps$ensg2enst <- split(ensembl$transcript_stable_id, ensembl$gene_stable_id)

 maps
}

createGeneMarkerSets <- function(GAlist, upstream = 35, downstream = 10, overwrite = FALSE) {
  .check_shared(GAlist)

 outpath <- file.path(GAlist$dirs["gsets"], "ensg2rsids.rds")
 if (!overwrite && file.exists(outpath)) {
  message("\u2705 Gene\u2013marker sets already exist \u2014 skipping.")
  return(GAlist)
 }

 upstream <- upstream * 1000
 downstream <- downstream * 1000

 gtf <- .gact_set_input(GAlist, "gtf")
 if (!file.exists(gtf)) stop("Missing GTF file: ", gtf)

 message("\U0001f4d6 Reading gene annotation from: ", gtf)
 df <- .gact_read_set_intervals(gtf, .gact_set_build(GAlist))

 df <- df[df$type == "gene" & df$source == "ensembl_havana", ]
 df$gene_id <- sub('.*gene_id "([^"]+)";.*', '\\1', df$attributes)
 df$chr <- suppressWarnings(as.integer(df$chr))
 df <- subset(df, chr %in% 1:22)

 message("\U0001f4d6 Reading markers")
 markers <- data.table::fread(file.path(GAlist$dirs["marker"], "markers.txt.gz"),
                              select=c("chr", "pos", "rsids"))
 markers_dt <- data.table(chr = markers$chr, start = markers$pos, end = markers$pos, rsid = markers$rsids)

 genes_dt <- data.table(chr = df$chr,
                        start = pmax(1, df$start - upstream),
                        end = df$end + downstream,
                        gene_id = df$gene_id)

 data.table::setkey(markers_dt, chr, start, end)
 data.table::setkey(genes_dt, chr, start, end)

 message("\u2699\ufe0f Mapping markers to genes using foverlaps()...")
 overlaps <- data.table::foverlaps(markers_dt, genes_dt, nomatch = 0L)
 ensg2rsids <- split(overlaps$rsid, overlaps$gene_id)
 saveRDS(ensg2rsids, outpath)
 GAlist$sets_metadata$build <- .gact_set_build(GAlist)
 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "gene"))

 message("\u2705 Gene\u2013marker mapping done: ", length(ensg2rsids), " genes.")
 return(GAlist)
}

#' Create functional association sets (STRING, STITCH, Reactome)
#'
#' @param GAlist GACT database list
#' @param min_combined_score Minimum combined score to filter STRING/STITCH interactions
#' @param min_interactions Minimum number of members to keep each set
#' @param overwrite Logical; if TRUE, regenerate existing outputs
#'
#' @return Updated GAlist with functional sets saved in gsets directory
#' @export
createFunctionalSets <- function(GAlist,
                                 min_combined_score = 900,
                                 min_interactions = 5,
                                 overwrite = FALSE) {
  .check_shared(GAlist)

 dirs <- GAlist$dirs
 map <- GAlist$map

 message("\U0001f9ec Creating functional sets (STRING, STITCH, Reactome)")

 # Ensure directories are normalized
 dirs <- lapply(dirs, normalizePath, winslash = "/", mustWork = FALSE)

 # ------------------------------------------------------------
 # 1️⃣ STRING: protein–protein interactions → ENSG sets
 # ------------------------------------------------------------
 string_file <- file.path(dirs[["string"]], "9606.protein.links.v12.0.txt.gz")
 out_string  <- file.path(dirs[["gsets"]], "string2ensg.rds")

 if (!file.exists(string_file)) {
  warning("STRING data missing: ", string_file)
 } else if (!overwrite && file.exists(out_string)) {
  message("\u2705 STRING sets already exist \u2014 skipping.")
 } else {
  message("\U0001f4d6 Reading STRING interactions: ", basename(string_file))
  dt <- data.table::fread(string_file, data.table = TRUE)
  dt[, protein1 := sub("9606\\.", "", protein1)]
  dt[, protein2 := sub("9606\\.", "", protein2)]
  dt <- dt[combined_score >= min_combined_score]

  dt <- dt[protein2 %in% names(map$ensp2ensg)]
  sets <- split(dt$protein2, f = as.factor(dt$protein1))
  sets <- sets[sapply(sets, length) >= min_interactions]

  # Map proteins to genes
  sets <- lapply(sets, function(x) na.omit(unlist(map$ensp2ensg[x])))
  saveRDS(sets, out_string)
  message("\u2705 STRING sets saved: ", length(sets), " proteins.")
 }

 # ------------------------------------------------------------
 # 2️⃣ STITCH: protein–chemical interactions → ENSG sets
 # ------------------------------------------------------------
 stitch_file <- file.path(dirs[["stitch"]], "9606.protein_chemical.links.v5.0.tsv.gz")
 out_stitch  <- file.path(dirs[["gsets"]], "stitch2ensg.rds")

 if (!file.exists(stitch_file)) {
  warning("STITCH data missing: ", stitch_file)
 } else if (!overwrite && file.exists(out_stitch)) {
  message("\u2705 STITCH sets already exist \u2014 skipping.")
 } else {
  message("\U0001f4d6 Reading STITCH interactions: ", basename(stitch_file))
  dt <- data.table::fread(stitch_file, data.table = TRUE)
  dt[, protein := sub("9606\\.", "", protein)]
  dt <- dt[protein %in% names(map$ensp2ensg)]
  dt <- dt[combined_score >= min_combined_score]

  sets <- split(dt$protein, f = as.factor(dt$chemical))
  sets <- sets[sapply(sets, length) >= min_interactions]

  sets <- lapply(sets, function(x) na.omit(unlist(map$ensp2ensg[x])))
  saveRDS(sets, out_stitch)
  message("\u2705 STITCH sets saved: ", length(sets), " chemicals.")
 }

 # ------------------------------------------------------------
 # 3️⃣ Reactome: pathways → ENSG sets
 # ------------------------------------------------------------
 reac_map_file <- file.path(dirs[["reactome"]], "Ensembl2Reactome.txt")
 reac_name_file <- file.path(dirs[["reactome"]], "ReactomePathways.txt")
 out_reac2ensg <- file.path(dirs[["gsets"]], "reactome2ensg.rds")
 out_ensg2reac <- file.path(dirs[["gsets"]], "ensg2reactome.rds")
 out_reac2names <- file.path(dirs[["gsets"]], "reactome2names.rds")

 if (!file.exists(reac_map_file) || !file.exists(reac_name_file)) {
  warning("Reactome data missing: ", reac_map_file)
 } else if (!overwrite && all(file.exists(c(out_reac2ensg, out_ensg2reac, out_reac2names)))) {
  message("\u2705 Reactome sets already exist \u2014 skipping.")
 } else {
  message("\U0001f4d6 Reading Reactome mappings")

  maps <- .reactome_maps(reac_map_file,reac_name_file)
  saveRDS(maps$genes, out_reac2ensg)
  saveRDS(maps$reverse, out_ensg2reac)
  saveRDS(maps$labels, out_reac2names)
  message("\u2705 Reactome sets saved: ", length(maps$genes), " pathways.")
 }

 # ------------------------------------------------------------
 # Metadata and return
 # ------------------------------------------------------------
 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "functional"))
 GAlist
}


.reactome_maps <- function(reac_map_file,reac_name_file) {
  reactome <- data.table::fread(reac_map_file, data.table = FALSE, header = FALSE)
  reactome <- reactome[grep("R-HSA", reactome[[2]]), ,drop=FALSE]
  pathway <- data.table::fread(reac_name_file, data.table = FALSE, header = FALSE)
  pathway <- pathway[grep("R-HSA", pathway[[1]]), ,drop=FALSE]
  list(genes=split(reactome[[1]],reactome[[2]]),
       reverse=split(reactome[[2]],reactome[[1]]),
       labels=stats::setNames(pathway[[2]],pathway[[1]]))
}

#' Create drug–gene and ATC mapping sets
#'
#' @description
#' Builds mappings between drugs, genes, and ATC codes from DGIdb and WHO ATC data.
#' Integrates HGNC identifiers to Ensembl Gene IDs and produces consistent mapping
#' objects for downstream analyses.
#'
#' @param GAlist GACT database list (output of [createDB()])
#' @param overwrite Logical; if TRUE, recompute even if .rds outputs already exist
#' @return Updated GAlist with drug-related mapping objects added and saved in gsets/
#' @export
createDrugSets <- function(GAlist, overwrite = FALSE) {
  .check_shared(GAlist)

 dirs <- GAlist$dirs
 dirs <- lapply(dirs, normalizePath, winslash = "/", mustWork = FALSE)
 gsets_dir <- dirs[["gsets"]]
 drugdb_dir <- dirs[["drugdb"]]

 message("\U0001f48a Creating drug\u2013gene\u2013ATC mapping sets")

 #--------------------------------------------------
 # 1️⃣ Load DGIdb data
 #--------------------------------------------------
 dgi_files <- c("interactions.tsv", "genes.tsv", "drugs.tsv", "categories.tsv")
 dgi_paths <- file.path(drugdb_dir, dgi_files)
 if (!all(file.exists(dgi_paths))) {
  warning("DGIdb data missing: ", paste(dgi_files[!file.exists(dgi_paths)], collapse = ", "))
  return(GAlist)
 }

 message("\U0001f4d6 Reading DGIdb data")
 interactions <- data.table::fread(dgi_paths[1], quote = "\"", data.table = FALSE)
 genes_df <- data.table::fread(dgi_paths[2], quote = "\"", data.table = FALSE)
 drugs_df <- data.table::fread(dgi_paths[3], quote = "\"", data.table = FALSE)

 #--------------------------------------------------
 # 2️⃣ Load HGNC mapping (used to translate to ENSG)
 #--------------------------------------------------
 hgnc_url <- "https://ftp.ebi.ac.uk/pub/databases/genenames/out_of_date_hgnc/tsv/hgnc_complete_set.txt"
 message("\U0001f4d6 Reading HGNC annotation: ", basename(hgnc_url))
 #hgnc <- data.table::fread(hgnc_url, data.table = FALSE)
 hgnc <- tryCatch(
  data.table::fread(hgnc_url, data.table = FALSE),
  error = function(e) {
   warning("Failed to download HGNC mapping: ", e$message)
   return(NULL)
  }
 )
 if (is.null(hgnc)) return(GAlist)
 hgnc <- subset(hgnc, !is.na(ensembl_gene_id) & ensembl_gene_id != "")
 hgnc$hgnc_id <- tolower(hgnc$hgnc_id)
 hgnc2ensg <- setNames(hgnc$ensembl_gene_id, hgnc$hgnc_id)



 #--------------------------------------------------
 # 3️⃣ Build drug → gene mappings via HGNC
 #--------------------------------------------------
 message("\u2699\ufe0f Mapping DGIdb drugs to HGNC/Ensembl")
 interactions$gene_concept_id <- tolower(interactions$gene_concept_id)

 drug2hgnc <- split(interactions$gene_concept_id, f = as.factor(interactions$drug_name))
 drug2ensg <- lapply(drug2hgnc, function(x) unique(na.omit(hgnc2ensg[x])))
 drug2ensg <- drug2ensg[sapply(drug2ensg, length) > 0]

 out_drug2ensg <- file.path(gsets_dir, "drug2ensg.rds")
 if (overwrite || !file.exists(out_drug2ensg)) {
  saveRDS(drug2ensg, out_drug2ensg)
  message("\u2705 Saved drug2ensg (", length(drug2ensg), " drugs).")
 } else {
  message("\u2705 drug2ensg already exists \u2014 skipping.")
 }

 #--------------------------------------------------
 # 4️⃣ Reverse mapping (ensg → drug)
 #--------------------------------------------------
 ensg <- unlist(drug2ensg, use.names = FALSE)
 drugs <- rep(names(drug2ensg), times = sapply(drug2ensg, length))
 ensg2drug <- split(drugs, f = as.factor(ensg))
 out_ensg2drug <- file.path(gsets_dir, "ensg2drug.rds")
 if (overwrite || !file.exists(out_ensg2drug)) saveRDS(ensg2drug, out_ensg2drug)

 #--------------------------------------------------
 # 5️⃣ Attach ATC codes (WHO classification)
 #--------------------------------------------------
 atc_dir <- dirs[["drugdb"]]
 atc_file <- file.path(atc_dir, "atc.rds")
 if (!file.exists(atc_file)) {
  warning("ATC file missing: ", atc_file)
  return(GAlist)
 }


 message("\U0001f4d6 Reading ATC codes")
 atc <- readRDS(atc_file)
 targets_df <- data.frame(Drug = drugs, Target = ensg, stringsAsFactors = FALSE)
 targets_df$ATC <- "Unknown"
 has_atc <- match(tolower(targets_df$Drug), tolower(atc$name))
 targets_df$ATC[!is.na(has_atc)] <- as.character(atc$code[has_atc[!is.na(has_atc)]])

 out_targets <- file.path(gsets_dir, "targets.rds")
 if (overwrite || !file.exists(out_targets)) saveRDS(targets_df, out_targets)

 #--------------------------------------------------
 # 6️⃣ Derive ATC-level groupings (L1–L4)
 #--------------------------------------------------
 message("\u2699\ufe0f Creating ATC-level sets (L1\u2013L4)")
 known <- subset(targets_df, ATC != "Unknown")
 drug2atc <- setNames(known$ATC, known$Drug)
 saveRDS(drug2atc, file.path(gsets_dir, "drug2atc.rds"))

 # Helper: create sets for each ATC level
 make_atc_sets <- function(level) {
  atc_trunc <- substr(drug2atc, 1, level)
  split(names(atc_trunc), f = atc_trunc)
 }

 for (lvl in 1:4) {
  out <- file.path(gsets_dir, sprintf("atcSets%d.rds", lvl))
  if (overwrite || !file.exists(out))
   saveRDS(make_atc_sets(c(1,3,4,5)[lvl]), out)
 }

 #--------------------------------------------------
 # 7️⃣ Update metadata
 #--------------------------------------------------
 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "drug"))
 GAlist
}

#' Create disease–gene association sets
#'
#' @description
#' Processes JensenLab "DISEASES" files to build gene-level disease association sets.
#' Generates mappings between diseases, Ensembl proteins, and Ensembl genes.
#'
#' @param GAlist GACT database list (output of [createDB()])
#' @param overwrite Logical; if TRUE, rebuilds sets even if existing .rds files are present
#' @param min_score Optional numeric; filter associations by score column (if available)
#' @return Updated GAlist with disease mappings added to gsets/
#' @export
createDiseaseSets <- function(GAlist, overwrite = FALSE, min_score = NULL) {
  .check_shared(GAlist)

 dirs <- GAlist$dirs
 dirs <- lapply(dirs, normalizePath, winslash = "/", mustWork = FALSE)
 gsets_dir <- dirs[["gsets"]]
 disease_dir <- dirs[["diseases"]]

 message("\U0001f9ec Creating disease\u2013gene sets (JensenLab DISEASES)")

 #--------------------------------------------------
 # 1️⃣ Check available files
 #--------------------------------------------------
 patterns <- c(
  "human_disease_textmining_full.tsv.gz",
  "human_disease_textmining_filtered.tsv.gz",
  "human_disease_knowledge_full.tsv.gz",
  "human_disease_knowledge_filtered.tsv.gz",
  "human_disease_experiments_full.tsv.gz",
  "human_disease_experiments_filtered.tsv.gz",
  "human_disease_integrated_full.tsv.gz"
 )
 files <- file.path(disease_dir, patterns)
 existing <- files[file.exists(files)]

 if (length(existing) == 0L) {
  warning("No JensenLab disease files found in: ", disease_dir)
  return(GAlist)
 }

 message("\U0001f4c2 Found ", length(existing), " disease datasets.")

 #--------------------------------------------------
 # 2️⃣ Iterate over each file and build mappings
 #--------------------------------------------------
 ensp2ensg <- GAlist$map$ensp2ensg
 if (is.null(ensp2ensg)) stop("GAlist$map$ensp2ensg missing \u2014 run createEnsemblMaps() first.")

 for (file in existing) {
  base <- gsub(".tsv.gz", "", basename(file))
  out_ensp  <- file.path(gsets_dir, paste0("disease2ensp_", base, ".rds"))
  out_ensg  <- file.path(gsets_dir, paste0("disease2ensg_", base, ".rds"))
  out_ensg2 <- file.path(gsets_dir, paste0("ensg2disease_", base, ".rds"))

  if (!overwrite && all(file.exists(c(out_ensp, out_ensg, out_ensg2)))) {
   message("\u2705 Skipping existing disease set: ", base)
   next
  }

  message("\U0001f4d6 Reading: ", basename(file))
  df <- data.table::fread(file, data.table = FALSE)
  if (ncol(df) < 4) {
   warning("Unexpected format in: ", basename(file))
   next
  }

  # Optional filtering by score column
  if (!is.null(min_score) && "score" %in% tolower(names(df))) {
   score_col <- grep("score", names(df), ignore.case = TRUE, value = TRUE)[1]
   df <- subset(df, df[[score_col]] >= min_score)
  }

  # Filter for known Ensembl proteins
  df <- df[df[, 1] %in% names(ensp2ensg), ]
  colnames(df)[1:4] <- c("ensp", "taxid", "disease_id", "disease_name")

  #--------------------------------------------------
  # Disease → ENSP
  #--------------------------------------------------
  disease2ensp <- split(df$ensp, f = as.factor(df$disease_name))

  #--------------------------------------------------
  # Disease → ENSG (gene-level)
  #--------------------------------------------------
  message("\u2699\ufe0f Mapping proteins to genes")
  disease2ensg <- lapply(disease2ensp, function(x) unique(unlist(ensp2ensg[x])))
  disease2ensg <- disease2ensg[sapply(disease2ensg, length) > 0]

  #--------------------------------------------------
  # ENSG → disease
  #--------------------------------------------------
  ensg <- unlist(disease2ensg, use.names = FALSE)
  diseases <- rep(names(disease2ensg), times = sapply(disease2ensg, length))
  ensg2disease <- split(diseases, f = as.factor(ensg))

  #--------------------------------------------------
  # Save results
  #--------------------------------------------------
  saveRDS(disease2ensp, out_ensp)
  saveRDS(disease2ensg, out_ensg)
  saveRDS(ensg2disease, out_ensg2)
  message("\u2705 Saved mappings for ", basename(file), " (",
          length(disease2ensg), " diseases).")
 }

 #--------------------------------------------------
 # 3️⃣ Update metadata
 #--------------------------------------------------
 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "disease"))
 GAlist
}

createOMIMSets <- function(GAlist, overwrite = FALSE) {
  .check_shared(GAlist)
 file <- file.path(GAlist$dirs["omim"], "mim2gene.txt.gz")
 if (!file.exists(file)) return(GAlist)
 dt <- data.table::fread(file, data.table = FALSE)
 sets <- split(dt$Ensembl_Gene, f = dt$Phenotype)
 saveRDS(sets, file.path(GAlist$dirs["gsets"], "omim2ensg.rds"))
 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "omim"))
 GAlist
}

#' Create GWAS Catalog trait-to-marker sets
#'
#' @description
#' Builds SNP-level sets linking GWAS Catalog traits to rsIDs.
#' Requires the annotated GWAS Catalog TSV file.
#'
#' @param GAlist GACT database list
#' @param overwrite Logical; if TRUE, rebuild existing outputs
#' @return Updated GAlist with GWAS trait-level marker sets
#' @export
createGWASSets <- function(GAlist, overwrite = FALSE) {
  .check_shared(GAlist)

 gwas_dir <- normalizePath(GAlist$dirs[["gwascatalog"]], winslash = "/", mustWork = FALSE)
 gsets_dir <- normalizePath(GAlist$dirs[["gsets"]], winslash = "/", mustWork = FALSE)

 gwas_file <- file.path(gwas_dir, "gwas-catalog-associations_ontology-annotated.tsv")
 out_file  <- file.path(gsets_dir, "gwas2rsids.rds")

 message("\U0001f9e0 Creating GWAS Catalog trait-to-SNP sets")

 if (!file.exists(gwas_file)) {
  warning("Missing GWAS Catalog file: ", gwas_file)
  return(GAlist)
 }

 if (!overwrite && file.exists(out_file)) {
  message("\u2705 gwas2rsids.rds already exists \u2014 skipping.")
  return(GAlist)
 }

 message("\U0001f4d6 Reading GWAS Catalog associations")
 gwas <- data.table::fread(gwas_file, data.table = FALSE, quote = "")

 if (!("MAPPED_TRAIT" %in% names(gwas)) || !("SNPS" %in% names(gwas))) {
  stop("GWAS Catalog file does not contain expected columns: MAPPED_TRAIT, SNPS")
 }

 sets <- split(gwas$SNPS, f = gwas$MAPPED_TRAIT)
 sets <- lapply(sets, function(x) unique(na.omit(x)))

 saveRDS(sets, out_file)
 message("\u2705 Saved GWAS sets: ", length(sets), " traits.")

 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "gwas"))
 return(GAlist)
}

#' Create PubMed–gene mapping sets
#'
#' @description
#' Creates mappings between Entrez Gene IDs and PubMed IDs using NCBI gene2pubmed data.
#'
#' @param GAlist GACT database list
#' @param overwrite Logical; if TRUE, rebuild existing outputs
#' @return Updated GAlist with PubMed–gene association sets
#' @export
createPubMedSets <- function(GAlist, overwrite = FALSE) {
  .check_shared(GAlist)

 gsets_dir <- normalizePath(GAlist$dirs[["gsets"]], winslash = "/", mustWork = FALSE)
 pubmed_file <- file.path(gsets_dir, "gene2pubmed.gz")

 out_eg2pmid <- file.path(gsets_dir, "eg2pmid.rds")
 out_pmid2eg <- file.path(gsets_dir, "pmid2eg.rds")

 message("\U0001f4da Creating PubMed\u2013gene mappings")

 if (!file.exists(pubmed_file)) {
  warning("Missing gene2pubmed.gz file: ", pubmed_file)
  return(GAlist)
 }

 if (!overwrite && all(file.exists(c(out_eg2pmid, out_pmid2eg)))) {
  message("\u2705 PubMed sets already exist \u2014 skipping.")
  return(GAlist)
 }

 message("\U0001f4d6 Reading NCBI gene2pubmed file")
 pubmed <- data.table::fread(pubmed_file, data.table = FALSE)
 if (ncol(pubmed) < 3) stop("Unexpected gene2pubmed format.")

 pubmed <- subset(pubmed, pubmed[, 1] == 9606)  # keep human
 pubmed <- pubmed[, -1, drop = FALSE]
 colnames(pubmed) <- c("GeneID", "PubMed_ID")

 eg2pmid <- split(pubmed$PubMed_ID, f = as.factor(pubmed$GeneID))
 pmid2eg <- split(pubmed$GeneID, f = as.factor(pubmed$PubMed_ID))

 saveRDS(eg2pmid, out_eg2pmid)
 saveRDS(pmid2eg, out_pmid2eg)

 message("\u2705 Saved PubMed\u2013gene mappings (",
         length(eg2pmid), " Entrez genes, ",
         length(pmid2eg), " PubMed IDs).")

 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "pubmed"))
 return(GAlist)
}

#' Create gene coordinate annotation summary
#'
#' @description
#' Summarizes chromosomal positions (chr, start, end, length) for Ensembl gene sets.
#' Equivalent to `*_genesplus_annotation.rds` in the old pipeline.
#'
#' @param GAlist GACT database list
#' @param overwrite Logical; if TRUE, rebuild even if existing outputs are found
#' @return Updated GAlist with coordinate summary annotation
#' @export
createGeneAnnotationSets <- function(GAlist, overwrite = FALSE) {
  .check_shared(GAlist)

 gsets_dir <- normalizePath(GAlist$dirs[["gsets"]], winslash = "/", mustWork = FALSE)
 marker_file <- file.path(GAlist$dirs[["marker"]], "markers.txt.gz")
 ensg2rsids_file <- file.path(gsets_dir, "ensg2rsids.rds")
 out_file <- file.path(gsets_dir, "genesplus_annotation.rds")

 message("\U0001f9ed Creating gene coordinate annotation summary")

 if (!file.exists(marker_file) || !file.exists(ensg2rsids_file)) {
  warning("Missing required input files for gene annotation.")
  return(GAlist)
 }

 if (!overwrite && file.exists(out_file)) {
  message("\u2705 Gene annotation already exists \u2014 skipping.")
  return(GAlist)
 }

 markers <- data.table::fread(marker_file, data.table = FALSE)
 ensg2rsids <- readRDS(ensg2rsids_file)

 sets <- mapSetsDB(sets = ensg2rsids, featureID = markers$rsids, index = TRUE)

 chr   <- sapply(sets, function(x) unique(markers$chr[x]))
 start <- sapply(sets, function(x) min(markers$pos[x]))
 stop  <- sapply(sets, function(x) max(markers$pos[x]))

 df <- data.frame(EnsemblID = names(sets), chr, start, stop)
 df$length <- df$stop - df$start

 saveRDS(df, out_file)
 message("\u2705 Saved gene coordinate annotation (", nrow(df), " genes).")

 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "gene_annotation"))
 return(GAlist)
}


#' Create STRING protein–protein interaction sets
#'
#' @description
#' Builds both forward and reverse gene-level sets from STRING protein–protein
#' interaction data.
#'
#' @param GAlist GACT database list
#' @param min_combined_score Minimum combined score threshold (default: 900)
#' @param min_interactions Minimum number of genes per set (default: 5)
#' @param overwrite Logical; if TRUE, overwrite existing sets
#' @return Updated GAlist with STRING-based sets
#' @export
createStringSets <- function(GAlist,
                             min_combined_score = 900,
                             min_interactions = 5,
                             overwrite = FALSE) {
  .check_shared(GAlist)

 dirs <- lapply(GAlist$dirs, normalizePath, winslash = "/", mustWork = FALSE)
 map  <- GAlist$map

 string_file <- file.path(dirs[["string"]], "9606.protein.links.v12.0.txt.gz")
 out_forward <- file.path(dirs[["gsets"]], "string2ensg.rds")
 out_reverse <- file.path(dirs[["gsets"]], "ensg2string.rds")

 message("\U0001f9e0 Creating STRING protein\u2013protein sets")

 if (!file.exists(string_file)) {
  warning("\u274c Missing STRING file: ", string_file)
  return(GAlist)
 }

 if (!overwrite && all(file.exists(c(out_forward, out_reverse)))) {
  message("\u2705 STRING sets already exist \u2014 skipping.")
  return(GAlist)
 }

 dt <- fread(string_file, data.table=FALSE)
 dt$protein1 <- gsub("9606.","",dt$protein1)
 dt$protein2 <- gsub("9606.","",dt$protein2)
 dt  <- dt[dt$combined_score>=min_combined_score,]
 dt <- dt[dt$protein2%in%names(GAlist$map$ensp2ensg),]
 dt <- split( dt$protein2,f=as.factor(dt$protein1))
 string2ensg <- dt[sapply(dt ,length)>=min_interactions]
 string2ensg <- lapply(string2ensg,function(x){na.omit(unlist(GAlist$map$ensp2ensg[x]))})

 saveRDS(string2ensg, out_forward)

 message("\u2705 STRING sets saved :",length(string2ensg))

 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "string"))
 return(GAlist)
}

#' Create STITCH protein–chemical interaction sets
#'
#' @description
#' Builds both forward (chemical → gene) and reverse (gene → chemical)
#' mappings from STITCH interaction data.
#'
#' @param GAlist GACT database list
#' @param min_combined_score Minimum combined score to filter STITCH interactions
#' @param min_interactions Minimum number of proteins per chemical (default: 5)
#' @param overwrite Logical; if TRUE, overwrite existing sets
#' @return Updated GAlist with STITCH sets
#' @export
createStitchSets <- function(GAlist,
                             min_combined_score = 900,
                             min_interactions = 5,
                             overwrite = FALSE) {
  .check_shared(GAlist)

 dirs <- lapply(GAlist$dirs, normalizePath, winslash = "/", mustWork = FALSE)
 map  <- GAlist$map

 stitch_file <- file.path(dirs[["stitch"]], "9606.protein_chemical.links.v5.0.tsv.gz")
 out_forward <- file.path(dirs[["gsets"]], "stitch2ensg.rds")
 out_reverse <- file.path(dirs[["gsets"]], "ensg2stitch.rds")

 message("\U0001f48a Creating STITCH chemical\u2013protein sets")

 if (!file.exists(stitch_file)) {
  warning("\u274c Missing STITCH file: ", stitch_file)
  return(GAlist)
 }

 if (!overwrite && all(file.exists(c(out_forward, out_reverse)))) {
  message("\u2705 STITCH sets already exist \u2014 skipping.")
  return(GAlist)
 }

 stitch <- fread(stitch_file, data.table=FALSE)
 stitch$protein <- gsub("9606.","",stitch$protein)
 stitch <- stitch[stitch$protein%in%names(GAlist$map$ensp2ensg),]
 stitch  <- stitch[stitch$combined_score>=min_combined_score,]
 stitch <- split( stitch$protein,f=as.factor(stitch$chemical))
 sets  <- stitch[sapply(stitch ,length)>=min_interactions]
 stitch2ensg <- lapply(sets,function(x){na.omit(unlist(GAlist$map$ensp2ensg[x]))})

 saveRDS(stitch2ensg, out_forward)
 message("\u2705 STITCH:",length(stitch2ensg))

 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "stitch"))
 return(GAlist)
}



#' Create marker-level (SNP-level) sets from gene-level annotations
#'
#' @description
#' Converts gene-based functional sets (GO, Reactome, STRING, STITCH, Drug, etc.)
#' into marker-level sets using `ensg2rsids` mappings.
#'
#' @param GAlist GACT database list (output of [createDB()])
#' @param what Character vector indicating which sets to process:
#'   `"GO"`, `"reactome"`, `"string"`, `"stitch"`, `"drug"`, or others.
#' @param overwrite Logical; if TRUE, recompute existing sets.
#' @return Updated GAlist with SNP-level sets added to `gsets/`
#' @export
createMarkerSetsDB <- function(GAlist,
                               what = NULL,
                               overwrite = FALSE) {
 .check_shared(GAlist)

 dirs <- GAlist$dirs
 dirs <- lapply(dirs, normalizePath, winslash = "/", mustWork = FALSE)
 gsets_dir <- dirs[["gsets"]]

 #--------------------------------------------------
 # Helper function: map gene-based sets to marker-based
 #--------------------------------------------------
 mapGeneSetsToMarkers <- function(file_in, file_out, ensg2rsids) {
  if (!file.exists(file_in)) {
   warning("Missing input file: ", file_in)
   return(NULL)
  }
  if (!overwrite && file.exists(file_out)) {
   message("\u2705 ", basename(file_out), " already exists \u2014 skipping.")
   return(NULL)
  }
  message("\U0001f4d6 Reading: ", basename(file_in))
  sets <- .gact_expand_gene_membership(readRDS(file_in), ensg2rsids)
  saveRDS(sets, file_out)
  message("\u2705 Saved ", basename(file_out), " (", length(sets), " sets).")
  invisible(sets)
 }

 #--------------------------------------------------
 # Load ensg2rsids (required)
 #--------------------------------------------------
 ensg2rsids_file <- file.path(gsets_dir, "ensg2rsids.rds")
 if (!file.exists(ensg2rsids_file))
  stop("Missing ensg2rsids file \u2014 run createGeneMarkerSets() first.")
 ensg2rsids <- readRDS(ensg2rsids_file)

 #--------------------------------------------------
 # 1️⃣ GO → rsIDs
 #--------------------------------------------------
 if ("GO" %in% what) {
  mapGeneSetsToMarkers(
   file_in  = file.path(gsets_dir, "go.rds"),
   file_out = file.path(gsets_dir, "go2rsids.rds"),
   ensg2rsids = ensg2rsids
  )
 }

 #--------------------------------------------------
 # 2️⃣ Reactome → rsIDs
 #--------------------------------------------------
 if ("reactome" %in% what) {
  mapGeneSetsToMarkers(
   file_in  = file.path(gsets_dir, "reactome2ensg.rds"),
   file_out = file.path(gsets_dir, "reactome2rsids.rds"),
   ensg2rsids = ensg2rsids
  )
 }

 #--------------------------------------------------
 # 3️⃣ STRING → rsIDs
 #--------------------------------------------------
 if ("string" %in% what) {
  mapGeneSetsToMarkers(
   file_in  = file.path(gsets_dir, "string2ensg.rds"),
   file_out = file.path(gsets_dir, "string2rsids.rds"),
   ensg2rsids = ensg2rsids
  )
 }

 #--------------------------------------------------
 # 4️⃣ STITCH → rsIDs
 #--------------------------------------------------
 if ("stitch" %in% what) {
  mapGeneSetsToMarkers(
   file_in  = file.path(gsets_dir, "stitch2ensg.rds"),
   file_out = file.path(gsets_dir, "stitch2rsids.rds"),
   ensg2rsids = ensg2rsids
  )
 }

 #--------------------------------------------------
 # 5️⃣ Drug sets → rsIDs
 #--------------------------------------------------
 if ("drug" %in% what) {

  message("\U0001f48a Creating drug-level SNP sets")

  drug2ensg_file <- file.path(gsets_dir, "drug2ensg.rds")
  string2ensg_file <- file.path(gsets_dir, "string2ensg.rds")

  if (!file.exists(drug2ensg_file) || !file.exists(string2ensg_file)) {
   warning("Missing drug or STRING mapping files.")
   return(GAlist)
  }

  drug2ensg <- readRDS(drug2ensg_file)
  string2ensg <- readRDS(string2ensg_file)

  # Extend drug targets with STRING network neighbours
  drug2ensp <- lapply(drug2ensg, function(x)
   na.omit(unlist(GAlist$map$ensg2ensp[x]))
  )
  drug2string2ensg <- lapply(drug2ensp, function(x)
   unique(na.omit(unlist(string2ensg[x])))
  )
  for (i in seq_along(drug2string2ensg)) {
   drug2string2ensg[[i]] <- unique(c(drug2ensg[[i]], drug2string2ensg[[i]]))
  }

  # Save intermediate
  saveRDS(drug2string2ensg, file.path(gsets_dir, "drug2string2ensg.rds"))

  # Drug → SNP
  drug2rsids <- lapply(drug2ensg, function(x) unique(unlist(ensg2rsids[x], use.names=FALSE)))
  drug2rsids <- drug2rsids[!sapply(drug2rsids, is.null)]
  saveRDS(drug2rsids, file.path(gsets_dir, "drug2rsids.rds"))

  # Drug + STRING neighbours → SNP
  drug2string2rsids <- lapply(drug2string2ensg, function(x)
   unique(unlist(ensg2rsids[x], use.names=FALSE))
  )
  drug2string2rsids <- drug2string2rsids[!sapply(drug2string2rsids, is.null)]
  saveRDS(drug2string2rsids, file.path(gsets_dir, "drug2string2rsids.rds"))

  message("\u2705 Saved drug2rsids and drug2string2rsids")
 }

 #--------------------------------------------------
 # Metadata and return
 #--------------------------------------------------
 GAlist$sets_metadata$modules <- unique(c(GAlist$sets_metadata$modules, "marker"))
 GAlist
}

.gact_expand_gene_membership <- function(sets, ensg2rsids, use.names = FALSE) {
 sets <- mapSetsDB(sets, featureID = names(ensg2rsids))
 sets <- lapply(sets, function(genes) unique(unlist(ensg2rsids[genes], use.names = use.names)))
 Filter(Negate(is.null), sets)
}


#' Create regulatory element mappings (Ensembl Regulatory Build)
#'
#' @description
#' Builds mappings between regulatory elements (ENSRs), genes (ENSGs), and SNPs (rsIDs)
#' from Ensembl Regulatory Build annotations.
#'
#' @param GAlist GACT database list (output of [createDB()])
#' @param build Optional assembly. Defaults to the assembly in GAlist.
#' @param overwrite Logical; if TRUE, recompute even if outputs exist
#' @return Updated GAlist with regulatory mappings added to gsets/
#' @export
createRegulatorySets <- function(GAlist,
                                 build = NULL,
                                 overwrite = FALSE) {
  .check_shared(GAlist)

  dirs <- GAlist$dirs
  dirs <- lapply(dirs, normalizePath, winslash = "/", mustWork = FALSE)
  gsets_dir <- dirs[["gsets"]]
  marker_dir <- dirs[["marker"]]
  build <- .gact_set_build(GAlist, build)
  outputs <- c("regulatory_annotation", "reg2ensr", "ensr2rsids", "reg2rsids",
               "ensr2ensg", "ensg2ensr")
  if (!overwrite && all(file.exists(file.path(gsets_dir, paste0(outputs, ".rds")))))
    return(GAlist)

  message("\U0001f9ec Creating regulatory element mappings (", build, ")")

  #--------------------------------------------------
  # Input checks
  #--------------------------------------------------
  gff_file <- .gact_set_input(GAlist, "gff", build)
  if (!file.exists(gff_file))
    stop("Missing regulatory GFF file: ", gff_file)

  markers_file <- file.path(marker_dir, "markers.txt.gz")
  if (!file.exists(markers_file))
    stop("Missing marker file: ", markers_file)

  ensg2rsids_file <- file.path(gsets_dir, "ensg2rsids.rds")
  if (!file.exists(ensg2rsids_file))
    stop("Missing ensg2rsids.rds \u2014 run createGeneMarkerSets() first.")
  ensg2rsids <- readRDS(ensg2rsids_file)

  #--------------------------------------------------
  # Read regulatory annotation
  #--------------------------------------------------
  df <- as.data.frame(.gact_read_set_intervals(gff_file, build))
  df <- subset(df, chr %in% as.character(1:22))
  df$chr <- as.integer(df$chr)
  df <- df[!is.na(df$chr), ]

  # Extract regulatory IDs (ENSR)
  ids <- regexec("(?:^|;)ID=(?:[^:;]+:)?([^;:]+)(?:;|$)", df$attributes, perl=TRUE)
  df$reg_id <- vapply(regmatches(df$attributes, ids), `[`, character(1L), 2L)
  if (anyNA(df$reg_id) || anyDuplicated(df$reg_id)) stop("Invalid regulatory feature IDs.")
  rownames(df) <- df$reg_id

  # Save base annotation
  saveRDS(df[, c("reg_id", "type", "chr", "start", "end")],
          file = file.path(gsets_dir, "regulatory_annotation.rds"))

  #--------------------------------------------------
  # Build type-based and SNP-based mappings
  #--------------------------------------------------
  reg2ensr <- split(df$reg_id, f = as.factor(df$type))
  saveRDS(reg2ensr, file = file.path(gsets_dir, "reg2ensr.rds"))

  message("\u2699\ufe0f Mapping regulatory elements to SNPs ...")
  markers <- data.table::fread(markers_file, select=c("chr", "pos", "rsids"))
  points <- data.table(chr=markers$chr, start=markers$pos, end=markers$pos)
  intervals <- data.table(chr=df$chr, start=df$start, end=df$end, id=df$reg_id)
  data.table::setkey(intervals, chr, start, end)
  hits <- data.table::foverlaps(points, intervals, which=TRUE, nomatch=0L)
  ensr2rsids <- split(markers$rsids[hits$xid], intervals$id[hits$yid])
  saveRDS(ensr2rsids, file = file.path(gsets_dir, "ensr2rsids.rds"))

  # Type-level sets: reg2rsids
  reg2rsids <- lapply(reg2ensr, function(x) unique(unlist(ensr2rsids[x], use.names=FALSE)))
  saveRDS(reg2rsids, file = file.path(gsets_dir, "reg2rsids.rds"))

  #--------------------------------------------------
  # Map ENSR ↔ ENSG via shared SNPs
  #--------------------------------------------------
  message("\U0001f517 Linking regulatory features \u2194 genes")
  ensr_df <- data.table(rsids=as.character(unlist(ensr2rsids, use.names=FALSE)),
                        ensr=rep(names(ensr2rsids), lengths(ensr2rsids)))
  ensg_df <- data.table(rsids=as.character(unlist(ensg2rsids, use.names=FALSE)),
                        ensg=rep(names(ensg2rsids), lengths(ensg2rsids)))
  pairs <- unique(ensg_df[ensr_df, on="rsids", nomatch=NULL, allow.cartesian=TRUE,
                          list(ensr=i.ensr, ensg=ensg)])
  saveRDS(split(pairs$ensg, pairs$ensr), file.path(gsets_dir, "ensr2ensg.rds"))
  saveRDS(split(pairs$ensr, pairs$ensg), file.path(gsets_dir, "ensg2ensr.rds"))

  GAlist$sets_metadata$modules <-
    unique(c(GAlist$sets_metadata$modules, "regulatory"))

  message("\u2705 Regulatory sets created (",
          length(ensr2rsids), " ENSR elements).")
  GAlist
}


#' Create SNP-level regulatory marker sets
#'
#' @description
#' Converts regulatory element mappings (ENSR → ENSG) into SNP-level sets (ENSR → rsIDs).
#' Works within the same architecture as [createMarkerSetsDB()].
#'
#' @param GAlist GACT database list
#' @param overwrite Logical; if TRUE, recompute if existing .rds files exist
#' @return Updated GAlist with marker-level regulatory sets
#' @export
createRegulatoryMarkerSets <- function(GAlist, overwrite = FALSE) {
  .check_shared(GAlist)

 gsets_dir <- normalizePath(GAlist$dirs["gsets"], winslash = "/", mustWork = FALSE)
 message("\U0001f9e9 Creating SNP-level marker sets for regulatory elements")

 ensr2ensg_file <- file.path(gsets_dir, "ensr2ensg.rds")
 ensg2rsids_file <- file.path(gsets_dir, "ensg2rsids.rds")
 out_file <- file.path(gsets_dir, "ensr2rsids.rds")

 if (!file.exists(ensr2ensg_file) || !file.exists(ensg2rsids_file)) {
  stop("Missing ENSR or ENSG mapping files \u2014 run createRegulatorySets() first.")
 }

 if (!overwrite && file.exists(out_file)) {
  message("\u2705 ensr2rsids.rds already exists \u2014 skipping.")
  return(GAlist)
 }

 ensr2ensg <- readRDS(ensr2ensg_file)
 ensg2rsids <- readRDS(ensg2rsids_file)

 message("\u2699\ufe0f Mapping regulatory elements to SNPs")
 ensr2rsids <- lapply(ensr2ensg, function(x) unique(unlist(ensg2rsids[x])))
 ensr2rsids <- ensr2rsids[!sapply(ensr2rsids, is.null)]
 saveRDS(ensr2rsids, out_file)

 message("\u2705 Saved regulatory SNP-level sets: ", basename(out_file))
 GAlist$sets_metadata$modules <-
  unique(c(GAlist$sets_metadata$modules, "regulatory_marker"))
 GAlist
}

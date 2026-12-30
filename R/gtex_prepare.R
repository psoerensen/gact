.gtex_map <- function(ids, axis) {
  ids <- unique(ids)
  stable <- sub("\\.[0-9]+$", "", ids)
  repeated <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
  target <- sub("\\.[0-9]+$", "", axis)
  exact <- match(ids, axis)
  pos <- match(stable, target)
  ambiguous <- repeated(stable) | stable %in% target[repeated(target)]
  state <- ifelse(is.na(pos), "unmatched", ifelse(ambiguous, "ambiguous", "stable"))
  state[!is.na(exact)] <- "exact"
  pos[!is.na(exact)] <- exact[!is.na(exact)]
  pos[state == "ambiguous"] <- NA_integer_
  data.frame(source_id = ids, id = axis[pos], position = pos, status = state)
}

.gtex_status <- c("matched","absent","ambiguous","allele_mismatch","unsupported")

.gtex_tissues <- function(path, labels) {
  api <- jsonlite::read_json(path, simplifyVector = TRUE)$data
  stopifnot(.gact_ids(api$tissueSiteDetailId))
  ids <- union(labels, api$tissueSiteDetailId)
  i <- match(ids, api$tissueSiteDetailId)
  data.frame(tissue = ids, release = "v10", description = api$tissueSiteDetail[i],
    ontology = api$ontologyId[i], rna_samples = api$rnaSeqSampleSummary$totalCount[i],
    eqtl_samples = api$eqtlSampleSummary$totalCount[i], portal = !is.na(i))
}

.gtex_manifest <- function(root) {
  spec <- .gtex_sources()
  files <- basename(spec$url)
  files[spec$resource == "tissues"] <- "tissues.json"
  paths <- file.path(root, "source", files)
  logs <- lapply(paste0(paths, ".json"), jsonlite::read_json)
  sha <- vapply(logs, function(x) x$sha256, "")
  stopifnot(all(vapply(logs, function(x) x$url, "") == spec$url),
            all(vapply(paths, .packed_ld_hash, "") == sha))
  data.frame(spec, file = files, sha256 = sha, size = file.size(paths),
             retrieved = vapply(logs, function(x) x$retrieval, ""))
}

.gtex_qtl <- function(source, directory, tissues) {
  # Only the two pinned open-access archives are accepted.
  out <- lapply(c("eQTL","sQTL"), function(k) {
    dest <- file.path(directory,k)
    stopifnot(dir.create(dest))
    code <- utils::untar(source[[k]], exdir = dest)
    stopifnot(code == 0L)
    files <- list.files(dest, recursive = TRUE, full.names = TRUE)
    ids <- sub("[.]v10[.].*$", "", basename(files))
    if (!is.null(tissues)) {
      unlink(files[!ids %in% tissues])
      files <- files[ids %in% tissues]
      ids <- ids[ids %in% tissues]
    }
    stats::setNames(files, ids)
  })
  select <- function(x, pattern) {
    z <- x[grepl(pattern,x)]
    stopifnot(!anyDuplicated(names(z)))
    z
  }
  list(eGenes = select(out[[1]], "eGenes.txt.gz$"),
       eQTL = select(out[[1]], "signif_pairs.parquet$"),
       sQTL = select(out[[2]], "signif_pairs.parquet$"))
}

.gtex_read <- function(file) {
  if (endsWith(file,".parquet")) return(nanoparquet::read_parquet(file))
  data.table::fread(file, sep = "\t", data.table = FALSE)
}

.gtex_input <- function(directory, name, x) {
  path <- file.path(directory, paste0(name, ".tsv"))
  data.table::fwrite(x, path, sep = "\t", na = "NA")
  path
}

.gtex_pairs <- function(ga, files, kind, dictionary, genes, directory) {
  flag <- match(kind,c("eQTL","sQTL","eGenes"))
  if (flag == 3L) flag <- 4L
  markers <- scores <- events <- genes_seen <- stats::setNames(vector("list",length(files)), names(files))
  report <- list()
  for (tissue in names(files)) {
    message(kind," ",tissue)
    file <- files[[tissue]]
    x <- .gtex_read(file)
    required <- c("gene_id","variant_id","af","slope","slope_se","pval_nominal",
                  if (kind == "sQTL") "phenotype_id", if (kind == "eGenes") "qval")
    stopifnot(nrow(x) > 0, all(required %in% names(x)), !anyNA(x$gene_id), !anyNA(x$variant_id))
    a <- .Call(C_gact_variant_rows, dictionary, x$variant_id, flag)
    g <- data.table::chmatch(x$gene_id, genes$source_id)
    gene <- genes$position[g]
    hit <- a > 0L
    mapped <- !is.na(gene)
    nanoparquet::write_parquet(data.frame(alignment = a, gene_position = gene),
                                paste0(file, ".index.parquet"))
    genes_seen[[tissue]] <- unique(x$gene_id)
    events[[tissue]] <- if (kind == "sQTL") unique(x$phenotype_id) else genes_seen[[tissue]]
    if (kind == "eGenes") {
      keep <- mapped & !is.na(x$qval)
      scores[[tissue]] <- data.frame(id = genes$id[g[keep]], feature = tissue, value = x$qval[keep])
    } else markers[[tissue]] <- unique(a[hit])
    report[[tissue]] <- data.frame(resource = kind, tissue = tissue,
      file = substring(file, nchar(directory)+2L), records = nrow(x), aligned_variant = sum(hit),
      absent = sum(a == -1L), ambiguous = sum(a == -2L), mismatch = sum(a == -3L),
      unsupported = sum(a == -4L), aligned_gene = sum(mapped), aligned_both = sum(hit & mapped),
      genes = length(genes_seen[[tissue]]), phenotypes = length(events[[tissue]]),
      significant_genes = if (kind == "eGenes") sum(x$qval <= .05, na.rm = TRUE) else NA_integer_,
      fields = paste(names(x), collapse = ","))
  }
  if (kind != "eGenes") {
    name <- paste0("GTEx10_",kind)
    design <- Matrix::sparseMatrix(i = unlist(markers, use.names = FALSE),
      j = rep.int(seq_along(markers), lengths(markers)),
      dims = c(length(ga$rsids),length(markers)), dimnames = list(ga$rsids,names(markers)))
    prepareMembershipDB(ga, name, file.path(directory,name), covered = seq_along(ga$rsids),
      provenance = paste("GTEx v10",kind,"reported significant pairs only"),
      storage = "packed", design = design, memory_mb = 4096)
  }
  list(report = do.call(rbind,report), scores = scores,
       genes = length(unique(unlist(genes_seen, use.names = FALSE))),
       phenotypes = length(unique(unlist(events, use.names = FALSE))))
}

#' Prepare the public GTEx v10 annotation release
#'
#' Run after downloadDB with all v10 categories. Requires Matrix and
#' nanoparquet. Streams the lookup into a temporary native dictionary and
#' processes one association file at a time. Publishes once by directory
#' rename. No changes are made to shared reference files.
#' @param GAlist Open GRCh38 research database.
#' @param tissues Optional source IDs for a subset of QTL tissues.
#'   Expression and identifier catalogues always cover the full source.
#' @return Updated descriptor with gtex inventory and registered memberships.
#' @export
#' @param release Directory name of the v10-compatible preparation.
prepareGTEx <- function(GAlist, tissues = NULL, release="v10") {
  if(isTRUE(GAlist$metadata$pinned)) stop("Pinned analysis is read-only.")
  ga <- GAlist
  stopifnot(identical(.gact_catalog_build(ga),"GRCh38"), length(ga$rsids)>0,
            requireNamespace("nanoparquet", quietly = TRUE), requireNamespace("Matrix", quietly = TRUE))
  stopifnot(length(release)==1L,grepl("^[[:alnum:]][[:alnum:]_.-]*$",release))
  root <- file.path(ga$dbdir,"gtex",release)
  dest <- file.path(root,"prepared")
  if (dir.exists(dest)) stop("GTEx v10 is already prepared. Reopen the database.")
  manifest <- .gtex_manifest(root)
  source <- stats::setNames(file.path(root,"source",manifest$file),manifest$resource)
  tmp <- tempfile(".prepare-",tmpdir = root)
  stopifnot(dir.create(tmp))
  on.exit(if (dir.exists(tmp)) unlink(tmp, recursive = TRUE))
  .gtex_input(tmp, "sources", manifest)
  files <- .gtex_qtl(source,tmp,tissues)
  stopifnot(all(lengths(files) > 0), setequal(names(files$eGenes),names(files$eQTL)),
            all(tissues %in% union(names(files$eQTL),names(files$sQTL))))
  expression <- data.table::fread(source[["expression"]], skip = 2L, header = TRUE,
                                  sep = "\t", data.table = FALSE)
  labels <- names(expression)[-(1:2)]
  catalog <- .gtex_tissues(source[["tissues"]], union(labels,unlist(lapply(files,names))))
  catalog$expression <- catalog$tissue %in% labels
  for (k in names(files)) catalog[[k]] <- catalog$tissue %in% names(files[[k]])
  .gtex_input(tmp, "tissues", catalog)
  message("Mapping GENCODE 39")
  map <- readRDS(.set_file(ga,"ensg2enst.rds"))
  tx <- data.table::fread(source[["transcripts"]], header = FALSE, select = c(1L,5L),
                          sep = "\t", data.table = FALSE)
  names(tx) <- c("gene_id","transcript_id")
  genes <- .gtex_map(union(expression$Name,tx$gene_id),names(map))
  transcripts <- .gtex_map(tx$transcript_id,unique(unlist(map,use.names = FALSE)))
  .gtex_input(tmp,"genes",genes)
  .gtex_input(tmp,"transcripts",transcripts)
  .gtex_input(tmp,"links",tx)
  add <- function(name, d, type, coverage) {
    input <- .gtex_input(tmp,name,d)
    a <- ingestAnnotation(ga,input,name,"gene","ensembl",type,version="v10",
                          directory=file.path(tmp,"annotations"),coverage=coverage)
    # The source table moves with the published directory.
    path <- file.path(a$annotations[[name]]$directory,"annotation.json")
    meta <- jsonlite::read_json(path)
    meta$report$source <- file.path(dest,basename(input))
    jsonlite::write_json(meta,path,auto_unbox=TRUE,pretty=TRUE)
    invisible(NULL)
  }
  ids <- genes$id[match(expression$Name,genes$source_id)]
  keep <- !is.na(ids)
  values <- as.matrix(expression[keep,labels])
  stopifnot(!anyNA(values),all(values >= 0))
  add("GTEx10_TPM",data.frame(id=rep(ids[keep],length(labels)),
    feature=rep(labels,each=sum(keep)),value=as.vector(values)),"quantitative","complete")
  message("Aligning reference variants")
  catalog_files <- file.path(ga$dirs[["marker"]],c("markers.txt.gz","cpra.txt.gz"))
  index <- .gact_cached_gwas_index(catalog_files,.gact_gwas_stamp(catalog_files),tempdir(),TRUE)
  .Call(C_gact_gwas_check_ids,index,ga$rsids)
  stopifnot(dir.create(file.path(tmp,"variants")))
  dictionary <- .Call(C_gact_variant_table,index,source[["variants"]],file.path(tmp,"variants"))
  parts <- lapply(names(files), function(k) .gtex_pairs(ga,files[[k]],k,dictionary,genes,tmp))
  names(parts) <- names(files)
  .gtex_input(tmp,"partitions",do.call(rbind,lapply(parts,"[[","report")))
  counts <- t(vapply(c(reference=0L,eGenes=4L,eQTL=1L,sQTL=2L,significant=3L),
    function(flag) .Call(C_gact_variant_rows,dictionary,character(),flag),integer(5)))
  colnames(counts) <- .gtex_status
  .gtex_input(tmp,"coverage",data.frame(resource=rownames(counts),counts))
  rm(dictionary)
  gc()
  scores <- do.call(rbind,parts$eGenes$scores)
  scores$value <- as.integer(scores$value <= .05)
  add("GTEx10_eGene",scores,"binary","zero")
  scores$value <- 1L
  add("GTEx10_tested",scores,"binary","zero")
  .gtex_input(tmp,"summary",data.frame(resource=c("expression",names(parts)),
    genes=c(nrow(expression),vapply(parts,"[[",integer(1),"genes")),
    phenotypes=c(nrow(expression),vapply(parts,"[[",integer(1),"phenotypes")),
    tissues=c(length(labels),lengths(files))))
  saveRDS(.gtex_axis(ga),file.path(tmp,"axis.rds"))
  paths <- list.files(tmp, recursive=TRUE)
  hashes <- vapply(file.path(tmp,paths),.packed_ld_hash,"",USE.NAMES=FALSE)
  .gtex_input(tmp,"checksums",data.frame(file=paths,sha256=hashes))
  writeLines(.packed_ld_hash(file.path(tmp,"checksums.tsv")),file.path(tmp,"seal"))
  stopifnot(!dir.exists(dest),file.rename(tmp,dest))
  ga$metadata$selected$GTEx <- release
  .gtex_register(ga,TRUE)
}

.gtex_axis <- function(ga) {
  list(format="GTEx10",assembly=ga$assembly,markers=.membership_hash(ga$rsids),
       alleles=.packed_ld_hash(file.path(ga$dirs[["marker"]],"cpra.txt.gz")),
       genes=.packed_ld_hash(.set_file(ga,"ensg2enst.rds")))
}

.gtex_register <- function(ga, checksums) {
  if(isTRUE(ga$metadata$pinned)&&is.null(ga$metadata$selected$GTEx)) return(ga)
  release <- .selected(ga,"GTEx","v10")
  path <- file.path(ga$dbdir,"gtex",release,"prepared")
  if (!dir.exists(path)) {
    if(length(ga$metadata$selected$GTEx)) stop("Missing selected GTEx release.")
    return(ga)
  }
  read <- function(k) data.table::fread(file.path(path,paste0(k,".tsv")),
                                        sep="\t",data.table=FALSE,na.strings="NA",integer64="double")
  stopifnot(identical(readLines(file.path(path,"seal")), .packed_ld_hash(file.path(path,"checksums.tsv"))))
  hashes <- read("checksums")
  stopifnot(all(file.exists(file.path(path,hashes$file))))
  sources <- read("sources")
  paths <- c(file.path(path,hashes$file),file.path(dirname(path),"source",sources$file))
  stamp <- .gact_matrix_stamp(c(paths,file.path(path,c("checksums.tsv","seal"))))
  if (checksums)
    stopifnot(all(vapply(paths,.packed_ld_hash,"") == c(hashes$sha256,sources$sha256)))
  for (k in c("GTEx10_eQTL","GTEx10_sQTL"))
    ga <- registerMembershipDB(ga,file.path(path,k))
  for (k in c("GTEx10_TPM","GTEx10_eGene","GTEx10_tested"))
    ga <- registerAnnotationDB(ga,file.path(path,"annotations",k,"v10"))
  ga$gtex <- list(release=release,format="v10",directory=path,tissues=read("tissues"),summary=read("summary"),
    coverage=read("coverage"), partitions=read("partitions"), sources=sources, stamp=stamp,
    identifiers=lapply(c(genes="genes",transcripts="transcripts"),function(k) table(read(k)$status)),
    hashes=stats::setNames(hashes$sha256,hashes$file),
    variant_partitions=sum(startsWith(hashes$file,"variants/")),
    alignment_codes=stats::setNames(-seq_len(4L),.gtex_status[-1L]),
    pending="Complete cis-QTLs, signed molecular preparation and SuSiE",
    expression="RNA-SeQC 2.4.2 median TPM", reporting="Significant pairs only, omitted effects unknown")
  ga
}

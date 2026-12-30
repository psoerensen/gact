# Run once as the administrator of an unprepared GRCh38 research release.
# Requires Matrix and nanoparquet. No requester-pays objects are selected.
install_gtex <- function(directory) {
  ga <- gact(task = "open", version = basename(directory), dbdir = dirname(directory))
  ga <- downloadDB(ga, what = "gtex", release = "v10")
  prepareGTEx(ga)
}

# Read one tissue per assay. No GWAS outcomes or donor-level data are used.
check_gtex <- function(directory, tissue = "Liver") {
  ga <- gact(task = "open", version = basename(directory), dbdir = dirname(directory))
  info <- inventoryDB(ga, counts = FALSE)$gtex
  stopifnot(validateDB(ga)$ok, tissue %in% info$tissues$tissue)
  stopifnot(all(info$sources$size == file.size(file.path(dirname(info$directory),
                                                        "source",info$sources$file))))
  read <- function(resource, ...) getGTX(ga, "V10", tissue = tissue, resource = resource, ...)
  ref <- getGTX(ga, "V10", resource = "variants", partition = 1L)
  stopifnot(all(is.na(ref$marker_position) == (ref$alignment != "matched")))
  leads <- read("eGenes")
  features <- getFeatureSets(ga, "GTExV10", featureID=tissue)[[tissue]]
  stopifnot(identical(features$p,leads$qval), identical(features$rsids,leads$rsids))
  sig <- read("significant_eGenes")
  stopifnot(identical(sig$gene_id, leads$gene_id[which(leads$qval <= .05)]))
  mapped <- which(!is.na(leads$gene_position) & !is.na(leads$qval))
  q <- read("qvalue")
  stopifnot(all(q[leads$ensg[mapped],1] == leads$qval[mapped]))
  tested <- ga$memberships$GTEx10_tested
  j <- match(tissue,membershipInfo(tested)$features)
  positions <- membershipInfo(tested)$covered
  mask <- as.numeric(readMembershipDB(tested,positions,j))
  calls <- as.numeric(readMembershipDB(ga$memberships$GTEx10_eGene,positions,j))
  stopifnot(all(mask == !is.na(q[,1])),all(calls == (mask == 1 & q[,1] <= .05)))
  tpm <- read("expression")
  src <- data.table::fread(file.path(dirname(info$directory),"source",
    info$sources$file[info$sources$resource == "expression"]),skip = 2L)
  genes <- read("genes")
  source_ids <- genes$source_id[match(rownames(tpm),genes$id)]
  stopifnot(isTRUE(all.equal(as.numeric(tpm),src[[tissue]][match(source_ids,src$Name)],
                             tolerance = 1e-12)))
  links <- annotationLinks(ga,"GTEx10_TPM")
  stopifnot(nrow(links$edges) == nrow(tpm))
  tx <- read("transcripts")
  installed <- unique(unlist(readRDS(file.path(ga$dirs[["gsets"]],"ensg2enst.rds")),
                             use.names = FALSE))
  stopifnot(identical(tx$id,installed[tx$position]))
  for (kind in c("eQTL","sQTL")) {
    pairs <- read(kind)
    parts <- info$partitions
    file <- parts$file[parts$tissue == tissue & parts$resource == kind]
    original <- nanoparquet::read_parquet(file.path(info$directory,file))
    stopifnot(all(vapply(names(original),function(k) identical(original[[k]],pairs[[k]]),TRUE)))
    rm(original)
    if (kind == "sQTL") stopifnot("phenotype_id" %in% names(pairs))
    rows <- head(which(!is.na(pairs$marker_position)),100L)
    stopifnot(length(rows) == 100L)
    marker <- pairs$marker_position[rows]
    tab <- data.table::fread(file.path(ga$dirs[["matrix"]],"markers.tsv"),
                             nrows=max(marker),data.table=FALSE)
    cpra <- paste0("chr",tab$chr[marker],"_",tab$pos[marker],"_",
                   tab$nea[marker],"_",tab$ea[marker],"_b38")
    stopifnot(identical(cpra,pairs$variant_id[rows]),
              identical(tab$rsids[marker],pairs$rsids[rows]))
    bank <- ga$memberships[[paste0("GTEx10_",kind)]]
    m <- membershipInfo(bank)
    j <- match(tissue,m$features)
    stopifnot(all(as.numeric(readMembershipDB(bank,unique(marker),j)) == 1),
              m$counts[j] == length(unique(stats::na.omit(pairs$marker_position))))
    # Controlled p values on actual memberships. This checks only the interface.
    sel <- seq_len(50000L)
    members <- which(as.numeric(readMembershipDB(bank,sel,j)) == 1)
    p <- rep(c(.01,.5),length.out=length(sel))
    result <- hgtestDB(p,list(tissue=members))
    stopifnot(length(members)>0L, result[["Number of Genes"]] == length(members),
              result[["Number of Associated Genes"]] == sum(p[members] < .05))
    rm(tab,pairs)
  }
  info$summary
}

# Materialise an existing registered collection using the ordinary createDB
# layout. Only the final GAlist publishes the installation. Keep old paths
# out of both the descriptor and file-backed native views.
.annotation_root <- function(ga) {
  # Retain earlier databases' already populated annotation directories.
  legacy <- isTRUE(ga$metadata$linked) || isTRUE(dir.exists(file.path(ga$dbdir,"annotations")))
  root <- if (!legacy && "gsets" %in% names(ga$dirs)) ga$dirs[["gsets"]] else ga$dbdir
  file.path(root,"annotations")
}

.install_copy <- function(from,to,link=FALSE,hash=NULL,algorithm="sha256") {
  if (file.exists(to) || isTRUE(nzchar(Sys.readlink(to),keepNA=TRUE)))
    stop("Installation target exists: ",to)
  if (!dir.exists(dirname(to))) stopifnot(dir.create(dirname(to),recursive=TRUE))
  digest <- if (algorithm=="md5") function(f) unname(tools::md5sum(f)) else .packed_ld_hash
  if (link) {
    # Never fall back to an unbudgeted large copy.
    if (!file.link(normalizePath(from,mustWork=TRUE),to)) stop("Cannot link ",from)
  } else {
    if (is.null(hash)) hash <- digest(from)
    if (!file.copy(from,to,copy.date=TRUE) || !identical(unname(hash),digest(to)))
      stop("Copy verification failed: ",from)
  }
  stopifnot(!isTRUE(nzchar(Sys.readlink(to),keepNA=TRUE)),file.size(to)==file.size(from))
}

.install_seal <- function(d, files) {
  f <- file.path(d,"checksums.tsv")
  tab <- utils::read.delim(f,colClasses="character")
  i <- match(files,tab$file)
  stopifnot(!anyNA(i))
  tab$sha256[i] <- vapply(file.path(d,files),.packed_ld_hash,"")
  data.table::fwrite(tab,f,sep="\t")
  writeLines(.packed_ld_hash(f),file.path(d,"seal"))
}

.install_recipes <- function(lines,source,ga) {
  old <- dirname(source$study$recipe_file)
  new <- dirname(ga$study$recipe_file)
  for (i in which(!duplicated(old))) lines <- gsub(old[i],new[i],lines,fixed=TRUE)
  lines
}

.install_tables <- function(source,ga,link) {
  # Only immutable prepared files can share storage. Never link a receipt
  # or a file that will be rewritten in this installation.
  d <- ga$dirs
  old <- source$dbdir
  copytree <- function(from,to) {
    files <- list.files(from,recursive=TRUE,all.files=TRUE,no..=TRUE)
    for (f in files) {
      path <- file.path(from,f)
      shared <- link && file.size(path)>1e6 &&
        grepl("[.](parquet|tar|gz|bin)$|/words$",f)
      .install_copy(path,file.path(to,f),shared)
    }
  }
  gtex <- file.path(d[["gtex"]],"v10")
  if (dir.exists(file.path(old,"gtex","v10","prepared"))) {
    copytree(file.path(old,"gtex","v10"),gtex)
    prepared <- file.path(gtex,"prepared")
    files <- list.files(prepared,pattern="^annotation[.]json$",recursive=TRUE)
    for (f in files) {
      path <- file.path(prepared,f)
      writeLines(gsub(old,ga$dbdir,readLines(path),fixed=TRUE),path)
    }
    .install_seal(prepared,files)
  }
  src <- .study_root(source)
  if (is.null(src)) return(invisible(NULL))
  .study_check(src)
  root <- file.path(d[["gstat"]],"science","v1")
  copytree(src,root)
  table <- function(k) file.path(root,paste0(k,".tsv"))
  # Keep original evidence identities as provenance, never as live paths.
  for (k in c("fields","evidence")) {
    tab <- utils::read.delim(table(k),colClasses="character",check.names=FALSE)
    field <- if (k=="fields") "source_file" else "path"
    tab[[field]] <- basename(tab[[field]])
    data.table::fwrite(tab,table(k),sep="\t",na="NA")
  }
  path <- table("metadata")
  lines <- readLines(path)
  lines <- .install_recipes(lines,source,ga)
  lines <- gsub(source$dirs[["gstat"]],d[["gstat"]],lines,fixed=TRUE)
  writeLines(lines,path)
  axis <- utils::read.delim(table("axis"),colClasses="character")
  axis$information_sha256 <- .packed_ld_hash(file.path(d[["gstat"]],"GWAS_information.csv"))
  data.table::fwrite(axis,table("axis"),sep="\t")
  .install_seal(root,paste0(c("axis","evidence","fields","metadata"),".tsv"))
}

# Only this prepared release omits the original window1cm panel. Match its
# file identities, never a substring of the user's parent directory.
.research2_origin <- function(origin) {
  r <- origin$research$resources
  alternatives <- origin$ldPanelAlternatives$EUR
  expected <- as.vector(outer(c("AFR","AMR","CSA","EAS","EUR","EUR_18m_variants","MID"),
                              1:22, paste, sep = "/"))
  if (length(origin$packedLD) != length(expected) ||
      !setequal(names(origin$packedLD), expected) ||
      !identical(names(alternatives), "window1cm"))
    stop("Expected all seven packed panels and the original window1cm alternative.")
  tag <- ".ld-ec54b8d3f5d0d676b70b72b52f545a4f."
  metadata <- "g1000_eur.metadata-e3100c0eaaba8c6d47d456252748e22c"
  parent <- dirname(r$path)
  omit <- grepl(tag, basename(r$path), fixed = TRUE) |
    basename(parent) == metadata | basename(dirname(parent)) == metadata
  stopifnot(sum(omit) == 35L,
            isTRUE(alternatives$window1cm$descriptor %in% r$path[omit]),
            isTRUE(origin$ldPanels$EUR$descriptor %in% r$path[!omit]))
  origin$ldPanelAlternatives$EUR <- NULL
  keep <- !origin$downloads$dest_file %in% r$path[omit]
  origin$downloads <- origin$downloads[keep,,drop=FALSE]
  origin$research$resources <- r[!omit,,drop=FALSE]
  origin
}

.install_prepared <- function(directory, parent, version, hardlink) {
  stopifnot(is.character(directory),length(directory)==1L,dir.exists(directory),
            is.logical(hardlink),length(hardlink)==1L,!is.na(hardlink))
  directory <- normalizePath(directory,winslash="/",mustWork=TRUE)
  if (!requireNamespace("gbase",quietly=TRUE)) stop("Install gbase with mapped LD support.")
  origin <- readRDS(file.path(directory,paste0("GAlist_",basename(directory),".rds")))
  stopifnot(identical(origin$assembly,"GRCh38"),isTRUE(origin$metadata$linked),
            identical(origin$dbdir,directory),validateDB(origin)$ok)
  if (dir.exists(file.path(directory,"annotations")))
    stop("Install separately registered custom annotations from their source files.")
  if (identical(version, .research2_version)) origin <- .research2_origin(origin)
  r <- origin$research$resources
  stopifnot(nrow(r)>0L,all(r$algorithm %in% c("sha256","md5")),
            all(file.size(r$path)==r$bytes))
  descriptors <- grepl("^GAlist.*[.]rds$",basename(r$path))
  provenance <- stats::setNames(r$digest[descriptors],basename(r$path[descriptors]))
  for (sub in c("gtex/v10/prepared","science/v1")) {
    seal <- file.path(directory,sub,"seal")
    if (file.exists(seal)) provenance[sub] <- readLines(seal)
  }
  r <- r[!descriptors,,drop=FALSE]
  # Earlier inventories omitted reviewed JSON recipes. The GWAS inventory
  # carries the exact MD5 of each recipe used for the corresponding study.
  recipes <- origin$study$recipe_file
  stopifnot(length(recipes)==length(origin$study$id),length(recipes)>0L,
            length(origin$study$recipe_checksum)==length(recipes),
            all(unname(tools::md5sum(recipes))==origin$study$recipe_checksum))
  extra <- setdiff(recipes,r$path)
  if (length(extra)) r <- rbind(r,data.frame(resource=basename(extra),status="source",
    path=extra,bytes=file.size(extra),digest=origin$study$recipe_checksum[match(extra,recipes)],
    algorithm="md5"))
  r$source_digest <- r$digest
  ga <- createDB(version,parent)
  d <- ga$dirs
  d["matrix"] <- file.path(d[["gstat"]],"matrix")
  ga$dirs <- d
  ga$metadata$catalog <- origin$metadata$catalog
  ga$features <- union(ga$features,origin$features)
  for (k in c("rsids","map","sets_metadata","study","studies","studyfiles",
              "study_id_high_water","downloads","ldRegions","ldRegionAlternatives",
              "packedLD","ldPanels","ldPanelAlternatives"))
    ga[[k]] <- origin[[k]]
  stopifnot(all(is.na(ga$studyfiles)))
  marker <- d[["marker"]]
  from <- origin$dirs
  bank <- origin$research$banks
  stopifnot(all(grepl("^[[:alnum:]_-]+$",names(bank))))
  banks <- stats::setNames(file.path(d[["gsets"]],names(bank)),names(bank))
  ga$latent <- stats::setNames(file.path(d[["reference"]],basename(origin$latent)),names(origin$latent))
  # The source inventory can include legacy identifier sets in addition
  # to the reference's gsets. Resolve by the registered file identity.
  src <- r$path
  dest <- rep(NA_character_,length(src))
  map <- function(dir,to) {
    i <- startsWith(src,paste0(dir,"/"))
    dest[i] <<- paste0(to,substring(src[i],nchar(dir)+1L))
  }
  for (k in intersect(names(d),names(from))) map(from[[k]],d[[k]])
  for (folder in unique(dirname(recipes))) {
    stopifnot(grepl("^[[:alnum:]_-]+$",basename(folder)))
    if (folder!=from[["recipes"]]) map(folder,file.path(d[["recipes"]],basename(folder)))
  }
  i <- src %in% origin$research$sets
  dest[i] <- file.path(d[["gsets"]],basename(src[i]))
  for (k in names(bank)) map(bank[[k]],banks[[k]])
  for (k in names(ga$packedLD)) {
    stopifnot(grepl("^[[:alnum:]_]+/[0-9]+$",k))
    p <- file.path(marker,"packed",k)
    map(ga$packedLD[[k]]$directory,p)
    ga$packedLD[[k]]$directory <- p
  }
  for (k in names(ga$latent)) dest[src==origin$latent[[k]]] <- ga$latent[[k]]
  for (panel in ga$ldPanels) {
    if (dirname(panel$descriptor)!=from[["marker"]]) map(dirname(panel$descriptor),marker)
    if (is.null(panel$receipt))
      dest[src==panel$descriptor] <- file.path(marker,paste0("Glist_",panel$assembly,"_EUR.rds"))
  }
  if (anyNA(dest)) stop("Unmapped resource: ",src[which(is.na(dest))[1]])
  stopifnot(.gact_ids(dest),!any(grepl("(^|/)[.][.](/|$)",dest)))
  # The original marker reader caches its index by file stamps.
  ix <- grepl("/gwas-index-v1-[^/]+/",dest)
  for (i in order(ix)) {
    if (ix[i]) {
      stamp <- .gact_gwas_stamp(file.path(marker,c("markers.txt.gz","cpra.txt.gz")))
      key <- as.character(openssl::md5(paste(c(.Platform$endian,stamp),collapse="/")))
      dest[i] <- file.path(marker,paste0("gwas-index-v1-",key),basename(src[i]))
    }
    f <- dest[i]
    if (file.exists(f)) {
      # createDB supplies the bundled canonical interval definitions.
      stopifnot(startsWith(basename(f),"ldetect-"),.packed_ld_hash(f)==r$digest[i])
      next
    }
    share <- hardlink && (grepl("[.](u32[.]0based[.]bin|f32[.]bin|u64[.]bin)$|/r[.]i8$|/i$",f) ||
      grepl("/marker/g1000_[[:alnum:]_]+[.](bed|bim|fam)$",f) ||
      grepl("/reference/.*[.]bgz$|/gsets/[^/]+2rsids[.]rds$",f) ||
      grepl("/marker/(packed/.*/markers[.]tsv|g1000_[^/]+[.]aligned[.]markers[.]tsv|g1000_[^/]+[.]metadata-[^/]+/0/[^/]+)$",f))
    .install_copy(src[i],f,share,r$digest[i],r$algorithm[i])
  }
  message("Installed prepared payloads")
  at <- which(ix & basename(src)=="stamp.rds")
  for (f in dest[at]) saveRDS(.gact_gwas_stamp(file.path(dirname(f),"index.bin")),f)
  local <- function(f) {
    j <- match(f,src)
    if (anyNA(j)) stop("Unmapped path: ",f[which(is.na(j))[1]])
    dest[j]
  }
  ga$downloads$dest_file <- vapply(origin$downloads$dest_file,function(f) {
    if (basename(f)=="gsets") return(d[["gsets"]])
    if (dirname(f)==from[["ensembl"]] && !f %in% src) {
      pattern <- if (endsWith(f,"entrez.tsv.gz")) "entrez.tsv.gz" else
        if (endsWith(f,"gtf.gz")) "gtf.gz" else "gff.gz"
      return(dest[dirname(src)==from[["ensembl"]] & endsWith(src,pattern)])
    }
    local(f)
  },"",USE.NAMES=FALSE)
  ga$study$recipe_file <- ga$studies$recipe_file <- local(origin$study$recipe_file)
  info <- file.path(d[["gstat"]],"GWAS_information.csv")
  writeLines(.install_recipes(readLines(info),origin,ga),info)
  ld <- file.path(d[["matrix"]],"ld.tsv")
  writeLines(gsub(from[["marker"]],marker,readLines(ld),fixed=TRUE),ld)
  ga$ldRegions$GRCh38 <- lapply(ga$ldRegions$GRCh38,function(x) {
    x$file <- local(x$file)
    x
  })
  ga$ldRegionAlternatives$GRCh38 <- lapply(ga$ldRegionAlternatives$GRCh38,function(group)
    lapply(group,function(x) {
      x$original$file <- local(x$original$file)
      x
    }))
  ga$packedLD <- lapply(ga$packedLD,function(x) {
    x$stamp <- .gact_matrix_stamp(local(x$stamp$paths))
    x
  })
  ga$ldPanels <- lapply(ga$ldPanels,.install_panel,marker=marker)
  ga$ldPanelAlternatives <- lapply(ga$ldPanelAlternatives,function(group)
    lapply(group,.install_panel,marker=marker))
  message("Rebound sparse references")
  .install_tables(origin,ga,hardlink)
  r$path <- dest
  r$resource <- basename(dest)
  changed <- dest %in% c(ld,info) | grepl("([.]meta[.]txt|/panel|/Glist_[^/]+[.]rds|/stamp[.]rds|[.]txt[.]gz[.]json)$",dest)
  for (i in which(changed))
    r$digest[i] <- if (r$algorithm[i]=="sha256") .packed_ld_hash(dest[i]) else unname(tools::md5sum(dest[i]))
  r$bytes <- file.size(dest)
  ga$z_matrix_backbone <- .gact_gwas_stamp(c(file.path(marker,"markers.txt.gz"),
    file.path(d[["matrix"]],"markers.tsv")))
  ga$research <- list(local=TRUE,banks=banks,studies=origin$research$studies,
                      resources=r,provenance=provenance)
  ga <- .install_stamps(ga)
  check <- validateDB(ga)
  if (!check$ok) stop(paste(check$issues$message,collapse="\n"))
  output <- file.path(ga$dbdir,paste0("GAlist_",version,".rds"))
  tmp <- tempfile(tmpdir=ga$dbdir)
  saveRDS(ga,tmp,compress=FALSE)
  opened <- .open_gact_resources(ga,FALSE)
  inventoryDB(opened,counts=FALSE)
  stopifnot(file.rename(tmp,output))
  opened
}

.installed_axis <- function(ga, axis) {
  # The sealed supplement describes the original columns. The import
  # transaction records later digests without rewriting that supplement.
  if (isTRUE(ga$research$local) && !is.null(ga$research$original_axis)) {
    stopifnot(identical(ga$research$original_axis,axis))
    h <- ga$aligned_sources
    matrix <- ga$dirs[["matrix"]]
    axis$studies_sha256 <- h[[file.path(matrix,"studies.tsv")]]
    axis$z_sha256 <- h[[file.path(matrix,"z.f64.bin")]]
    axis$information_sha256 <- h[[file.path(dirname(matrix),"GWAS_information.csv")]]
  }
  axis
}

.installed_append <- function(ga, matrix) {
  if (!isTRUE(ga$research$local)) return(ga)
  root <- .study_root(ga)
  if (length(root) && is.null(ga$research$original_axis))
    ga$research$original_axis <- data.table::fread(file.path(root,"axis.tsv"), sep="\t",
      data.table=FALSE, na.strings="NA", integer64="double", showProgress=FALSE)
  files <- file.path(ga$dirs[["gstat"]],"GWAS_information.csv")
  if (matrix) {
    paths <- file.path(ga$dirs[["matrix"]],c("studies.tsv","z.f64.bin"))
    s <- utils::read.delim(paths[1])
    old <- ga$research$studies$study_id
    stopifnot(identical(s$study_id[seq_along(old)],old),.gact_ids(s$study_id))
    s$column <- seq_len(nrow(s))
    ga$research$studies <- s
    files <- c(files,paths)
  }
  r <- ga$research$resources
  i <- match(files,r$path)
  stopifnot(all(r$algorithm[i]=="sha256"))
  r$digest[i] <- vapply(files,.packed_ld_hash,"")
  r$bytes[i] <- file.size(files)
  ga$research$resources <- r
  .install_stamps(ga)
}

.install_stamps <- function(ga) {
  r <- ga$research$resources
  i <- r$algorithm=="sha256"
  ga$aligned_sources <- stats::setNames(r$digest[i],r$path[i])
  ga$research$stamp <- .gact_matrix_stamp(names(ga$aligned_sources))
  ga$research$inventory_stamp <- .gact_matrix_stamp(r$path)
  ga
}

# Rebind the native column views as well as visible paths. An ALTREP
# may keep its own path even after the corresponding list field changes.
.install_panel <- function(panel, marker) {
  gl <- readRDS(panel$descriptor)
  ld <- gl$sparseLD
  stopifnot(identical(ld$version,1L), identical(ld$paths$markers,panel$markers))
  local <- function(f) file.path(marker,basename(f))
  old <- dirname(panel$markers)
  ld$prefix <- local(ld$prefix)
  ld$paths <- lapply(ld$paths,local)
  panel$markers <- ld$paths$markers
  meta <- ld$paths$metadata
  lines <- readLines(meta)
  for (k in c("row_ptr","col_idx","values","markers")) {
    key <- if (k=="markers") "marker_file=" else paste0(k,"_file=")
    at <- startsWith(lines,key)
    stopifnot(sum(at)==1L, file.exists(ld$paths[[k]]))
    lines[at] <- paste0(key,ld$paths[[k]])
  }
  writeLines(lines,meta)
  if (is.null(panel$receipt)) {
    # Compact v1 has three lazy text columns and a precomputed row index.
    idx <- local("markers.idx.u64.bin")
    stopifnot(file.exists(idx))
    spec <- list(panel$markers,idx,"",character(),1L,as.integer(ld$m))
    column <- utils::getFromNamespace("cpp_gbase_ld_column","gbase")
    for (i in seq_along(ld$marker_metadata))
      ld$marker_metadata[[i]] <- column(spec,c(0L,3L,4L)[i],0L,as.integer(ld$m))
    gl$ldfiles$markers <- panel$markers
    gl$sparseLD <- ld
    panel$descriptor <- local(paste0("Glist_",panel$assembly,"_EUR.rds"))
    saveRDS(gl,panel$descriptor)
  } else {
    # Open the relocated PLINK metadata using the owner reader. Scores,
    # selection and compressed correlations are already prepared.
    path <- local(gl$path)
    header <- file.path(path,"panel")
    writeLines(gsub(dirname(gl$path),marker,readLines(header),fixed=TRUE),header)
    mapped <- gbase::open_mapped_Glist(path)
    stopifnot(identical(mapped$rsids,gl$rsids),identical(mapped$ids,gl$ids))
    mapped[c("rsidsLD","idsLD","ldscores","assembly")] <-
      gl[c("rsidsLD","idsLD","ldscores","assembly")]
    mapped$ldfiles <- ld$paths
    ld$bed_files <- local(ld$bed_files)
    ld$checksums[["metadata"]] <- unname(tools::md5sum(meta))
    for (k in names(ld$metadata_storage)) {
      f <- ld$metadata_storage[[k]]$path
      if (length(f)) ld$metadata_storage[[k]]$path <- paste0(path.expand(marker),"/",
        substring(f,nchar(old)+2L))
    }
    views <- utils::getFromNamespace(".ld_column_views","gbase")(mapped,ld)
    ld[names(views)] <- views
    mapped$sparseLD <- ld
    panel$descriptor <- local(panel$descriptor)
    saveRDS(mapped,panel$descriptor,compress=FALSE)
    panel$receipt <- local(panel$receipt)
    receipt <- jsonlite::read_json(panel$receipt)
    receipt$sparse$directory <- marker
    keys <- names(receipt$sparse$checksums)
    files <- stats::setNames(file.path(marker,keys),keys)
    for (f in c(header,meta,panel$descriptor)) {
      k <- keys[files==f]
      stopifnot(length(k)==1)
      receipt$sparse$checksums[[k]] <- unname(tools::md5sum(f))
    }
    receipt$file_stamps$sparse <- as.list(.gact_ld_stamps(files))
    jsonlite::write_json(receipt,panel$receipt,auto_unbox=TRUE,pretty=TRUE,digits=NA)
  }
  panel
}

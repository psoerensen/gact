# Candidate selection occurs against a freshly loaded, session-free descriptor.
# The same OS lock serializes study commits and GAlist publication.
.gact_select <- function(ga,task,key,id,source,retain) {
  stopifnot(is.list(ga),is.character(id),length(id)==1L,!is.na(id),
            grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$",id))
  if (isTRUE(ga$metadata$linked)||isTRUE(ga$metadata$pinned))
    stop("Use a writable standard database.")
  descriptor <- file.path(ga$dbdir,paste0("GAlist_",ga$version,".rds"))
  guard <- .gact_gwas_guard(ga$dirs[["gstat"]])
  on.exit(.Call(C_gact_gwas_unlock,guard))
  stamp <- .gact_gwas_stamp(descriptor)
  if (!identical(stamp,attr(ga,"descriptor_stamp")))
    stop("Reopen the current database with gact(task='open') before selecting.")
  x <- readRDS(descriptor)
  stopifnot(identical(ga$dbdir,x$dbdir),identical(ga$dirs,x$dirs),validateDB(x)$ok)
  if(task=="pin") return(.pin_gact(x,id,retain))
  stopifnot(is.character(key),length(key)==1L,!is.na(key),nzchar(key))
  if (key %in% names(.set_inputs)) {
    if(key=="Ensembl") {
      root <- file.path(x$dbdir,"gtex",.selected(x,"GTEx","v10"),"prepared")
      if(dir.exists(root)) {
        candidate <- if(!is.null(source)) source else if(id=="legacy")
          file.path(x$dirs[["gsets"]],.set_inputs[[key]]) else
          file.path(x$sets_metadata$releases[[key]][[id]]$directory,.set_inputs[[key]])
        if(!identical(readRDS(candidate),readRDS(.set_file(x,.set_inputs[[key]]))))
          stop("Prepared GTEx depends on the selected transcript mapping.")
      }
    }
    x <- .choose_sets(x,key,id,source)
    inputs <- x$sets_metadata$releases[[key]][[id]]$inputs
    if(length(inputs)&&length(ga$downloads)) {
      rows <- ga$downloads
      rows <- rows[rows$dest_file%in%names(inputs),,drop=FALSE]
      if(nrow(rows)) {
        stopifnot(all(rows$message==inputs[rows$dest_file]))
        x$downloads <- unique(rbind(x$downloads,rows))
      }
    }
  } else {
    k <- sub("^[^/]+/","",key)
    if (!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$",k) && !startsWith(key,"packed/"))
      stop("Invalid resource name.")
    if (startsWith(key,"annotation/")) {
      stopifnot(is.null(source))
      p <- file.path(.annotation_root(x),k,id,"annotation.json")
      a <- jsonlite::read_json(p)$report
      stopifnot(identical(a$name,k),identical(a$version,id))
    } else if (key=="GTEx") {
      stopifnot(is.null(source))
      root <- file.path(x$dbdir,"gtex",id,"prepared")
      p <- file.path(root,c("checksums.tsv","seal"))
      if (!dir.exists(root)) stop("Missing prepared GTEx release.")
      if (id!="v10") {
        axis <- readRDS(file.path(root,"axis.rds"))
        if(!identical(axis,.gtex_axis(x))) stop("Incompatible GTEx axis.")
      }
    } else if (key%in%c("network/STRING","network/STITCH")) {
      paths <- x$sets_metadata$networks[[k]]
      if(k=="STRING" && !length(paths)) {
        legacy <- .set_file(x,"9606.protein.links.v11.5.txt.gz")
        if(file.exists(legacy)) paths <- c(legacy=legacy)
      }
      if(is.null(source)) {
        if(!id%in%names(paths)) stop("Unknown network release.")
        p <- paths[[id]]
      } else {
        if(id=="legacy"||id%in%names(paths)) stop("Already registered.")
        p <- .local_release(x,tolower(k),source)
        paths[id] <- p
      }
      .read_network(x,k,p,validate=TRUE)
      x$sets_metadata$networks[[k]] <- paths
    } else if (startsWith(key,"field/")) {
      x <- .select_field(x,k,id,source)
      p <- x$fieldAlternatives[[k]][[id]]$paths
    } else if (startsWith(key,"packed/")) {
      stopifnot(grepl("^[A-Za-z0-9_]+/([1-9]|1[0-9]|2[0-2])$",k))
      old <- x$packedLD[[k]]
      if(length(old)) x$packedAlternatives[[k]][[.selected(x,key,old$meta$archive_sha256)]] <- old
      saved <- x$packedAlternatives[[k]][[id]]
      if (!is.null(source) && length(saved)) stop("Already registered.")
      directory <- .local_release(x,"marker",source %||% saved$directory)
      x$packedLD[[k]] <- NULL
      x <- registerPackedLD(x,directory)
      entry <- x$packedLD[[k]]
      stopifnot(identical(entry$directory,directory),!length(saved)||identical(saved$meta,entry$meta))
      x$packedAlternatives[[k]][[id]] <- entry
      p <- c(file.path(directory,"manifest.json"),entry$stamp$paths)
    } else if (startsWith(key,"LD/")) {
      stopifnot(is.null(source))
      old <- x$ldPanels[[k]]
      if (!length(old)) stop("Select a registered sparse population.")
      x$ldPanelAlternatives[[k]][[.selected(x,key)]] <- old
      entry <- x$ldPanelAlternatives[[k]][[id]]
      stopifnot(identical(entry$assembly,x$assembly),length(entry$descriptor)==1L)
      gl <- readRDS(entry$descriptor)
      ld <- gl$sparseLD
      required <- c("markers","metadata","row_ptr","col_idx","values")
      if (!identical(ld$version,1L)||!all(required%in%names(ld$paths))||
          !all(lengths(ld$paths[required])==1L)||!identical(ld$paths$markers,entry$markers)||
          !identical(.packed_ld_hash(old$markers),.packed_ld_hash(entry$markers)))
        stop("Sparse LD requires the same ordered markers and alleles.")
      p <- c(entry$descriptor,unlist(ld$paths,use.names=FALSE))
      receipts <- x$research$resources
      rows <- match(p,receipts$path)
      stopifnot(!anyNA(rows),all(receipts$algorithm[rows]%in%c("sha256","md5")),
                !anyNA(receipts$digest[rows]))
      x$ldPanels[[k]] <- entry
    } else if (startsWith(key,"latent/")) {
      old <- x$latent[[k]]
      stopifnot(length(old)==1L)
      x$latentAlternatives[[k]][[.selected(x,key)]] <- old
      path <- x$latentAlternatives[[k]][[id]]
      if (!is.null(source) && (length(path)||id=="legacy")) stop("Already registered.")
      p <- .local_release(x,"reference",source %||% path)
      a <- readRDS(old)
      b <- readRDS(p)
      if (k!="H2" || is.null(a$schema) || !identical(a$schema,b$schema) ||
          !.gact_ids(b$genes)||!identical(a$genes,b$genes)||
          !identical(names(a),names(b))||!identical(a$layers,b$layers))
        stop("Incompatible latent reference.")
      x$latentAlternatives[[k]][[id]] <- p
      x$latent[[k]] <- p
    } else stop("Unknown resource. Use inventoryDB() to inspect releases.")
    # CI1 sparse payloads already have independently verified digests.
    sparse <- startsWith(key,"LD/")
    hashes <- if(sparse) unname(receipts$digest[rows]) else .release_hash(p)
    old <- x$metadata$integrity[[key]]
    if(length(old)) x$metadata$previous_hashes[[key]][[.selected(x,key)]] <- old$digest %||% old$sha256
    expected <- x$metadata$previous_hashes[[key]][[id]]
    if(length(expected)&&!identical(hashes,expected)) stop("Retained resource changed.")
    x$metadata$integrity[[key]] <- if(sparse)
      list(stamp=.gact_matrix_stamp(p),digest=hashes,algorithm=receipts$algorithm[rows])
    else list(stamp=.gact_matrix_stamp(p),sha256=hashes)
  }
  x$metadata$selected[[key]] <- id
  x$metadata$software <- as.character(utils::packageVersion("gact"))
  opened <- .open_gact_resources(x,FALSE)
  if(key=="GTEx") {
    check <- validateDB(opened)
    if(!check$ok) stop("GTEx validation failed.")
    info <- opened$gtex
    files <- c(file.path(info$directory,names(info$hashes)),
      file.path(dirname(info$directory),"source",info$sources$file))
    stopifnot(all(.release_hash(files)==c(info$hashes,info$sources$sha256)))
  }
  stopifnot(identical(stamp,.gact_gwas_stamp(descriptor)))
  .publish_selection(x,descriptor,TRUE)
  attr(opened,"descriptor_stamp") <- .gact_gwas_stamp(descriptor)
  opened
}

.local_release <- function(ga,dir,path) {
  stopifnot(is.character(path),length(path)==1L)
  path <- normalizePath(path,winslash="/",mustWork=TRUE)
  root <- normalizePath(ga$dirs[[dir]],winslash="/",mustWork=TRUE)
  if(!startsWith(path,paste0(root,"/"))) stop("Prepare under ",dir," first.")
  path
}

.publish_selection <- function(x,path,replace=FALSE) {
  tmp <- tempfile(".select-",tmpdir=dirname(path))
  on.exit(if(file.exists(tmp)) unlink(tmp))
  saveRDS(x,tmp,compress=FALSE)
  .gact_gwas_sync(tmp)
  .publish_gwas_import_file(tmp,path,replace)
  .gact_gwas_sync(dirname(path),directory=TRUE)
  invisible(path)
}

.remember_axis <- function(ga,matrix) {
  z <- file.path(matrix,"z.f64.bin")
  id <- unname(ga$aligned_sources[z])
  if(!length(id)||is.na(id)) id <- .packed_ld_hash(z)
  ga$study_revisions[[id]] <- list(bytes=file.size(z),
    columns=utils::read.delim(file.path(matrix,"studies.tsv"))$study_id,
    studies=.packed_ld_hash(file.path(matrix,"studies.tsv")),
    markers=.packed_ld_hash(file.path(matrix,"markers.tsv")))
  ga
}

.pin_gact <- function(x,id,retain) {
  stopifnot(is.logical(retain),length(retain)==1L,!is.na(retain))
  out <- file.path(x$dirs[["results"]],paste0("GAlist_",id,".rds"))
  if(file.exists(out)) stop("Retained analysis already exists.")
  # Capture the fixed-name inputs too, including legacy databases without
  # an installation inventory. No prepared data are rebuilt or published.
  if("gsets"%in%names(x$dirs)) for(key in names(.set_inputs)) {
    if(is.null(x$metadata$selected[[key]]) &&
       file.exists(.set_file(x,.set_inputs[[key]]))) {
      x <- .choose_sets(x,key,"legacy",NULL)
      x$metadata$selected[[key]] <- "legacy"
    }
  }
  a <- .annotation_versions(x)
  for(k in unique(a$name)) {
    v <- a$version[a$name==k]
    key <- paste0("annotation/",k)
    if(length(v)==1L && is.null(x$metadata$selected[[key]])) {
      p <- file.path(.annotation_root(x),k,v,"annotation.json")
      x$metadata$selected[[key]] <- v
      x$metadata$integrity[[key]] <- list(stamp=.gact_matrix_stamp(p),sha256=.release_hash(p))
    }
  }
  p <- file.path(x$dbdir,"gtex","v10","prepared",c("checksums.tsv","seal"))
  if(is.null(x$metadata$selected$GTEx)&&all(file.exists(p))) {
    x$metadata$selected$GTEx <- "v10"
    x$metadata$integrity$GTEx <- list(stamp=.gact_matrix_stamp(p),sha256=.release_hash(p))
  }
  x$metadata$pinned <- TRUE
  x$metadata$software <- as.character(utils::packageVersion("gact"))
  d <- x$dirs[["gstat"]]
  matrix <- file.path(d,"matrix")
  if (dir.exists(matrix)) {
    if(retain) {
      # Explicit opt-in retention of one numerical collection, never a
      # database copy. Only its three mutable files need separate bytes.
      target <- file.path(d,paste0("pinned-",id))
      if (file.exists(target)) stop("Collection already exists.")
      files <- c("GWAS_information.csv",file.path("matrix",list.files(matrix)))
      src <- file.path(d,files)
      dest <- file.path(target,files)
      for(i in seq_along(files)) {
        mutable <- basename(files[i]) %in% c("GWAS_information.csv","studies.tsv","z.f64.bin")
        .install_copy(src[i],dest[i],link=!mutable)
      }
      if(isTRUE(x$research$local)) {
        r <- x$research$resources
        i <- match(r$path,src)
        r$path[!is.na(i)] <- dest[i[!is.na(i)]]
        x$research$resources <- r
        x$research$science <- .study_root(x)
        x <- .install_stamps(x)
      }
      x$dirs["gstat"] <- target
      matrix <- file.path(target,"matrix")
      x$dirs["matrix"] <- matrix
    }
    p <- file.path(matrix,c("markers.tsv","studies.tsv","z.f64.bin"))
    hashes <- unname(x$aligned_sources[p])
    if(length(hashes)!=3L||anyNA(hashes)) hashes <- .release_hash(p)
    x$metadata$selected$GWAS <- hashes[3]
    x$metadata$integrity$GWAS <- list(stamp=.gact_matrix_stamp(p),sha256=hashes)
  }
  .open_gact_resources(x,FALSE)
  .publish_selection(x,out)
  out
}

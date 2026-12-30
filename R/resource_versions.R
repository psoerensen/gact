# Version choices belong to the normal saved GAlist. Keep the existing
# resolver fields usable by callers that read that descriptor directly.
.set_file <- function(ga, file) {
  paths <- file.path(ga$dirs[["gsets"]],file)
  chosen <- ga$sets_metadata$files
  i <- match(file,names(chosen))
  if(any(!is.na(i))) paths[!is.na(i)] <- unname(chosen[i[!is.na(i)]])
  paths
}

.set_inputs <- c(Reactome="reactome2ensg.rds", GO="go.rds", Ensembl="ensg2enst.rds",
                 Genes="ensg2rsids.rds",
                 STRING="string2ensg.rds", STITCH="stitch2ensg.rds")
.set_features <- c(Reactome="Pathways", GO="GO", Genes="Genesplus", STRING="ProteinComplexes",
                   STITCH="ChemicalComplexes")
.selected <- function(ga,key,default="legacy") ga$metadata$selected[[key]] %||% default

.gact_versions <- function(ga,annotations) {
  rows <- list()
  add <- function(key,versions,default="legacy") {
    if (!length(versions)) return()
    rows[[key]] <<- data.frame(resource=key,release=unique(versions),
      selected=unique(versions)==.selected(ga,key,default),stringsAsFactors=FALSE)
  }
  if ("gsets"%in%names(ga$dirs)) for (k in names(.set_inputs)) {
    old <- file.exists(file.path(ga$dirs[["gsets"]],.set_inputs[[k]]))
    add(k,c(if(old)"legacy", names(ga$sets_metadata$releases[[k]])))
  }
  for (k in unique(annotations$name)) {
    v <- annotations$version[annotations$name==k]
    add(paste0("annotation/",k),v,if(length(v)==1L&&!isTRUE(ga$metadata$pinned))v else "")
  }
  if (length(ga$dbdir)) {
    base <- file.path(ga$dbdir,"gtex")
    paths <- list.dirs(base,recursive=FALSE)
    v <- basename(paths[file.exists(file.path(paths,"prepared","seal"))])
    add("GTEx",v,if(isTRUE(ga$metadata$pinned))"" else "v10")
  }
  for (k in names(ga$ldPanels))
    add(paste0("LD/",k),c("legacy",names(ga$ldPanelAlternatives[[k]])))
  for (k in names(ga$packedLD))
    add(paste0("packed/",k),c(names(ga$packedAlternatives[[k]]),
        .selected(ga,paste0("packed/",k),ga$packedLD[[k]]$meta$archive_sha256)),
        ga$packedLD[[k]]$meta$archive_sha256)
  for (k in names(ga$latent))
    add(paste0("latent/",k),c("legacy",names(ga$latentAlternatives[[k]])))
  for (k in names(ga$sets_metadata$networks))
    add(paste0("network/",k),names(ga$sets_metadata$networks[[k]]))
  root <- .study_root(ga)
  fields <- if(length(root) && file.exists(file.path(root,"fields.tsv")))
    unique(utils::read.delim(file.path(root,"fields.tsv"))$field)
  for (k in union(fields,names(ga$fieldAlternatives)))
    add(paste0("field/",k),c(if(k%in%fields)"v1",names(ga$fieldAlternatives[[k]])),"v1")
  if (length(ga$study$id)) {
    z <- file.path(.gact_inventory_dir(ga,"gstat"),"matrix","z.f64.bin")
    id <- unname(ga$aligned_sources[z])
    if (!length(id)||is.na(id)) id <- .selected(ga,"GWAS","legacy")
    add("GWAS",c(names(ga$study_revisions),id),id)
  }
  if(!length(rows)) return(data.frame(resource=character(),release=character(),selected=logical()))
  do.call(rbind,unname(rows))
}

.release_hash <- function(paths) {
  vapply(paths,.packed_ld_hash,"",USE.NAMES=FALSE)
}

.check_selection <- function(ga,checksums=FALSE) {
  for (key in names(ga$metadata$selected)) {
    a <- ga$metadata$integrity[[key]]
    if (is.null(a)) next
    p <- a$stamp$paths
    if (!identical(.gact_matrix_stamp(p),a$stamp))
      stop("Changed selected resource: ",key)
    if(checksums) {
      md5 <- if(length(a$algorithm)) a$algorithm=="md5" else rep(FALSE,length(p))
      actual <- character(length(p))
      if(any(md5)) actual[md5] <- unname(tools::md5sum(p[md5]))
      if(any(!md5)) actual[!md5] <- .release_hash(p[!md5])
      if(!identical(actual,a$digest %||% a$sha256)) stop("Changed selected resource: ",key)
    }
  }
  invisible(TRUE)
}

# Prepare just the affected map, projection and (if already in use) bank.
# Stage under gsets so the final rename is on the same filesystem.
.prepare_set_release <- function(ga,key,id,source) {
  parent <- ga$dirs[["gsets"]]
  dest <- file.path(parent,paste(key,id,sep="."))
  if (file.exists(dest)) stop("Retained release already exists.")
  stage <- tempfile(".prepare-",tmpdir=parent)
  stopifnot(dir.create(stage))
  on.exit(if(dir.exists(stage)) unlink(stage,recursive=TRUE))
  input <- .set_inputs[[key]]
  file <- file.path(stage,input)
  provenance <- NULL
  if(key=="Reactome"&&dir.exists(source)) {
    d <- .local_release(ga,"reactome",source)
    paths <- file.path(d,c("Ensembl2Reactome.txt","ReactomePathways.txt"))
    provenance <- stats::setNames(.release_hash(paths),paths)
    maps <- .reactome_maps(paths[1],paths[2])
    stopifnot(all(names(maps$genes)%in%names(maps$labels)))
    saveRDS(maps$genes,file)
  } else .install_copy(source,file)
  x <- readRDS(file)
  if (!is.list(x) || !.gact_ids(names(x)) ||
      !all(vapply(x,function(v)is.character(v)&&!anyNA(v)&&all(nzchar(v)),TRUE)))
    stop("Expected named sets of exact identifiers.")
  map <- .set_file(ga,"ensg2rsids.rds")
  genes <- readRDS(map)
  stopifnot(.gact_ids(names(genes)))
  if (key=="Genes") {
    if(!identical(names(x),names(genes)) || !all(unlist(x,use.names=FALSE)%in%ga$rsids))
      stop("Incompatible gene or marker axis.")
    if(!identical(x,genes)) {
      projections <- paste0(c("reactome","go","string","stitch","drug","drug2string"),"2rsids.rds")
      affected <- projections[file.exists(.set_file(ga,projections))]
      if(length(affected)) stop("Dependent projections require preparation: ",paste(affected,collapse=", "))
    }
    projection <- input
  } else if (key=="Ensembl") {
    previous <- readRDS(.set_file(ga,input))
    if (!identical(names(x),names(previous)) || anyDuplicated(unlist(x,use.names=FALSE)))
      stop("Incompatible gene or transcript axis.")
    if (!identical(x,previous) && (length(ga$map$enst2ensg) ||
        length(ga$map$ensp2enst) || length(ga$map$eg2enst))) {
      # Do not silently detach protein / Entrez transcripts from their gene.
      used <- unique(unlist(ga$map[c("ensp2enst","eg2enst")],use.names=FALSE))
      owner <- function(m) rep(names(m),lengths(m))[match(used,unlist(m,use.names=FALSE))]
      if (!identical(owner(x),owner(previous)) || length(ga$map$enst2ensg))
        stop("Dependent transcript maps require a compatible release.")
    }
  } else {
    ids <- unique(unlist(x,use.names=FALSE))
    if (!length(ids)||!all(ids %in% names(genes))) stop("Incompatible gene identifiers.")
    sets <- .gact_expand_gene_membership(x,genes)
    if (!length(sets) || !all(unlist(sets,use.names=FALSE)%in%ga$rsids))
      stop("Incompatible marker backbone.")
    projection <- paste0(tolower(key),"2rsids.rds")
    saveRDS(sets,file.path(stage,projection))
    if(key=="Reactome") {
      saveRDS(split(rep(names(x),lengths(x)),unlist(x,use.names=FALSE)),
              file.path(stage,"ensg2reactome.rds"))
      labels <- if(length(provenance)) maps$labels[names(x)] else
        attr(x,"labels") %||% stats::setNames(names(x),names(x))
      stopifnot(identical(names(labels),names(x)))
      saveRDS(labels,file.path(stage,"reactome2names.rds"))
    }
  }
  if(key!="Ensembl") {
    bank <- .set_bank(ga,key)
    if (length(bank)) {
      previous <- readRDS(file.path(bank,"membership.rds"))$meta
      stopifnot(previous$axis=="marker",identical(previous$collection,.set_features[[key]]))
      ga$sets_metadata$files[projection] <- file.path(stage,projection)
      prepareMembershipDB(ga,.set_features[[key]],file.path(stage,"bank"),
        covered=previous$covered %||% seq_along(ga$rsids),storage=previous$storage,
        orientation=previous$orientation,provenance=paste(key,id,.packed_ld_hash(file)))
    }
  }
  files <- list.files(stage,recursive=TRUE)
  h <- .release_hash(file.path(stage,files))
  stopifnot(file.rename(stage,dest))
  list(directory=dest,files=files,sha256=h,genes=if(key!="Genes").packed_ld_hash(map),
       assembly=ga$assembly,source=basename(source),inputs=provenance)
}

.set_bank <- function(ga,key) {
  banks <- ga$research$banks %||% ga$sets_metadata$banks
  if (tolower(key)%in%names(banks)) unname(banks[tolower(key)])
}

.choose_sets <- function(ga,key,id,source) {
  input <- .set_inputs[[key]]
  alternatives <- ga$sets_metadata$releases[[key]]
  if (!length(alternatives) && file.exists(file.path(ga$dirs[["gsets"]],input))) {
    files <- c(input,if(!key%in%c("Ensembl","Genes"))paste0(tolower(key),"2rsids.rds"),
               if(key=="Reactome")c("ensg2reactome.rds","reactome2names.rds"))
    d <- ga$dirs[["gsets"]]
    files <- files[file.exists(file.path(d,files))]
    alternatives$legacy <- list(directory=d,files=files,bank=.set_bank(ga,key),
      sha256=.release_hash(file.path(d,files)),assembly=ga$assembly)
  }
  if (!is.null(source)) {
    if (id=="legacy" || !is.null(alternatives[[id]])) stop("Release already registered.")
    alternatives[[id]] <- .prepare_set_release(ga,key,id,source)
  }
  a <- alternatives[[id]]
  if (is.null(a)) stop("Unknown set release.")
  p <- file.path(a$directory,a$files)
  if (!identical(ga$assembly,a$assembly) || !identical(.release_hash(p),a$sha256) ||
      (length(a$genes)&&a$genes!=.packed_ld_hash(.set_file(ga,"ensg2rsids.rds"))))
    stop("Changed or incompatible set release.")
  old <- unique(unlist(lapply(alternatives,function(x)x$files)))
  paths <- ga$sets_metadata$files
  paths <- paths[!names(paths)%in%old]
  use <- !grepl("/",a$files,fixed=TRUE)
  paths[a$files[use]] <- p[use]
  ga$sets_metadata$files <- paths
  ga$sets_metadata$releases[[key]] <- alternatives
  if(key=="Ensembl") ga$map$ensg2enst <- readRDS(.set_file(ga,input))
  bank <- if (id=="legacy") a$bank else if ("bank/membership.rds"%in%a$files)
    file.path(a$directory,"bank")
  if (length(bank)) {
    if (is.null(ga$research)) ga$sets_metadata$banks[tolower(key)] <- bank
    else ga$research$banks[tolower(key)] <- bank
  }
  ga$metadata$integrity[[key]] <- list(stamp=.gact_matrix_stamp(p),sha256=a$sha256)
  ga
}

# Read-only installed gact with the pinned registration functions overlaid.
library(gact)
data.table::setDTthreads(1L)
drivers <- Sys.getenv("drivers")
api <- new.env(parent=asNamespace("gact"))
sys.source(file.path(drivers, "../../R/packed_ld.R"), api)
matrix_dir <- file.path(Sys.getenv("g"),"collection/gstat/matrix")
x <- openMarkerStat(matrix_dir=matrix_dir)
stopifnot(x$rows==11968809, nrow(x$studies)==100)
ga <- list(assembly="GRCh38",dirs=c(matrix=matrix_dir),
           rsids=data.table::fread(file.path(matrix_dir,"markers.tsv"),select=1L)[[1]])
for (chr in c(22,1)) {
  maps <- list()
  for (panel in c("EUR","EUR_18m_variants","EAS")) {
    d <- file.path(Sys.getenv("w"), "aligned", panel, chr)
    ga <- api$registerPackedLD(ga,d)
    maps[[panel]] <- data.table::fread(file.path(d,"markers.tsv"),data.table=FALSE)
  }
  ids <- Reduce(intersect,lapply(maps,function(m) m$rsid))
  stopifnot(length(ids)>512)
  ids <- ids[seq_len(512)]
  M <- lapply(names(maps),function(p) api$readPackedLD(ga,p,chr,rsids=ids))
  rows <- attr(M[[1]],"gwas_rows")
  for (j in seq_along(M)) {
    m <- M[[j]]
    stopifnot(identical(rows,attr(m,"gwas_rows")),identical(rownames(m),ids),
              all(diag(m)==1),all(m==t(m)))
    lambda <- eigen(m,symmetric=TRUE,only.values=TRUE)$values
    cat(chr,names(maps)[j],"min",min(lambda),"negative",sum(lambda<0),
        "cross EUR",mean(rowSums(m*M[[1]])),"blocks",length(unique(attr(m,"blocks"))),"\n")
    writeBin(as.double(m),paste0(chr,"-",j,".f64"))
  }
  for (k in c(4,6,25,100)) {
    z <- readMarkerStat(x,rows=rows,studyID=x$studies$study_id[seq_len(k)])
    ok <- rowSums(!is.finite(z))==0
    stopifnot(any(ok))
    y <- lapply(M,function(m) m[ok,ok,drop=FALSE]%*%z[ok,,drop=FALSE])
    cat(chr,k,"complete",sum(ok),"missing",sum(!is.finite(z)),
        "EUR product RMS difference",sqrt(mean((y[[1]]-y[[2]])^2)),"\n")
  }
}

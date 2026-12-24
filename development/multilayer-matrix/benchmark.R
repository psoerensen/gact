args <- commandArgs(TRUE)
if(length(args)!=5L) stop("Usage: Rscript benchmark.R DLL operators.R ANNOTATIONS GACT_SOURCE NEW_OUTPUT")
dll <- normalizePath(args[1]);dyn.load(dll);source(args[2])
annotations <- normalizePath(args[3]);repo <- normalizePath(args[4]);out <- args[5]
if(dir.exists(out))stop("Refusing existing evidence directory")
dir.create(out,recursive=TRUE)
source(file.path(repo,"R","use_gact.R")) # Current maintained dense reference, no package install.
library(Matrix)
collections <- c(GO="go.rds",Reactome="reactome2ensg.rds",STRING="string2ensg.rds",
                 STITCH="stitch2ensg.rds",DrugTargets="drug2ensg.rds")
raw <- lapply(file.path(annotations,collections),readRDS);names(raw)<-names(collections)
sets <- lapply(raw,function(x)lapply(x,function(y)unique(as.character(y[!is.na(y)&nzchar(y)]))))
coordinates <- readRDS(file.path(annotations,"GRCh38_genesplus_annotation.rds"))
coordinate_ids <- as.character(coordinates$EnsemblID)
coordinate_ids <- coordinate_ids[!is.na(coordinate_ids)&nzchar(coordinate_ids)]
gene_rows <- unique(c(coordinate_ids,sort(unique(unlist(sets,use.names=FALSE)))))
set.seed(20261224)
Y <- matrix(rnorm(length(gene_rows)*4),length(gene_rows),4,
            dimnames=list(gene_rows,paste0("simulated-trait",1:4)))
characteristics <- results <- list()
elapsed <- function(expression) unname(system.time(force(expression))[["elapsed"]])
measure <- function(expression,repeats=3L) {
 expression <- substitute(expression);environment <- parent.frame()
 median(replicate(repeats,{
   start<-Sys.time()
   for(i in 1:4)eval(expression,environment)
   as.numeric(difftime(Sys.time(),start,units="secs"))/4
 }))
}
record <- function(collection,layout,operation,threads,seconds,error=NA_real_,bytes=NA_real_) {
 results[[length(results)+1L]] <<- data.frame(collection,layout,operation,threads,seconds,
   max_abs_error=error,payload_bytes=bytes,process_peak_bytes=.Call("study_memory"))
 write.csv(do.call(rbind,results),file.path(out,"comparison.csv"),row.names=FALSE)
}
near <- function(a,b) {
 error<-max(abs(a-b),0);stopifnot(is.finite(error),error<=1e-9*max(1,max(abs(b))))
 error
}
for(name in names(sets)) {
 full <- sets[[name]];sizes<-lengths(full)
 mapped <- lapply(full,function(s)sort(match(s,gene_rows)))
 runs <- vapply(mapped,function(i)if(length(i))sum(c(TRUE,diff(i)!=1L)) else 0L,0L)
 characteristics[[name]]<-data.frame(collection=name,rows=length(gene_rows),columns=length(full),
   raw_memberships=sum(lengths(raw[[name]])),binary_memberships=sum(sizes),
   invalid_memberships=sum(vapply(raw[[name]],function(x)sum(is.na(x)|!nzchar(x)),0L)),
   duplicates_removed=sum(vapply(raw[[name]],function(x)length(x[!is.na(x)&nzchar(x)])-length(unique(x[!is.na(x)&nzchar(x)])),0L)),
   density=sum(sizes)/(length(gene_rows)*length(full)),
   median_members=median(sizes),p95_members=unname(quantile(sizes,.95)),max_members=max(sizes),
   membership_runs=sum(runs),mean_run_length=sum(sizes)/sum(runs))
 write.csv(do.call(rbind,characteristics),file.path(out,"characteristics.csv"),row.names=FALSE)
 cat("Collection",name,"rows",length(gene_rows),"sets",length(full),"members",sum(sizes),"\n")
 # Full-collection construction, payload and serialization are measured separately.
 for(layout in c("sparse","packed","runs","adaptive")) {
  construction<-elapsed(op<-annotation_operator(full,gene_rows,layout,assembly="GRCh38-gene-identities",
       provenance=paste(collections[name],"binary unique members; historical snapshot")))
  info<-.Call("study_info",op$pointer)
  record(name,layout,"full-construction",1L,construction,bytes=sum(info[,2]))
  write.csv(as.data.frame(table(layout=info[,1])),file.path(out,paste0(name,"-",layout,"-columns.csv")),row.names=FALSE)
  path<-file.path(out,paste0(name,"-",layout,".rds"))
  encoded <- switch(layout,
   sparse=lapply(mapped,as.integer),
   packed=lapply(mapped,function(i){bits<-raw(8*ceiling(length(gene_rows)/64));if(length(i)){
     for(offset in 0:7){at<-i[(i-1L)%%8==offset];if(length(at)){
       byte<-as.integer((at-1L)%/%8)+1L
       bits[byte]<-as.raw(bitwOr(as.integer(bits[byte]),bitwShiftL(1L,offset)))
     }}};bits}),
   runs=lapply(mapped,function(i){if(!length(i))return(matrix(integer(),0,2));starts<-c(1L,which(diff(i)!=1L)+1L);cbind(i[starts],i[c(starts[-1]-1L,length(i))]+1L)}),
   adaptive=list(indices=mapped,chosen=as.integer(info[,1])))
  saveRDS(encoded,path,compress=FALSE)
  record(name,layout,"R-prototype-serialization-bytes",1L,NA_real_,bytes=file.info(path)$size)
  # R adaptive serialization retains indices for reproducibility; native payload is reported separately.
  rm(op,encoded);gc(FALSE)
 }
 selected<-unique(round(seq(1,length(full),length.out=min(96L,length(full)))))
 subset<-full[selected]
 dense<-matrix(0,length(gene_rows),length(subset),dimnames=list(gene_rows,names(subset)))
 for(j in seq_along(subset))dense[subset[[j]],j]<-1
 if(name %in% c("GO","Reactome","STRING","STITCH")) {
  feature<-c(GO="GO",Reactome="Pathways",STRING="ProteinComplexes",STITCH="ChemicalComplexes")[[name]]
  oracle<-designMatrixDB(list(dirs=c(gsets=annotations)),feature,names(subset),gene_rows)
  stopifnot(identical(oracle,dense))
 }
 sparse<-Matrix(dense,sparse=TRUE)
 coefficient<-matrix(rnorm(ncol(dense)*4),ncol(dense),4,dimnames=list(colnames(dense),colnames(Y)))
 expected_xy<-crossprod(dense,Y);expected_xx<-crossprod(dense)
 record(name,"base-FP64","selected-XtY",1L,measure(crossprod(dense,Y)))
 record(name,"Matrix-CSC","selected-XtY",1L,measure(crossprod(sparse,Y)))
 record(name,"base-FP64","selected-XtX",1L,measure(crossprod(dense)))
 for(layout in c("sparse","packed","runs","adaptive","dense")) {
  op<-annotation_operator(subset,gene_rows,layout,assembly="GRCh38-gene-identities",provenance=collections[name])
  for(team in c(1L,4L)) {
   actual<-op_product(op,Y,TRUE,team)
   record(name,layout,"selected-XtY",team,measure(op_product(op,Y,TRUE,team)),near(actual,expected_xy))
   actual<-op_product(op,coefficient,FALSE,team)
   record(name,layout,"selected-XB",team,measure(op_product(op,coefficient,FALSE,team)),near(actual,dense%*%coefficient))
   actual<-op_cross(op,threads=team)
   record(name,layout,"selected-XtX",team,measure(op_cross(op,threads=team)),near(actual,expected_xx))
  }
  rm(op);gc(FALSE)
 }
}
write.csv(do.call(rbind,characteristics),file.path(out,"characteristics.csv"),row.names=FALSE)
write.csv(do.call(rbind,results),file.path(out,"comparison.csv"),row.names=FALSE)
identity<-list(seed=20261224,dll=dll,dll_md5=tools::md5sum(dll),R=R.version.string,
  session=capture.output(sessionInfo()),source_md5=tools::md5sum(c(args[2],file.path(repo,"R/use_gact.R"))),
  annotations_md5=tools::md5sum(file.path(annotations,collections)),
  response="Simulated standard normal four-trait gene scores. No real gene-statistic file supplied.",
  row_order="GRCh38 annotation gene order, followed by additional observed IDs; not complete genomic ordering",
  peak="Cumulative process peak working set; co-resident references included; not isolated per-layout RSS",
  timings="Median of three batches of four calls using Sys.time; warm process, active Windows host; construction single observation; elapsed includes R/native dispatch",
  serialization="R study-only serialization, not a new production matrix format; adaptive saves indices plus choices")
saveRDS(identity,file.path(out,"identity.rds"))
saveRDS(list(sets=sets,rows=gene_rows,Y=Y),file.path(out,"demonstrator-input.rds"))
cat("PASS full real-annotation construction and bounded numerical comparisons\n")

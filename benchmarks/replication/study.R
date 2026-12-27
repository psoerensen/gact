library(gact)
library(data.table)
setDTthreads(2)
options(timeout=1800)
args <- commandArgs(TRUE)
stopifnot(grepl("^/faststorage/project/gactcore/replication-v1[.][[:alnum:]]+$", getwd()))
if (!dir.exists("collection")) stopifnot(dir.create("collection"))
root <- normalizePath("collection")
stopifnot(root == file.path(getwd(),"collection"))
descriptor <- file.path(root,"GAlist_replication.rds")
source_db <- Sys.getenv("db")
recipes <- file.path(root,"recipes")
pins <- fread("sources.tsv")
check_sources <- function(x) {
 expected <- pins[match(x$accession,accession)]
 stopifnot(!anyDuplicated(x$accession),!anyNA(expected$accession),
   identical(expected$filename,x$filename),identical(expected$input_md5,x$input_md5),
   all(expected$study_n_total==x$study_n_total))
}
if (args[1]=="scan") {
 ids <- paste0("GCST",args[-1])
 stopifnot(length(args)>1,all(ids %in% pins$accession))
 evidence <- setNames(paste("External candidate only. Check cohort and ancestry gates before use.",
   paste0("https://www.ebi.ac.uk/gwas/studies/",ids)),ids)
 bp <- ids %in% c("GCST90992861","GCST90992865")
 stopifnot(all(bp)||!any(bp))
 meta <- fread(if(all(bp)) "unpub.tsv" else "meta.tsv",sep="\t",quote="",select=c(2,11,15,24))
 setnames(meta,c("pmid","platform","id","url"))
 m <- meta[match(ids,id)]
 if(all(bp)) {
   m$pmid <- 42931769L
   m$platform <- "KPRB TOPMed imputed, European and West Asian group (Catalog EUR)"
   evidence[] <- "US Kaiser Research Bank only, pretreatment outpatient means, JAMA Network Open PMID 42931769. European and West Asian, EUR map sensitivity only."
 }
 stopifnot(identical(ids,m$id),all(grepl("imputed",m$platform)))
 coverage <- setNames(paste("Genome-wide imputed GWAS, confirm breadth after import.",
   m$pmid,m$platform,m$url),ids)
 stopifnot(all(m$pmid %in% c(34059833,24097068,20686565,20081858,42931769)))
 corrections <- setNames(lapply(seq_along(ids),function(i)
   list(type="quantitative",ancestry="EUR",study_design="meta_analysis",
        evidence=paste("Quantitative EUR GWAS meta-analysis, PMID",m$pmid[i],m$url[i]))),ids)
 if(all(bp)) corrections <- setNames(lapply(evidence,function(e)
   list(type="quantitative",study_design="single_cohort",evidence=e)),ids)
 todo <- ids
 for (attempt in 1:12) {
   s <- scanGWAS(todo,out_dir=sprintf("scan-%s-%d",Sys.getenv("SLURM_JOB_ID"),attempt),
     recipe_dir=recipes,repository="gwas-catalog",cohort_evidence=evidence,
     coverage_evidence=coverage,metadata_corrections=corrections,workers=1)
   print(s$review[,c("filename","status","issues")])
   todo <- todo[grepl("503|timeout|timed out|CONNECT|peer|cannot open the connection",s$review$issues)]
   if (!length(todo)) break
   Sys.sleep(3)
 }
 check_sources(fread(s$recipes_tsv))
 quit(status=if(all(ids %in% fread(s$recipes_tsv)$accession)) 0 else 1)
}
# Reuse benchmarks/gwas/ingest.R isolated descriptor setup
if (!file.exists(descriptor)) {
  stopifnot(args[1]=="init", !dir.exists("collection/gstat"))
  ga <- readRDS(Sys.glob(file.path(source_db, "GAlist*.rds")))
  stopifnot(ga$assembly == "GRCh38", length(ga$rsids) == 11968809)
  ga$dbdir <- root
  ga$dirs <- setNames(file.path(root, names(ga$dirs)), names(ga$dirs))
  for (dir in ga$dirs) dir.create(dir, showWarnings = FALSE)
  files <- list.files(file.path(source_db, "marker"),
    pattern = "^(markers[.]txt[.]gz$|cpra[.]txt[.]gz$|marker_manifest.json$|gwas-index-v1-|liftover-grch37-grch38$|g1000_eur[.]subset[.]aligned[.])",
    full.names = TRUE)
  stopifnot(all(file.symlink(files, file.path(ga$dirs[["marker"]], basename(files)))))
  ga$study <- list(id = character())
  ga$studies <- ga$studyfiles <- ga$z_matrix_backbone <- ga$ingest_report <- NULL
  saveRDS(ga, paste0(descriptor, ".tmp"), compress = FALSE)
  stopifnot(file.rename(paste0(descriptor, ".tmp"), descriptor))
  rm(ga)
  gc()
}

if (args[1]=="init") quit(status=0)
stopifnot(args[1] %in% c("import","inventory"))
inv <- fread(file.path(recipes,"recipes.tsv"))
check_sources(inv)
if(args[1]=="inventory") quit(status=0)
stopifnot(length(args)>1,system("sha256sum -c criteria.sha256")==0)
for (a in paste0("GCST",args[-1])) {
 f <- inv[accession==a,recipe_file]
 stopifnot(length(f)==1)
 # Legacy Catalog YAML with an empty file_type leaves one trailing space.
 # Preserve the frozen scan. Match the manifest reader's trimws in a private copy.
 src <- file.path(recipes,f)
 dir <- recipes
 x <- jsonlite::read_json(src)
 if(identical(x$source,"GWAS Catalog harmonised ")) {
   dir <- file.path(root,"reviewed",a)
   target <- file.path(dir,f)
   if(!file.exists(target)) {
     stopifnot(dir.create(dir,recursive=TRUE))
     clean <- function(v)sub('"GWAS Catalog harmonised "', '"GWAS Catalog harmonised"',v,fixed=TRUE)
     writeLines(clean(readLines(src,warn=FALSE)),target)
     idx <- readLines(file.path(recipes,"recipes.tsv"))
     writeLines(clean(c(idx[1],idx[grepl(f,idx,fixed=TRUE)])),file.path(dir,"recipes.tsv"))
   }
   x$source <- trimws(x$source)
   stopifnot(identical(x,jsonlite::read_json(target)),nrow(fread(file.path(dir,"recipes.tsv")))==1)
 }
 pre <- ingestGWAS(descriptor,f,recipe_dir=dir,storage="full",import=FALSE)
 print(pre$status)
 if(any(pre$status=="needs_review"))print(pre$issues)
 if (identical(pre$status,"already_imported")) next
 stopifnot(identical(pre$status,"ready"))
 row <- inv[accession==a]
 path <- file.path(root,"download",row$filename)
 stopifnot(basename(path)==row$filename,startsWith(row$input_url,"https://ftp.ebi.ac.uk/"))
 if (!file.exists(path)) {
   tmp <- paste0(path,".part")
   for(attempt in 1:35) {
     status <- system2("curl",c("-fsSL","--continue-at","-",
       "--connect-timeout","20","--max-time","600","--speed-limit","1024",
       "--speed-time","45","-o",shQuote(tmp),shQuote(row$input_url)))
     if(status==0 || (file.exists(tmp) && status==33)) break
     cat(a,"retry",attempt,file.size(tmp),"bytes\n")
     Sys.sleep(4)
   }
   stopifnot(tools::md5sum(tmp)==row$input_md5,file.rename(tmp,path))
 }
 stopifnot(tools::md5sum(path)==row$input_md5)
 cat("Verified",a,file.size(path),"bytes\n")
 g <- ingestGWAS(descriptor,f,recipe_dir=dir,storage="full",workers=1)
 report <- g$ingest_report
 fwrite(report,paste0(a,"-",Sys.getenv("SLURM_JOB_ID"),".tsv"),sep="\t")
 print(report[,c("status","issues","warnings","n_observed_z")])
 stopifnot(all(report$status=="imported"))
 rm(g)
 gc()
}

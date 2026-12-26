library(gact)
library(data.table)
options(timeout = 3600)
setDTthreads(2)
target <- as.integer(commandArgs(TRUE)[1])
stopifnot(target %in% c(0L, 25L, 100L), identical(getwd(), Sys.getenv("w")),
          find.package("gact") == file.path(getwd(), "lib/gact"))
root <- normalizePath("collection")
descriptor <- file.path(root, "GAlist_research.rds")
source_db <- Sys.getenv("db")
if (target == 100L) {
  stopifnot(file.exists("reports/pass25"))
  hash <- readLines("reports/pass25")
  stopifnot(length(hash)==1L, nchar(hash)==64L)
  prefix <- system("head -c 2393761800 collection/gstat/matrix/z.f64.bin | sha256sum", intern=TRUE)
  stopifnot(substr(prefix,1,64) == hash)
  previous <- fread("reports/catalogue25.tsv")
  reg <- fread("collection/gstat/GWAS_information.csv", sep=";")
  stopifnot(identical(previous$accession, head(reg$accession,25L)),
            identical(previous$study_id, head(reg$id,25L)))
}
if (!file.exists(descriptor)) {
  stopifnot(target == 0L, !dir.exists("collection/gstat"))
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
if (target == 0L) quit(status=0)
workers <- min(8L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1")))
panel <- fread(sprintf("reports/GWAS%d.tsv", target))
stopifnot(nrow(panel) == target, !anyDuplicated(panel$accession))
recipes <- file.path(root, "reviewed")
# Worker-local timing includes checksum verification and native staging respectively.
event <- function(label, filename, bytes = NA_real_) {
  cat(format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3", tz="UTC"), label, basename(filename),
      bytes, "\n", file = sprintf("reports/events-%s-%d.txt",
      Sys.getenv("SLURM_JOB_ID"), Sys.getpid()), append = TRUE)
}
trace(".gact_gwas_manifest_file", where=asNamespace("gact"),
      tracer=quote(event("fetch", row$filename)),
      exit=quote(event("verified", row$filename, file.size(file.path(data_dir, row$filename)))),
      print=FALSE)
trace(".gact_gwas_stamp", where=asNamespace("gact"),
      tracer=quote(if(length(path)==1L && endsWith(path, ".bgz")) event("stamp", path)),
      print=FALSE)
check <- ingestGWAS(descriptor, recipe_dir = recipes, panel$recipe_file, import = FALSE, storage = "z")
fwrite(check, sprintf("reports/preflight%d.tsv", target), sep = "\t")
print(table(check$status))
stopifnot(all(check$status %in% c("ready", "already_imported")))
todo <- which(check$status == "ready")
if (target == 100L) stopifnot(all(todo > 25L))
for (idx in split(todo, ceiling(seq_along(todo) / workers))) {
  print(Sys.time())
  print(idx)
  t <- system.time(result <- ingestGWAS(descriptor, recipe_dir = recipes, panel$recipe_file[idx], workers = workers,
      storage = "z", warn_coverage_below = 0.5))
  r <- result$ingest_report
  print(t)
  print(r[, c("status", "issues", "warnings", "n_observed_z")])
  fwrite(r, sprintf("reports/import-%s-%d.tsv", Sys.getenv("SLURM_JOB_ID"), min(idx)), sep = "\t")
  stopifnot(all(r$status == "imported"))
  rm(result)
  gc()
}

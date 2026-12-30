# Rscript --vanilla installation.R install PARENT LINKED_RELEASE [hardlink]
# Rscript --vanilla installation.R build PARENT
# Rscript --vanilla installation.R open PARENT [VERSION]
# Rscript --vanilla installation.R study PARENT ACCESSION RECIPE_DIRECTORY
# Rscript --vanilla installation.R annotation PARENT SCORES_TSV NAME
library(gact)
args <- commandArgs(TRUE)
stopifnot(length(args) >= 2L)
action <- match.arg(args[1], c("install","open","build","study","annotation"))
parent <- path.expand(args[2])
v <- if (action == "open" && length(args) == 3L) args[3] else "hsa.GRCh38.0.0.1"
reopen <- function() gact(task = "open", version = v, dbdir = parent)
if (action == "install") {
  stopifnot(length(args) %in% 3:4, length(args) == 3L || args[4] == "hardlink")
  ga <- gact(task = "install", version = v, dbdir = parent,
             GAlist = args[3], hardlink = length(args) == 4L)
} else if (action == "build") {
  ga <- gact(task = "build", version = v, dbdir = parent)
} else if (action == "study") {
  stopifnot(length(args) == 4L)
  ga <- ingestGWAS(reopen(), args[3], recipe_dir = args[4], storage = "z")
  print(ga$ingest_report)
  stopifnot(all(ga$ingest_report$status %in% c("imported","skipped")))
} else if (action == "annotation") {
  stopifnot(length(args) == 4L)
  ga <- ingestAnnotation(reopen(), args[3], args[4], "variant", "rsid", "quantitative")
}
ga <- reopen()
stopifnot(validateDB(ga)$ok)
inv <- inventoryDB(ga, counts = FALSE)
print(summaryDB(ga))
print(names(ga$memberships))
if (length(ga$research$studies$study_id)) {
  ids <- head(ga$research$studies$study_id, 2L)
  m <- openMarkerStat(ga, field = "z", memory_mb = 4096)
  tryCatch(print(readMarkerStat(m, rows = 1:4, studyID = ids)),
           finally = closeMarkerStat(m))
  print(inv$fields)
  print(inv$group_coverage)
}
if ("EUR/1" %in% names(ga$packedLD)) print(dim(readPackedLD(ga, "EUR", 1, block = 1)))
if ("GTEx10_TPM" %in% names(ga$memberships))
  print(head(getGTX(ga, "V10", tissue = "Liver", resource = "expression")))

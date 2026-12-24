args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L)
  stop("Usage: Rscript website/measure-annotation-snapshot.R annotation-scratch-directory")
source(file.path("R", "inventory_database.R"))
paths <- file.path(args[[1L]], c("GRCh37_genesplus_annotation.rds",
  "GRCh38_genesplus_annotation.rds", "go.rds", "reactome2ensg.rds",
  "string2ensg.rds", "stitch2ensg.rds", "drug2ensg.rds"))
sizes <- t(vapply(paths, function(path) .gact_inventory_annotation_size(readRDS(path)), numeric(2)))
fingerprints <- vapply(paths, function(path) {
  connection <- file(path, open = "rb")
  on.exit(close(connection))
  as.character(openssl::sha256(connection))
}, character(1))
table <- data.frame(file = basename(paths), sizes, sha256 = fingerprints)
write.csv(table, "website/data/sources/annotation-counts.csv", row.names = FALSE, na = "")

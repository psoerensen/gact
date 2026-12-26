library(gact)
library(data.table)
g <- readRDS(Sys.glob(file.path(Sys.getenv("db"), "GAlist*.rds")))
ids <- c("GWAS9", "GWAS10")
g$studies <- as.data.frame(g$study)
g$studies <- g$studies[match(ids, g$studies$id), ]
stopifnot(identical(g$studies$accession, c("GCST008311", "GCST009324")),
          all(g$studies$ancestry == "EUR"))
g$study <- as.list(g$studies)
g$studyfiles <- g$studyfiles[ids]
stopifnot(all(unname(tools::md5sum(g$studyfiles)) == g$study$checksum))
writeMarkerStat(g, out_dir = "recovered9-10")
m <- openMarkerStat(matrix_dir = "recovered9-10")
stopifnot(identical(m$studies$study_id, ids))
print(m$studies)
print(colSums(is.finite(readMarkerStat(m, rows = 1:4096))))
closeMarkerStat(m)

library(gact)
library(data.table)
options(timeout=600)
ga <- readRDS("collection/GAlist_research.rds")
p <- fread("reports/GWAS100.tsv")
x <- scanGWAS(selection=data.frame(filename=p$filename, analysis="EUR"),
              GAlist=ga, repository="pan-ukb", files="original",
              recipe_dir=file.path(getwd(),"collection/reviewed"), workers=4L)
stopifnot(nrow(x$review)==100, all(x$review$status == "ready"))
print(names(x))
print(table(x$review$status))
print(head(x$review[, intersect(names(x$review),c("issues","status")),drop=FALSE]))
saveRDS(x,"reports/scan.rds")

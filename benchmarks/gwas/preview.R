library(gact)
library(data.table)
setDTthreads(2)
p <- fread("reports/GWAS100.tsv")
sample_one <- function(i) {
  path <- tempfile(fileext=".tsv.gz")
  on.exit(unlink(path))
  gact:::.gact_fetch_gwas_prefix(p$input_url[i], path, 1048576L)
  x <- as.data.table(gact:::.gact_cpp_gwas_preview(path, 5000L, 0L, prefix=TRUE))
  af <- if (p$type[i]=="binary") "af_controls_EUR" else "af_EUR"
  x[, .(accession=p$accession[i], chr, pos, ref, alt,
        af=as.numeric(get(af)), beta=as.numeric(beta_EUR), se=as.numeric(se_EUR),
        low=as.logical(low_confidence_EUR))]
}
samples <- lapply(seq_len(nrow(p)), sample_one)
stopifnot(all(vapply(samples,is.data.frame,logical(1))))
x <- as.data.table(liftGWASStats(rbindlist(samples),"collection/marker/liftover-grch37-grch38"))
backbone <- fread("collection/marker/markers.txt.gz", nrows=100000)
saveRDS(x,"reports/lifted.rds")
x[, row:=match(marker,backbone$rsids)]
x <- x[!is.na(row)]
stopifnot(all(x$alt == backbone$ea[x$row]), all(x$ref == backbone$nea[x$row]),
          all(x$pos == backbone$pos[x$row]), all(x$chr == backbone$chr[x$row]))
x[, difference:=abs(af-backbone$eaf[row])]
print(x[, .(mapped=.N, studies=uniqueN(accession), passing=sum(!low,na.rm=TRUE))])
saveRDS(x,"reports/sample.rds")

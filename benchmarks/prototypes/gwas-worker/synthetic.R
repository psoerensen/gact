args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
library(gact)
library(data.table)
setDTthreads(1L)

worker <- normalizePath(args[[1L]])
directory <- tempfile("gact-cpp-fixture-")
dir.create(directory)
setwd(directory)
markers <- fread(text = "rsids,chr,pos,ea,nea,eaf
rs1,1,11,A,C,0.2
rs2,1,12,G,T,0.3
rs3,1,13,A,T,0.4
rs4,1,14,A,C,0.2
rs5,1,15,A,C,0.2
rs6,1,16,A,C,0.2
rs7,1,16,A,G,0.2
rs8,1,17,A,C,0.2
rs9,1,17,C,A,0.2
rs10,1,18,A,C,0.2
rs11,1,18,A,C,0.2
rs12,1,19,A,C,0.2
rs12,1,20,A,C,0.2
rs13,1,21,A,C,0.2")
fwrite(markers, "markers.txt.gz")
fwrite(markers[, .(cpra = paste(chr, pos, ea, nea, sep = "_"))],
       "cpra.txt.gz", col.names = FALSE)
ga <- list(rsids = markers$rsids, dirs = c(marker = directory))

fixture <- fread(text = "pos,ea,nea,b,seb,p
11,A,C,0.25,0.11,0.02
11,C,A,-0.25,0.11,0.02
12,T,G,-0.5,0.15,0
13,A,T,0.4,0.1,0.1
14,A,C,0.3,0.1,0.05
14,C,A,-0.2,0.1,0.05
15,A,C,0.2,0.1,0.05
15,A,C,0.2,0.1,0.05
16,A,C,0.2,0.1,0.05
16,A,G,0.3,0.1,0.05
17,A,C,0.3,0.1,0.05
18,A,C,0.3,0.1,0.05
19,A,C,0.3,0.1,0.05
21,A,C,NA,NA,0.05
22,A,C,0.3,0.1,NA
23,A,C,0.1,0.1,0.05
24,A,C|G,0.1,0.1,0.05
25,AT,C,0.1,0.1,0.05
26,A,C,0.1,0.1,0.05
27,A,T,0.1,0.1,0.05")
fixture[, `:=`(chr = fifelse(pos >= 26L, 23L, 1L), ea = sub("|", ",", ea, fixed = TRUE),
                nea = sub("|", ",", nea, fixed = TRUE))]
fixture[, raw_id := "rsUnknown"]
fixture[pos == 15L, raw_id := c("rsZ", "rsA")]
mapping <- c(marker = "rsID", chr = "chr", pos = "position", ea = "effect_allele",
             nea = "non_effect_allele", b = "effect_size", seb = "effect_se", p = "pvalue")

write_source <- function(stat, path) {
  fwrite(stat[, .(rsID = raw_id, chr = fifelse(chr == 23L, "chrX", as.character(chr)),
                  position = pos, N_sample_size = 12345L,
                  effect_allele = ea, non_effect_allele = nea,
                  effect_size = b, effect_se = seb, pvalue = p)],
         path, sep = "\t", quote = FALSE, na = "NA")
}
stopifnot(system2(worker, c("index", "markers.txt.gz", "cpra.txt.gz", "index")) == 0L)
write_source(fixture, "input.gz")
con <- gzfile("input.gz")
header <- readLines(con, n = 1L)
close(con)
writeLines(c("gact-pan-v1", header, header), "recipe.tsv")
for (i in 1:2) {
  stat <- if (i == 1L) fixture else fixture[rev(seq_len(nrow(fixture)))]
  write_source(stat, "input.gz")
  output <- paste0("output", i, ".gz")
  qc <- paste0("qc", i, ".json")
  stopifnot(system2(worker, c("process", "index", "recipe.tsv", "input.gz", output), stdout = qc) == 0L)
  normalized <- normalizeStatSchema(fread("input.gz", data.table = FALSE), mapping,
                                    effect_scale = "beta", p_scale = "p")
  expected <- gact:::qcStatDB(ga, normalized, excludeMAFDIFF = 0.5, strand = "unknown")
  actual <- fread(output)
  stopifnot(identical(names(actual), names(expected)))
  for (field in names(actual)) {
    stopifnot(isTRUE(all.equal(actual[[field]], expected[[field]], tolerance = 1e-14)))
  }
  stopifnot(identical(names(actual), c(strsplit(header, "\t")[[1L]],
    "marker", "pos", "ea", "nea", "b", "seb", "p", "rsids", "eaf")),
    all(actual$N_sample_size == 12345L),
    actual[rsids == "rs5", rsID] == "rsA",
    actual[rsids == "rs2", effect_size] == -0.5, actual[rsids == "rs2", b] == 0.5,
    actual[rsids == "rs2", pvalue] == 0, actual[rsids == "rs2", p] == .Machine$double.xmin)
  stopifnot(identical(jsonlite::read_json(qc, simplifyVector = TRUE), attr(expected, "qc_metrics")))
}
stopifnot(identical(fread("output1.gz"), fread("output2.gz")))

invalid <- list(list(b = Inf), list(seb = 0), list(p = 1.2))
for (change in invalid) {
  rejected <- copy(fixture)
  set(rejected, 1L, names(change), change[[1L]])
  write_source(rejected, "invalid.gz")
  stopifnot(system2(worker, c("process", "index", "recipe.tsv", "invalid.gz", "invalid-output.gz"),
                    stdout = "invalid.json", stderr = "invalid.log") != 0L,
            !file.exists("invalid-output.gz"))
}
writeLines(c("gact-pan-v1", sub("effect_se", "SE", header), header), "invalid-recipe.tsv")
stopifnot(system2(worker, c("process", "index", "invalid-recipe.tsv", "input.gz", "invalid-output.gz"),
                  stdout = "invalid.json", stderr = "invalid.log") != 0L,
          !file.exists("invalid-output.gz"))
cat("Synthetic parity, reversed row order and invalid-value rejection verified.\n")

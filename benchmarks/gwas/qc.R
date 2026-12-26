library(gact)
library(data.table)
setDTthreads(2)
n <- as.integer(commandArgs(TRUE)[1])
stopifnot(n %in% c(2L, 25L, 100L), identical(getwd(), Sys.getenv("w")))
path <- if (n == 2) "recovered9-10" else "collection/gstat/matrix"
report <- function(kind) sprintf("reports/%s%d.tsv", kind, n)
m <- openMarkerStat(matrix_dir = path, memory_mb = 4096)
s <- as.data.table(m$studies)
ids <- s$study_id
stopifnot(length(ids) == n, all(s$ancestry == "EUR"), m$rows == 11968809,
          all(s$ld_map == "ld-EUR.u32le.bin"))
ld <- fread(file.path(path, "ld.tsv"))
stopifnot(nrow(ld) == 1, ld$matched == ld$ld_rows, ld$matched == 11620156,
          ld$ancestry == "EUR", ld$map == s$ld_map[1])
# Compare against the independently exported canonical backbone and EUR alignment.
for (f in c("markers.tsv", ld$map)) {
  a <- file.path(path, f)
  b <- file.path(Sys.getenv("db"), "gstat/matrix", f)
  stopifnot(system2("cmp", c("-s", a, b)) == 0)
}
map <- readBin(file.path(path, ld$map), integer(), ld$matched, endian = "little")
stopifnot(!anyDuplicated(map), all(map >= 1 & map <= m$rows))
chr <- fread(file.path(path, "markers.tsv"), select = "chr")$chr
rows <- which(chr == "22")
stopifnot(length(rows) >= 4096)
sample <- if (n != 2) readRDS("reports/sample.rds")
if (n != 2) {
  reg <- fread("collection/gstat/GWAS_information.csv", sep=";", dec=",")
  stopifnot(identical(ids, reg$id))
}
matrix_hash <- as.character(m$native$sha256)
stopifnot(length(matrix_hash)==1, nchar(matrix_hash)==64)
times <- list()
for (k in unique(c(1L, min(n, 4L), min(n, 25L), n))) {
  for (scope in c("region", "chr22")) {
    at <- if (scope == "region") rows[1:4096] else rows
    for (rep in 1:3) {
      elapsed <- system.time(v <- readMarkerStat(m, rows = at, studyID = ids[1:k]))[3]
      stopifnot(identical(colnames(v), ids[1:k]), nrow(v) == length(at))
      times[[length(times)+1]] <- data.table(scope, k, rep, rows=length(at),
        seconds=unname(elapsed), bytes=8*length(v), observed=sum(is.finite(v)))
    }
  }
}
fwrite(rbindlist(times), report("access"), sep="\t")
# Cross-check all indexed columns against the raw FP64 export in file order.
con <- file(file.path(path, "z.f64.bin"), "rb")
qc <- rbindlist(lapply(seq_along(ids), function(i) {
  raw <- readBin(con, "double", m$rows, endian="little")
  z <- as.vector(readMarkerStat(m, studyID=ids[i]))
  stopifnot(identical(raw, z), !any(is.infinite(z)))
  ok <- is.finite(z)
  x <- z[ok]
  stopifnot(length(x) == as.numeric(s$observed[i]), length(x) > 0)
  compared <- NA_integer_
  if (n != 2) {
    y <- sample[accession == reg$accession[i] & low == FALSE & is.finite(beta) & se > 0]
    keep <- is.finite(z[y$row])
    compared <- sum(keep)
    stopifnot(compared>0, max(abs(z[y$row[keep]] - y$beta[keep]/y$se[keep]))<1e-7)
  }
  data.table(study_id=ids[i], compared=compared, observed=length(x), coverage=mean(ok),
    ld_observed=sum(ok[map]), mean=mean(x), sd=sd(x), max_abs=max(abs(x)),
    median_chisq=median(x*x), digest=as.character(openssl::sha256(serialize(z,NULL))))
}))
close(con)
closeMarkerStat(m)
qc[, duplicate := duplicated(digest) | duplicated(digest, fromLast=TRUE)]
qc[, review := duplicate | coverage < 0.5 | abs(mean) > 0.1 | sd < 0.7 | sd > 3]
fwrite(qc, report("qc"), sep="\t")
print(qc[, .(count=.N, flagged=sum(review), low=min(coverage), high=max(coverage))])
if (n == 2) {
  counts <- data.table(study_id=c("GWAS9","GWAS10"), accession=c("GCST008311","GCST009324"),
    cases=c(426,15056), controls=c(852,12637),
    evidence=c("https://publications.ersnet.org/content/erj/53/6/1900329",
               "https://pmc.ncbi.nlm.nih.gov/articles/PMC11733288/"))
  counts[, n_total := cases+controls]
  counts[, neff_balanced := 4*cases*controls/n_total]
  counts[, status := "external_counts_review_before_fitting"]
  stopifnot(all(counts$n_total == c(1278,27693)))
  fwrite(counts, report("counts"), sep="\t")
} else {
  stopifnot(!any(qc$duplicate))
  p <- fread(report("GWAS"))
  stopifnot(nrow(reg)==n, setequal(p$accession,reg$accession), identical(ids,reg$id))
  p <- p[match(reg$accession, accession)]
  stopifnot(all(reg$input_md5==p$input_md5), all(reg$n==p$study_n_total),
            all(reg$build=="GRCh38"), all(reg$ancestry=="EUR"), all(reg$storage=="z"),
            all(reg$recipe_checksum==unname(tools::md5sum(reg$recipe_file))),
            all(reg[type=="binary", ncase+ncontrol==n]),
            all(abs(ifelse(reg$type=="binary",4*reg$neff,reg$neff)-p$neff_design)<0.01))
  extra <- rbindlist(lapply(seq_len(n),function(i) {
    recipe <- jsonlite::read_json(reg$recipe_file[i])
    q <- jsonlite::read_json(file.path("collection/gstat",reg$qc_file[i]))
    stopifnot(isTRUE(recipe$verified), identical(recipe$strand,"forward"),
      identical(recipe$mapping$b,"beta_EUR"), identical(recipe$mapping$seb,"se_EUR"),
      identical(recipe$mapping$ea,"alt"), identical(recipe$mapping$nea,"ref"),
      identical(recipe$quality_filters$low_confidence$column,"low_confidence_EUR"),
      q$n_observed_z==qc$observed[i], q$n_lifted>0)
    data.table(effect_scale=recipe$effect_scale, flipped=q$n_flipped,
      low_confidence=q$dropped_by_reason$provider_low_confidence,
      eaf_mismatch=if(is.null(recipe$mapping$eaf)) NA_integer_ else q$dropped_by_reason$eaf_mismatch)
  }))
  check <- sample[low == FALSE & is.finite(beta) & se>0 & is.finite(af),
    .(median_af_difference=median(difference), n_sample=.N), by=accession]
  check <- check[match(p$accession,accession)]
  stopifnot(identical(check$accession,p$accession))
  catalog <- cbind(qc,p,extra,check[, .(median_af_difference,n_sample)])
  catalog[median_af_difference > 0.1 | n_sample < 10, review:=TRUE]
  catalog[, column:=seq_len(.N)]
  fwrite(catalog,report("catalogue"),sep="\t")
  stopifnot(all(qc$coverage>0.1),all(is.finite(qc$sd)),all(qc$sd>0))
  stopifnot(!any(catalog$review))
  if (n == 100) {
    previous <- fread("reports/catalogue25.tsv")
    stopifnot(identical(head(catalog$accession,25), previous$accession),
              identical(head(catalog$digest,25), previous$digest))
  }
  writeLines(matrix_hash, sprintf("reports/pass%d",n))
}

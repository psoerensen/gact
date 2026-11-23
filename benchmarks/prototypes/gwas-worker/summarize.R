args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
setwd(args[[1L]])
library(data.table)
tasks <- fread("tasks.tsv")
rows <- lapply(seq_len(nrow(tasks)), function(i) {
  task <- file.path("tasks", sprintf("%02d", i))
  timing <- function(file) {
    path <- file.path(task, file)
    if (!file.exists(path) || file.info(path)$size == 0L) return(c(NA_real_, NA_real_))
    as.numeric(strsplit(tail(readLines(path), 1L), "\t")[[1L]])
  }
  native <- timing("native.time")
  row <- data.table(accession = tasks$accession[i], filename = tasks$filename[i],
    verified = file.exists(file.path(task, "verified")),
    native_seconds = native[1L], native_rss_kib = native[2L])
  path <- file.path(task, "study.qc.json")
  if (file.exists(path)) {
    qc <- jsonlite::read_json(path, simplifyVector = TRUE)
    row <- cbind(row, as.data.table(c(qc[c("n_input", "n_final", "n_dropped", "n_flipped")],
                                     qc$dropped_by_reason)))
  }
  row
})
report <- rbindlist(rows, fill = TRUE)
fwrite(report, "comparison.tsv", sep = "\t")
cat("Verified", sum(report$verified), "of", nrow(report), "\n")
if (all(report$verified)) {
  fields <- c("n_input", "n_final", "n_dropped", "n_flipped")
  print(report[, lapply(.SD, sum), .SDcols = fields])
  print(report[, .(median_native_seconds = median(native_seconds),
                   max_native_gib = max(native_rss_kib) / 2^20)])
}
stopifnot(nrow(report) == 20L, all(report$verified))
archive <- fread("archive/tasks.tsv")
archive$verified <- file.exists(file.path("archive/tasks", sprintf("%02d", seq_len(nrow(archive))), "verified"))
fwrite(archive[, .(accession, study_id, filename, verified)], "archived-comparison.tsv", sep = "\t")
print(archive[, .(study_id, verified)])
stopifnot(nrow(archive) == 3L, all(archive$verified))

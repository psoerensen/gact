args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L, args[[4L]] %in% c("pending", "archived"))
work <- normalizePath(args[[1L]])
batch <- args[[2L]]
review <- args[[3L]]
library(data.table)
setDTthreads(1L)

manifest <- fread(file.path(batch, "panukb_manifest.tsv"), colClasses = "character")
reviewed <- fread(file.path(review, "manifest_review.tsv"))
profiles <- jsonlite::read_json(file.path(review, "formats.json"), simplifyVector = FALSE)$formats
source_keys <- vapply(profiles, "[[", character(1), "source")
if (args[[4L]] == "pending") {
  selected <- fread(file.path(batch, "pending.tsv"))
  selected$study_id <- NA_character_
  stopifnot(nrow(selected) == 20L)
} else {
  stored <- fread(file.path(batch, "verified_qc.tsv"))
  evidence <- fread(file.path(review, "format_evidence.tsv"))
  effect <- evidence$source_effect[match(stored$accession, evidence$accession)]
  stopifnot(!anyNA(effect))
  selected <- stored[unique(c(1L, which(effect == "beta_meta")[1L], nrow(stored))),
                     .(accession, study_id)]
  selected$filename <- manifest$filename[match(selected$accession, manifest$accession)]
  stopifnot(nrow(selected) == 3L, !anyNA(selected$study_id))
}
tasks <- manifest[match(selected$accession, manifest$accession)]
tasks$study_id <- selected$study_id
ready <- reviewed[match(tasks$accession, reviewed$accession)]
stopifnot(!anyDuplicated(tasks$accession), !anyDuplicated(tasks$filename),
  identical(tasks$accession, selected$accession), identical(tasks$filename, selected$filename),
  identical(tasks$accession, ready$accession), identical(tasks$filename, ready$filename),
  all(ready$status == "ready"), all(tasks$build == "GRCh38"),
  all(grepl("^[0-9a-f]{32}$", tasks$md5)))

mapping <- c(marker = "rsID", chr = "chr", pos = "position", ea = "effect_allele",
             nea = "non_effect_allele", b = "effect_size", seb = "effect_se", p = "pvalue")
layout <- append(unname(mapping), "N_sample_size", after = 3L)
dir.create(file.path(work, "tasks"))
tasks$recipe_md5 <- NA_character_
for (i in seq_len(nrow(tasks))) {
  row <- tasks[i]
  profile <- profiles[[match(row$source, source_keys)]]
  recipe_path <- ready$recipe[i]
  recipe <- jsonlite::read_json(recipe_path, simplifyVector = TRUE)
  recipe_mapping <- unlist(recipe$mapping)
  headers <- unlist(recipe$inspection$headers)
  stopifnot(isTRUE(profile$verified), isTRUE(recipe$inspection$profile_reused),
    isTRUE(recipe$validation$ok), !length(recipe$inspection_issues),
    isTRUE(recipe$inspection$skip == 0L), identical(recipe$source, row$source),
    identical(recipe$build, row$build), identical(recipe$strand, "unknown"),
    identical(recipe$effect_scale, "beta"), identical(recipe$p_scale, "p"),
    identical(recipe$effect_scale, profile$effect_scale),
    identical(recipe$p_scale, profile$p_scale),
    identical(recipe_mapping, unlist(profile$mapping)),
    setequal(names(recipe_mapping), names(mapping)),
    identical(recipe_mapping[names(mapping)], mapping),
    identical(headers, unlist(profile$headers)),
    length(headers) == length(layout), setequal(headers, layout))
  source <- normalizePath(recipe$file_name, mustWork = TRUE)
  stopifnot(identical(basename(source), row$filename), file.info(source)$size == recipe$inspection$size,
            !grepl("[\r\n]", source))
  task <- file.path(work, "tasks", sprintf("%02d", i))
  dir.create(task)
  native_layout <- append(unname(recipe_mapping[names(mapping)]), "N_sample_size", after = 3L)
  writeLines(c("gact-pan-v1", paste(headers, collapse = "\t"), paste(native_layout, collapse = "\t")),
             file.path(task, "recipe.tsv"))
  writeLines(source, file.path(task, "source"))
  if (!is.na(row$study_id)) writeLines(row$study_id, file.path(task, "study-id"))
  writeLines(paste0(row$md5, "  ", source), file.path(task, "input.md5"))
  stopifnot(file.copy(recipe_path, file.path(task, "verified-recipe.json")))
  tasks$recipe_md5[i] <- unname(tools::md5sum(recipe_path))
  cat(sprintf("%02d %s\n", i, row$accession))
}
fwrite(tasks, file.path(work, "tasks.tsv"), sep = "\t")

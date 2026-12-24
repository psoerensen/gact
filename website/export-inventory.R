args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3)
  stop("Usage: Rscript website/export-inventory.R GAlist.rds output-directory [recipe-directory]")
recipe_dir <- if (length(args) == 3L) args[[3L]]
inventory <- gact::inventoryDB(args[[1L]], recipe_dir = recipe_dir)
dir.create(args[[2L]], recursive = TRUE, showWarnings = FALSE)
for (name in names(inventory)) {
  table <- inventory[[name]]
  for (field in names(table)[vapply(table, is.character, logical(1))]) {
    formula <- !is.na(table[[field]]) & grepl("^[[:space:]]*[=+@-]", table[[field]])
    table[[field]][formula] <- paste0("'", table[[field]][formula])
  }
  write.csv(table, file.path(args[[2L]], paste0(name, ".csv")), row.names = FALSE, na = "")
}

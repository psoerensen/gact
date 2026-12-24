# Run from the repository root. Additional arguments select Rmd paths.
args <- commandArgs(trailingOnly = TRUE)
if (!requireNamespace("rmarkdown", quietly = TRUE)) stop("Install rmarkdown to render the tutorials.")
if (!rmarkdown::pandoc_available()) stop("Pandoc is required to render the tutorials.")
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
if (!file.exists(file.path(root, "README.Rmd")) || !dir.exists(file.path(root, "Document")))
  stop("Run this script from the gact repository root.")
required_pandoc <- trimws(readLines(file.path(root, "website", "pandoc-version.txt"), n = 1L))
if (as.character(rmarkdown::pandoc_version()) != required_pandoc)
  stop("Use Pandoc ", required_pandoc, " for the site snapshot. Set RSTUDIO_PANDOC to its directory.")
inputs <- if (length(args)) args else c("README.Rmd", list.files("Document", "\\.Rmd$", full.names = TRUE))
for (input in inputs) {
  path <- normalizePath(input, winslash = "/", mustWork = TRUE)
  if (identical(path, file.path(root, "README.Rmd"))) {
    format <- rmarkdown::github_document(html_preview = FALSE)
  } else {
    if (!startsWith(path, paste0(root, "/Document/")) || !endsWith(path, ".Rmd"))
      stop("Expected an Rmd tutorial in Document/: ", input)
    format <- NULL
  }
  rmarkdown::render(path, output_format = format, envir = new.env(),
                    knit_root_dir = dirname(path), quiet = TRUE)
  message("Rendered ", input)
}

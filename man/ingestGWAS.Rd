\name{ingestGWAS}
\alias{ingestGWAS}
\title{Ingest explicitly selected verified GWAS recipes}
\usage{
ingestGWAS(GAlist, selection, workers = 1L, import = TRUE,
  descriptor = NULL, data_dir = NULL, out_dir = NULL, scratch_dir = NULL,
  storage = c("full", "z"), recipe_dir = NULL, warn_coverage_below = 0)
}
\arguments{
\item{GAlist}{Database descriptor list, or path to its saved RDS.}
\item{selection}{Required accessions or recipe filenames, or selected rows from
recipes.tsv. Character selections must each match exactly one recipe. Use
recipe_file, ancestry and/or input_md5 to disambiguate data-frame rows.
TSV metadata edits do not override the JSON recipe. Selections returned by
\code{data.table::fread} are supported.}
\item{workers}{Concurrent download, verification and alignment workers on Unix.
Recipes sharing an input file use one worker. Windows runs sequentially.}
\item{storage}{Both modes append an aligned Z column to gstat/matrix.
The default "full" also saves the aligned summary statistics. "z" retains only
the matrix column, study metadata, verified recipe and QC. Choose on first import.}
\item{import}{Whether to import. FALSE checks selected recipes without
downloading full inputs or changing the database.}
\item{descriptor}{Saved GAlist RDS path. By default find the single GAlist*.rds
in the database root. The current saved descriptor is reloaded.}
\item{data_dir}{Optional input cache directory; defaults to download/.}
\item{out_dir}{Optional new report directory; defaults to recipes/reviews/.}
\item{scratch_dir}{Optional parent of temporary native working files.}
\item{recipe_dir}{Recipe directory override. Defaults to the recipe location
in GAlist, or the database's recipes directory for older descriptors.}
\item{warn_coverage_below}{Warn in the report when the usable Z fraction of
the marker backbone is below this value. Defaults to 0.}
}
\value{
With \code{import = TRUE}, invisibly returns the updated GAlist. Its
\code{ingest_report} contains the per-study status, local IDs and QC counts
for this call. Import issues and warnings are surfaced in a console message.
With \code{import = FALSE}, returns the readiness report directly.
}
\description{
Reads recipes.tsv and uses selected verified JSON recipes as the source of study
metadata and mappings. Selection is mandatory. Existing imports are checked in
GWAS_information.csv by accession, ancestry and input checksum. Matching imports
are skipped; changed inputs or recipes require review. Local GWAS IDs are assigned
on publication. The CSV and saved descriptor are updated after successful imports.
JSON recipes and recipes.tsv remain unchanged. Study totals and case/control
counts populate study metadata; missing per-variant n remains missing.
The native catalog reader accepts gact CSV/TSV catalogs, quoted fields and
integer-valued decimal/scientific coordinates. CPRA keys are checked by parsed
coordinates and alleles; invalid rows identify their catalog row number.
Both storage modes apply verified provider filters and require at least one
usable Z value. The import report and QC JSON track aligned rows, usable Z
values, unusable effects, absent backbone rows and exclusions by filter.
Study EAF stays missing when absent. A \code{MIXED} ancestry is preserved and
its Z column has an LD map only when a compatible panel is registered.
The next import uses an OS file lock and a durable journal to recover
an interrupted native publication.
}

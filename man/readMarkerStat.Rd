\name{readMarkerStat}
\alias{readMarkerStat}
\alias{openMarkerStat}
\alias{closeMarkerStat}
\title{Bounded persistent access to prepared marker statistics}
\usage{
openMarkerStat(GAlist = NULL, matrix_dir = NULL, memory_mb = 1024, field = "z")
readMarkerStat(object, rows = NULL, studyID = NULL, rsids = NULL, rm.na = FALSE)
closeMarkerStat(object)
}
\arguments{
\item{GAlist}{Optional metadata for the already aligned ordered marker backbone.}
\item{matrix_dir}{Existing writeMarkerStat output; NULL resolves the registered/default matrix.}
\item{memory_mb}{Conservative managed-resource/read-workspace admission budget in MiB.}
\item{field}{Default "z". A linked GAlist also supports registered fields
for their own subsets of study IDs, each with its own missingness mask.}
\item{object}{Open marker matrix resource.}
\item{rows}{Ordered one-based backbone indices. NULL selects all rows if admitted.}
\item{studyID}{Ordered prepared study IDs; NULL selects the catalogue.}
\item{rsids}{Ordered marker IDs, requiring GAlist metadata.}
\item{rm.na}{Remove rows with any non-finite selected score.}
}
\description{Reuses gbase and the installed gmat indexed reader. Existing FP64 files,
missing values, marker order and study order remain unchanged. No harmonization,
imputation, new matrix layout or database modification is performed.}
\details{Resources are process-local and inputs must remain immutable. Reopen after
serialization or in another worker. The memory estimate includes retained marker
metadata, a conservative ID-lookup allowance, selected indices, native result/mask
storage and R copies. It is not measured total process RSS or a bound on unrelated
objects already retained by the caller. Use bounded chunks for larger requests.
Numeric row selection can avoid a whole-backbone ID lookup. Existing metadata
defines alignment; the reader checks dimensions and resource lifetime, not a new
allele alignment. The normal getMarkerStat format="matrix" route retains a bounded
process-local cache of one current resource.}
\value{A process-local resource or a named field matrix with source and read-plan
attributes. Closing releases the private native stream.}

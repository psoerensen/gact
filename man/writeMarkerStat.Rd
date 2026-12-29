\name{writeMarkerStat}
\alias{writeMarkerStat}
\title{Export a GWAS association matrix}
\usage{
writeMarkerStat(GAlist, out_dir = NULL, stat = "z", progress = TRUE)
}
\arguments{
\item{GAlist}{A gact database descriptor with marker and GWAS data installed.}
\item{out_dir}{A new output directory. Defaults to \code{matrix} inside the
database's \code{gstat} directory. Its parent must already exist.}
\item{stat}{Statistic to export. The default, \code{"z"}, exports Z scores
and is the only supported value.}
\item{progress}{Show progress while writing the marker catalog, LD maps and
study columns. The default is \code{TRUE}.}
}
\value{Invisibly, a list with the matrix and catalog paths, matrix dimensions,
and, when available, the LD catalog, row map paths and region catalog path.}
\description{
Writes little-endian IEEE FP64 values in column-major order to
\code{z.f64.bin} and creates \code{markers.tsv} and \code{studies.tsv}.
Rows follow \code{GAlist$rsids}. Columns follow the full study inventory
in GAlist order. The inventory must contain at least two studies.
}
\details{
The writer reads the study files directly and checks coordinates and alleles
against the gact marker catalog. It derives Z from finite \code{b} and positive
finite \code{seb} when available, with finite stored Z as a fallback.
Missing and unusable scores are stored as NaN. The study catalog records the
ancestry and the count of observed and missing scores for each column.
For Z-only imports the writer reads the saved column from the default
matrix and selects markers in the requested backbone order.

For the EUR, EAS, SAS, AFR and AMR ancestries represented in the export,
\code{writeMarkerStat()} looks for sparse LD in the marker directory
with prefix \code{g1000_<ancestry>.1cm.aligned} (also recognizes the older \code{.subset.aligned} prefix), using lowercase ancestry
codes. Studies can be exported when their ancestry's panel is absent.
An incomplete set of sparse LD files triggers an error.
Use \code{addLDPanels()} to supply a custom panel for an ancestry.

All studies use the effect allele in the gact marker catalog at each matrix
row. The exporter checks that each sparse LD marker
shared with the Z matrix uses that same dosage allele. Reversed panel alleles
must be aligned in the genotype files and LD before export. For each panel,
\code{ld.tsv} identifies the LD marker file, binary map, and coverage counts.
Each \code{ld-<ancestry>.u32le.bin} contains one little-endian unsigned 32-bit
integer per LD row in disk order. Positive entries are one-based Z row
indices. Zero means the LD marker is absent from \code{GAlist$rsids}.
Gather the mapped Z scores in LD order and use the corresponding rows and
columns of the original LD. No sign adjustment is required for that slice.

With LD region files installed by \code{downloadDB(GAlist, what = "ldetect")}, the export
writes \code{ld_regions.tsv} for panels with a matching assembly and ancestry.
Each entry names an interval table, a region index and a binary row-pair file.
Region IDs are zero-based and follow the interval table. Each index record
gives the offset and count in pairs, including for empty regions. A pair
contains two little-endian unsigned 32-bit integers, the zero-based Z and LD
rows, in LD order within each region. Region membership uses inclusive starts
and exclusive stops. Matching regional indexes are prepared when the
backbone and LD panels are registered. Exports reuse verified copies from
\code{marker/ld-index} keyed by assembly, intervals, marker catalog,
ordered marker IDs and LD marker table. Study selection does not change these keys.
}

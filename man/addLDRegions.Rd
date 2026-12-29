\name{addLDRegions}
\alias{addLDRegions}
\title{Register Berisa–Pickrell LD regions}
\usage{addLDRegions(GAlist, assembly = NULL, min_markers = NULL)}
\arguments{
\item{GAlist}{A gact database descriptor.}
\item{min_markers}{Optional named positive integer minimum on aligned sparse LD rows, e.g. \code{c(EUR = 2000)}. Omit to use original regions.}
\item{assembly}{Genome assembly of the marker catalog. By default the assembly is inferred from the descriptor. Older unlabelled descriptors default to GRCh37.}
}
\value{The updated descriptor with file paths and provenance in
\code{GAlist$ldRegions}.}
\description{Installs the bundled EUR and EAS Berisa–Pickrell intervals in the
marker directory. GRCh38 uses lifted GRCh37 boundaries. Starts are inclusive and stops are exclusive. EAS is labelled
ASN upstream. Use \code{downloadDB(GAlist, what = "ldetect")} for database setup.}
\details{The smallest undersized region joins its smaller contiguous neighbour,
breaking ties toward lower coordinates. A chromosome or gap is never crossed.
An impossible minimum raises an error. The returned descriptor selects the
alternative for export and retains the original entry in \code{original}.
\code{original_to_merged} maps one-based original region numbers to one-based
merged groups. Native offsets and pair rows stay zero-based. The original
descriptor and existing matrix are unchanged. Reapply after a panel change.}

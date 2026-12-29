\name{addLDRegions}
\alias{addLDRegions}
\title{Register Berisa–Pickrell LD regions}
\usage{addLDRegions(GAlist, assembly = NULL)}
\arguments{
\item{GAlist}{A gact database descriptor.}
\item{assembly}{Genome assembly of the marker catalog. By default the assembly is inferred from the descriptor. Older unlabelled descriptors default to GRCh37.}
}
\value{The updated descriptor with file paths and provenance in
\code{GAlist$ldRegions}.}
\description{Installs the bundled EUR and EAS Berisa–Pickrell intervals in the
marker directory. GRCh38 uses lifted GRCh37 boundaries. Starts are inclusive and stops are exclusive. EAS is labelled
ASN upstream. Use \code{downloadDB(GAlist, what = "ldetect")} for database setup.}

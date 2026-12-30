% Generated from R/inventory_database.R
\name{inventoryDB}
\alias{inventoryDB}
\title{Inventory a gact database and its prepared recipes}
\usage{inventoryDB(GAlist, recipe_dir = NULL, counts = TRUE)}
\arguments{
\item{GAlist}{A database descriptor or path to its saved RDS.}
\item{recipe_dir}{Optional directory containing recipes.tsv and recipe JSONs.}
\item{counts}{Count rows in PLINK BIM and FAM files and read annotation objects
to count features and memberships. Set FALSE for a file inventory.}
}
\value{
Named data frames \code{studies}, \code{recipes}, \code{references},
\code{annotations} and \code{sources}. Missing counts are NA. Study sample
sizes are the numbers recorded in the source metadata. Linked releases also
report physical columns, missing counts, banks and resource paths.
Registered annotations appear under registered. Membership counts
count distinct IDs per set, or rows for stored association tables.
Scientific releases enrich studies with provider metadata and report
\code{availability}, \code{fields}, \code{groups}, \code{relationships},
\code{group_coverage} and \code{region_coverage}. Overlap estimates and
bounds are conditional scenarios.
}
\description{
Reports installed study files and matrix columns, prepared recipes, marker
and reference resources, annotation counts, and registered release sources.
Reads metadata and annotation objects without changing the database.
}
\seealso{\code{\link{validateDB}}, \code{\link{scanGWAS}}, \code{\link{getFeatureSets}}}
